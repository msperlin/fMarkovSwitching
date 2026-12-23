# Internal helpers for parameter unpacking, unconstrained reparameterization,
# Law of Total Variance moments, and TVTP transition arrays.

# Helper: check if distribution is skewed (Fernandez-Steel)
is_skew_dist <- function(dist) {
  dist %in% c("sNormal", "st", "sGED")
}

# Helper: base symmetric distribution name
base_sym_dist <- function(dist) {
  sub("^s", "", dist)
}

# Compute per-regime innovation variance for Normal, Student-t, GED, and skewed variants
regime_innovation_var <- function(Coeff, dist) {
  sig2 <- as.numeric(Coeff$sigma)^2
  bdist <- base_sym_dist(dist)
  if (!is_skew_dist(dist)) {
    if (bdist == "Normal") {
      return(sig2)
    }
    if (bdist == "t") {
      v <- as.numeric(Coeff$v)
      return(ifelse(v > 2, sig2 * v / (v - 2), sig2))
    }
    K <- as.numeric(Coeff$K)
    return(sig2 * (2^(2 * K)) * exp(lgamma(3 * K) - lgamma(K)))
  }
  # Fernandez-Steel skewed innovation variance: Var(Z) = M2*(xi^2 + 1/xi^2 - 1) - (M1*(xi - 1/xi))^2
  xi <- as.numeric(Coeff$skew)
  if (bdist == "Normal") {
    M1 <- sqrt(2 / pi)
    M2 <- rep(1, length(sig2))
  } else if (bdist == "t") {
    v <- as.numeric(Coeff$v)
    M1 <- ifelse(v > 1.05, sqrt(v / pi) * exp(lgamma(0.5 * (v - 1)) - lgamma(0.5 * v)), sqrt(2 / pi))
    M2 <- ifelse(v > 2, v / (v - 2), rep(1, length(sig2)))
  } else {
    K <- as.numeric(Coeff$K)
    M1 <- (2^K) * exp(lgamma(2 * K) - lgamma(K))
    M2 <- (2^(2 * K)) * exp(lgamma(3 * K) - lgamma(K))
  }
  ez <- M1 * (xi - 1 / xi)
  ez2 <- M2 * (xi^2 + 1 / (xi^2) - 1)
  sig2 * pmax(ez2 - ez^2, 1e-12)
}

# Compute mixture conditional mean and standard deviation using Law of Total Variance:
#   Var(y_t) = sum_j w_{t,j} * var_j + sum_j w_{t,j} * (mu_{t,j} - mu_bar_t)^2
mixture_moments <- function(W, state_means, var_vec) {
  nr <- nrow(W)
  cond_mean <- rowSums(W * state_means)
  within_var <- as.numeric(W %*% var_vec)
  between_var <- rowSums(W * (state_means - cond_mean)^2)
  cond_std <- sqrt(pmax(within_var + between_var, 0))
  list(
    mean = matrix(cond_mean, nrow = nr, ncol = 1L),
    std = matrix(cond_std, nrow = nr, ncol = 1L)
  )
}

# Build k x k x nr transition array from TVTP covariates Z (nr x n_z) and
# gamma vector of length n_z * (k - 1) * k (organized by origin column j, then target i=1..k-1)
tvtp_build_P_array <- function(gamma_vec, Z, k) {
  nr <- nrow(Z)
  n_z <- ncol(Z)
  P_arr <- array(0, dim = c(k, k, nr))
  pos <- 1L
  for (j in seq_len(k)) {
    eta <- matrix(0, nrow = nr, ncol = k)
    for (i in seq_len(k - 1L)) {
      g_ij <- gamma_vec[pos:(pos + n_z - 1L)]
      pos <- pos + n_z
      eta[, i] <- pmin(pmax(as.numeric(Z %*% g_ij), -20), 20)
    }
    m <- apply(eta, 1L, max)
    ex <- exp(eta - m)
    probs <- ex / rowSums(ex) # nr x k
    for (i in seq_len(k)) {
      P_arr[i, j, ] <- probs[, i]
    }
  }
  P_arr
}

# Convert TVTP gamma vector into a named list of k matrices (each n_z x (k - 1))
tvtp_gamma_to_list <- function(gamma_vec, n_z, k, z_names = NULL) {
  out <- vector("list", k)
  pos <- 1L
  for (j in seq_len(k)) {
    mat <- matrix(0, nrow = n_z, ncol = k - 1L)
    for (i in seq_len(k - 1L)) {
      mat[, i] <- gamma_vec[pos:(pos + n_z - 1L)]
      pos <- pos + n_z
    }
    if (!is.null(z_names)) rownames(mat) <- z_names
    colnames(mat) <- sprintf("To R%d", seq_len(k - 1L))
    out[[j]] <- mat
  }
  names(out) <- sprintf("From R%d", seq_len(k))
  out
}

unpack_raw_params <- function(param, k, n_S, n_nS, dist, n_z = 0L) {
  has_tvtp <- (n_z > 0L)
  param_sigma <- matrix(param[seq_len(k)], nrow = 1L, ncol = k)

  param_indep_nS <- matrix(0, nrow = n_nS, ncol = 1L)
  if (n_nS > 0L) {
    param_indep_nS[, 1L] <- param[(k + 1L):(k + n_nS)]
  }

  param_indep_S <- matrix(0, nrow = n_S, ncol = k)
  for (i in 0:(k - 1L)) {
    param_indep_S[, i + 1L] <- param[(1L + k + n_nS + i * n_S):(k + n_nS + n_S + n_S * i)]
  }

  pos_after_S <- k + n_nS + n_S * k
  bdist <- base_sym_dist(dist)
  dp_val <- NULL
  if (bdist == "t") {
    dp_val <- matrix(param[(pos_after_S + 1L):(pos_after_S + k)], nrow = 1L, ncol = k)
    pos_after_S <- pos_after_S + k
  } else if (bdist == "GED") {
    dp_val <- matrix(param[(pos_after_S + 1L):(pos_after_S + k)], nrow = 1L, ncol = k)
    pos_after_S <- pos_after_S + k
  }

  skew_val <- NULL
  if (is_skew_dist(dist)) {
    skew_val <- matrix(param[(pos_after_S + 1L):(pos_after_S + k)], nrow = 1L, ncol = k)
    pos_after_S <- pos_after_S + k
  }

  if (has_tvtp) {
    n_tvtp <- n_z * (k - 1L) * k
    gamma_vec <- param[(pos_after_S + 1L):(pos_after_S + n_tvtp)]
    P <- matrix(NA_real_, nrow = k, ncol = k)
    res <- list(
      sigma = param_sigma,
      indep_nS = param_indep_nS,
      indep_S = param_indep_S,
      P = P,
      tvtp_gamma = gamma_vec
    )
  } else {
    P <- matrix(0, nrow = k, ncol = k)
    n_P <- k * (k - 1L)
    P[1:(k - 1L), ] <- param[(length(param) - n_P + 1L):length(param)]
    P[k, ] <- 1 - colSums(P[1:(k - 1L), , drop = FALSE])
    res <- list(
      sigma = param_sigma,
      indep_nS = param_indep_nS,
      indep_S = param_indep_S,
      P = P
    )
  }

  if (bdist == "t") res$v <- dp_val
  if (bdist == "GED") res$K <- dp_val
  if (is_skew_dist(dist)) res$skew <- skew_val
  res
}

# Build a parameter specification object that maps between a reduced free
# unconstrained vector `theta_free` (respecting switching_sigma, switching_dist,
# const_coeff, and TVTP) and the full raw parameter vector `param_raw`.
build_param_spec <- function(k, n_S, n_nS, dist,
                             switching_sigma = TRUE,
                             switching_dist = TRUE,
                             const_coeff = NULL,
                             n_z = 0L,
                             z_names = NULL) {
  has_tvtp <- (n_z > 0L)

  # Sigma mask: length k if switching_sigma else length 1
  n_sig <- if (switching_sigma) k else 1L
  sig_fixed <- rep(NA_real_, n_sig)
  if (!is.null(const_coeff$sigma)) {
    s_in <- as.numeric(const_coeff$sigma)
    if (length(s_in) != n_sig) {
      cli::cli_abort("`const_coeff$sigma` must have length {n_sig}.")
    }
    if (any(!is.na(s_in) & s_in <= 0)) {
      cli::cli_abort("Fixed values in `const_coeff$sigma` must be strictly positive.")
    }
    sig_fixed <- s_in
  }

  # indep_nS mask
  nS_fixed <- rep(NA_real_, n_nS)
  if (!is.null(const_coeff$indep_nS) && n_nS > 0L) {
    ns_in <- as.numeric(const_coeff$indep_nS)
    if (length(ns_in) != n_nS) {
      cli::cli_abort("`const_coeff$indep_nS` must have length {n_nS}.")
    }
    nS_fixed <- ns_in
  }

  # indep_S mask (column-major vector of n_S * k)
  S_fixed <- rep(NA_real_, n_S * k)
  if (!is.null(const_coeff$indep_S)) {
    smat <- as.matrix(const_coeff$indep_S)
    if (!identical(dim(smat), c(as.integer(n_S), as.integer(k)))) {
      cli::cli_abort("`const_coeff$indep_S` must be a {n_S} x {k} matrix.")
    }
    S_fixed <- as.numeric(smat)
  }

  # Dist shape mask (v for t/st, K for GED/sGED)
  bdist <- base_sym_dist(dist)
  has_dist_param <- bdist %in% c("t", "GED")
  n_dp <- if (!has_dist_param) 0L else if (switching_dist) k else 1L
  dp_fixed <- rep(NA_real_, n_dp)
  dp_name <- if (bdist == "t") "v" else if (bdist == "GED") "K" else NULL
  if (has_dist_param && !is.null(const_coeff[[dp_name]])) {
    dp_in <- as.numeric(const_coeff[[dp_name]])
    if (length(dp_in) != n_dp) {
      cli::cli_abort("`const_coeff${dp_name}` must have length {n_dp}.")
    }
    if (bdist == "t" && any(!is.na(dp_in) & dp_in <= 1)) {
      cli::cli_abort("Fixed values in `const_coeff$v` must be > 1.")
    }
    if (bdist == "GED" && any(!is.na(dp_in) & dp_in <= 0)) {
      cli::cli_abort("Fixed values in `const_coeff$K` must be > 0.")
    }
    dp_fixed <- dp_in
  }

  # Skewness parameter mask (skew > 0 for sNormal, st, sGED)
  has_skew <- is_skew_dist(dist)
  n_sk <- if (!has_skew) 0L else if (switching_dist) k else 1L
  skew_fixed <- rep(NA_real_, n_sk)
  if (has_skew && !is.null(const_coeff$skew)) {
    sk_in <- as.numeric(const_coeff$skew)
    if (length(sk_in) != n_sk) {
      cli::cli_abort("`const_coeff$skew` must have length {n_sk}.")
    }
    if (any(!is.na(sk_in) & sk_in <= 0)) {
      cli::cli_abort("Fixed values in `const_coeff$skew` must be > 0.")
    }
    skew_fixed <- sk_in
  }

  # Transition matrix P column-wise mask (only for constant P)
  P_col_fixed <- vector("list", k)
  if (!has_tvtp && !is.null(const_coeff$P)) {
    pmat <- as.matrix(const_coeff$P)
    if (!identical(dim(pmat), c(as.integer(k), as.integer(k)))) {
      cli::cli_abort("`const_coeff$P` must be a {k} x {k} matrix.")
    }
    for (j in seq_len(k)) {
      col_j <- pmat[, j]
      if (all(is.na(col_j))) {
        P_col_fixed[j] <- list(NULL)
      } else if (any(is.na(col_j))) {
        cli::cli_abort("Each column of `const_coeff$P` must be either all `NA` (estimated) or completely specified.")
      } else {
        if (any(col_j < 0) || any(col_j > 1) || abs(sum(col_j) - 1) > 1e-4) {
          cli::cli_abort("Fixed column {j} of `const_coeff$P` must contain probabilities in [0, 1] summing to 1.")
        }
        P_col_fixed[[j]] <- as.numeric(col_j)
      }
    }
  } else if (has_tvtp && !is.null(const_coeff$P)) {
    cli::cli_abort("`const_coeff$P` cannot be combined with time-varying transition probabilities (`tvtp`).")
  }

  n_free_sig <- sum(is.na(sig_fixed))
  n_free_nS <- sum(is.na(nS_fixed))
  n_free_S <- sum(is.na(S_fixed))
  n_free_dp <- sum(is.na(dp_fixed))
  n_free_sk <- sum(is.na(skew_fixed))
  free_P_cols <- if (has_tvtp) integer(0) else which(vapply(P_col_fixed, is.null, logical(1)))
  n_free_P <- if (has_tvtp) as.integer(n_z * (k - 1L) * k) else length(free_P_cols) * (k - 1L)
  n_free <- n_free_sig + n_free_nS + n_free_S + n_free_dp + n_free_sk + n_free_P

  if (n_free == 0L) {
    cli::cli_abort("At least one parameter must be free (unconstrained) to estimate the model.")
  }

  list(
    k = k,
    n_S = n_S,
    n_nS = n_nS,
    dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    sig_fixed = sig_fixed,
    nS_fixed = nS_fixed,
    S_fixed = S_fixed,
    dp_fixed = dp_fixed,
    skew_fixed = skew_fixed,
    P_col_fixed = P_col_fixed,
    free_P_cols = free_P_cols,
    has_tvtp = has_tvtp,
    n_z = as.integer(n_z),
    z_names = z_names,
    n_free = n_free
  )
}

# Pack a full raw parameter vector into the free unconstrained vector theta_free
pack_free_unconstrained <- function(raw_param, spec) {
  coeff <- unpack_raw_params(raw_param, spec$k, spec$n_S, spec$n_nS, spec$dist, n_z = spec$n_z)
  out <- numeric(0)

  # Sigma
  sig_vals <- if (spec$switching_sigma) as.numeric(coeff$sigma) else as.numeric(coeff$sigma[1L])
  free_sig <- is.na(spec$sig_fixed)
  if (any(free_sig)) {
    out <- c(out, log(pmax(sig_vals[free_sig], 1e-8)))
  }

  # indep_nS
  if (spec$n_nS > 0L) {
    free_nS <- is.na(spec$nS_fixed)
    if (any(free_nS)) {
      out <- c(out, as.numeric(coeff$indep_nS)[free_nS])
    }
  }

  # indep_S
  free_S <- is.na(spec$S_fixed)
  if (any(free_S)) {
    out <- c(out, as.numeric(coeff$indep_S)[free_S])
  }

  # Distribution parameter (v or K)
  bdist <- base_sym_dist(spec$dist)
  if (bdist %in% c("t", "GED")) {
    dp_raw <- if (bdist == "t") as.numeric(coeff$v) else as.numeric(coeff$K)
    dp_vals <- if (spec$switching_dist) dp_raw else dp_raw[1L]
    free_dp <- is.na(spec$dp_fixed)
    if (any(free_dp)) {
      if (bdist == "t") {
        out <- c(out, log(pmax(dp_vals[free_dp] - 1, 1e-4)))
      } else {
        out <- c(out, log(pmax(dp_vals[free_dp], 1e-4)))
      }
    }
  }

  # Skewness parameter (log(skew))
  if (is_skew_dist(spec$dist)) {
    sk_raw <- as.numeric(coeff$skew)
    sk_vals <- if (spec$switching_dist) sk_raw else sk_raw[1L]
    free_sk <- is.na(spec$skew_fixed)
    if (any(free_sk)) {
      out <- c(out, log(pmax(sk_vals[free_sk], 1e-4)))
    }
  }

  # Transition parameters
  if (isTRUE(spec$has_tvtp)) {
    out <- c(out, coeff$tvtp_gamma)
  } else {
    for (j in spec$free_P_cols) {
      p_col <- pmax(coeff$P[, j], 1e-8)
      p_col <- p_col / sum(p_col)
      eta_col <- log(p_col[1:(spec$k - 1L)] / p_col[spec$k])
      out <- c(out, eta_col)
    }
  }

  out
}

# Unpack free unconstrained vector theta_free into full raw parameter vector
unpack_free_unconstrained <- function(theta_free, spec) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- theta_free[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  # Sigma
  sig_vec <- spec$sig_fixed
  free_sig <- is.na(sig_vec)
  if (any(free_sig)) {
    sig_vec[free_sig] <- exp(pmin(pmax(take(sum(free_sig)), -20), 20))
  }
  sigma_full <- if (spec$switching_sigma) sig_vec else rep(sig_vec[1L], spec$k)

  # indep_nS
  nS_vec <- spec$nS_fixed
  free_nS <- is.na(nS_vec)
  if (any(free_nS)) {
    nS_vec[free_nS] <- take(sum(free_nS))
  }

  # indep_S
  S_vec <- spec$S_fixed
  free_S <- is.na(S_vec)
  if (any(free_S)) {
    S_vec[free_S] <- take(sum(free_S))
  }

  # Distribution parameter
  bdist <- base_sym_dist(spec$dist)
  dp_full <- numeric(0)
  if (bdist %in% c("t", "GED")) {
    dp_vec <- spec$dp_fixed
    free_dp <- is.na(dp_vec)
    if (any(free_dp)) {
      raw_u <- take(sum(free_dp))
      if (bdist == "t") {
        dp_vec[free_dp] <- 1 + exp(pmin(pmax(raw_u, -12), 12))
      } else {
        dp_vec[free_dp] <- exp(pmin(pmax(raw_u, -8), 8))
      }
    }
    dp_full <- if (spec$switching_dist) dp_vec else rep(dp_vec[1L], spec$k)
  }

  # Skewness parameter
  sk_full <- numeric(0)
  if (is_skew_dist(spec$dist)) {
    sk_vec <- spec$skew_fixed
    free_sk <- is.na(sk_vec)
    if (any(free_sk)) {
      sk_vec[free_sk] <- exp(pmin(pmax(take(sum(free_sk)), -4), 4))
    }
    sk_full <- if (spec$switching_dist) sk_vec else rep(sk_vec[1L], spec$k)
  }

  # Transition parameters
  if (isTRUE(spec$has_tvtp)) {
    gamma_vec <- take(spec$n_z * (spec$k - 1L) * spec$k)
    return(c(sigma_full, nS_vec, S_vec, dp_full, sk_full, gamma_vec))
  }

  P_free <- numeric(spec$k * (spec$k - 1L))
  p_idx <- 1L
  for (j in seq_len(spec$k)) {
    if (is.null(spec$P_col_fixed[[j]])) {
      eta_col <- pmin(pmax(take(spec$k - 1L), -20), 20)
      logits <- c(eta_col, 0)
      m <- max(logits)
      ex <- exp(logits - m)
      probs <- ex / sum(ex)
      P_free[p_idx:(p_idx + spec$k - 2L)] <- probs[1:(spec$k - 1L)]
    } else {
      P_free[p_idx:(p_idx + spec$k - 2L)] <- spec$P_col_fixed[[j]][1:(spec$k - 1L)]
    }
    p_idx <- p_idx + spec$k - 1L
  }

  c(sigma_full, nS_vec, S_vec, dp_full, sk_full, P_free)
}

# Map unconstrained theta_free -> full display vector including all k*k entries of P
# (used for Delta-method standard errors so the last row of P also receives SEs).
unpack_display_params <- function(theta_free, spec) {
  raw_p <- unpack_free_unconstrained(theta_free, spec)
  coeff <- unpack_raw_params(raw_p, spec$k, spec$n_S, spec$n_nS, spec$dist, n_z = spec$n_z)
  bdist <- base_sym_dist(spec$dist)
  dp_part <- if (bdist == "t") {
    as.numeric(coeff$v)
  } else if (bdist == "GED") {
    as.numeric(coeff$K)
  } else {
    numeric(0)
  }
  sk_part <- if (is_skew_dist(spec$dist)) as.numeric(coeff$skew) else numeric(0)
  trans_part <- if (isTRUE(spec$has_tvtp)) {
    coeff$tvtp_gamma
  } else {
    as.numeric(coeff$P) # full k * k matrix in column-major order
  }
  c(
    as.numeric(coeff$sigma),
    as.numeric(coeff$indep_nS),
    as.numeric(coeff$indep_S),
    dp_part,
    sk_part,
    trans_part
  )
}

# Map Delta-method SE vector (matching unpack_display_params) into Coeff_Std list
unpack_display_se <- function(se_display, spec) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- se_display[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  sigma_Std <- matrix(take(spec$k), nrow = 1L, ncol = spec$k)
  indep_nS_Std <- matrix(take(spec$n_nS), nrow = spec$n_nS, ncol = 1L)
  indep_S_Std <- matrix(take(spec$n_S * spec$k), nrow = spec$n_S, ncol = spec$k)

  bdist <- base_sym_dist(spec$dist)
  dp_Std <- NULL
  if (bdist %in% c("t", "GED")) {
    dp_Std <- matrix(take(spec$k), nrow = 1L, ncol = spec$k)
  }
  sk_Std <- NULL
  if (is_skew_dist(spec$dist)) {
    sk_Std <- matrix(take(spec$k), nrow = 1L, ncol = spec$k)
  }

  if (isTRUE(spec$has_tvtp)) {
    n_tvtp <- spec$n_z * (spec$k - 1L) * spec$k
    tvtp_se <- take(n_tvtp)
    out <- list(
      sigma = sigma_Std,
      indep_nS = indep_nS_Std,
      indep_S = indep_S_Std,
      P = matrix(NA_real_, nrow = spec$k, ncol = spec$k),
      tvtp = tvtp_gamma_to_list(tvtp_se, spec$n_z, spec$k, spec$z_names)
    )
  } else {
    P_Std <- matrix(take(spec$k * spec$k), nrow = spec$k, ncol = spec$k)
    out <- list(
      sigma = sigma_Std,
      indep_nS = indep_nS_Std,
      indep_S = indep_S_Std,
      P = P_Std
    )
  }

  if (bdist == "t") out$v <- dp_Std
  if (bdist == "GED") out$K <- dp_Std
  if (is_skew_dist(spec$dist)) out$skew <- sk_Std
  out
}

compute_log_densities <- function(dep, indep_S, indep_nS, Coeff, k, dist) {
  nr <- length(dep)
  nS_part <- if (ncol(indep_nS) > 0L) as.numeric(indep_nS %*% Coeff$indep_nS) else rep(0, nr)
  condMean <- indep_S %*% Coeff$indep_S + nS_part

  bdist <- base_sym_dist(dist)
  dparam <- if (bdist == "t") {
    as.numeric(Coeff$v)
  } else if (bdist == "GED") {
    as.numeric(Coeff$K)
  } else {
    rep(0, k)
  }
  skew_vec <- if (is_skew_dist(dist) && !is.null(Coeff$skew)) {
    as.numeric(Coeff$skew)
  } else {
    rep(1, k)
  }
  log_lik <- univariate_log_densities_cpp(
    dep = as.numeric(dep),
    cond_mean = condMean,
    sigma = as.numeric(Coeff$sigma),
    dist_param = dparam,
    dist = dist,
    skew = skew_vec
  )

  list(condMean = condMean, log_lik = log_lik)
}

#' Log-Likelihood and Hamilton Filter for Markov Switching Regression
#'
#' Evaluates the log-likelihood of a univariate Markov switching regression model
#' using a numerically stable log-space Hamilton filter implemented in C.
#'
#' @param param Numeric vector of raw model parameters: `sigma` (`k`),
#'   `indep_nS` (`n_nS`), `indep_S` (`n_S * k`), optionally `v` (`k` for
#'   Student-t) or `K` (`k` for GED), and the `k * (k - 1)` free transition
#'   probabilities (or `n_z * (k - 1) * k` TVTP logistic parameters when
#'   `tvtp_indep` is supplied).
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep_S Numeric matrix of switching explanatory variables (`nr x n_S`).
#' @param indep_nS Numeric matrix of non-switching explanatory variables (`nr x n_nS`).
#' @param k Integer number of regimes (`>= 2`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param dist Error distribution: `"Normal"`, `"t"`, or `"GED"`.
#' @param type Return type: `"optim"` returns the scalar log-likelihood;
#'   `"filtering"` returns a list with `LL`, `log_ft`, `filtProb`, `predProb`,
#'   `condMean`, `Coeff`, `condStd`, `predMean`, `predStd`, and `stateMean`.
#' @param init_prob Initial state probability specification: `"ergodic"`
#'   (default, stationary distribution of `P`), `"uniform"`, `"first"`, or a
#'   numeric probability vector of length `k`.
#' @param tvtp_indep Optional numeric matrix (`nr x n_z`) of covariates for
#'   Time-Varying Transition Probabilities (TVTP).
#'
#' @return A numeric scalar (when `type = "optim"`) or a named list (when
#'   `type = "filtering"`).
#' @examples
#' data(dep)
#' data(indep)
#' param <- c(0.5, 1.5, 0.2, 0.1, -0.5, 0.5, 0.9, 0.1)
#' ll <- ms_loglik(
#'   param = param,
#'   dep = dep[1:100],
#'   indep_S = indep[1:100, 1, drop = FALSE],
#'   indep_nS = indep[1:100, 2:3, drop = FALSE],
#'   k = 2,
#'   S = c(1, 0, 0),
#'   dist = "Normal",
#'   type = "optim"
#' )
#' ll
#' @export
ms_loglik <- function(param, dep, indep_S, indep_nS, k, S,
                      dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
                      type = c("optim", "filtering"),
                      init_prob = "ergodic",
                      tvtp_indep = NULL) {
  dist <- match.arg(dist)
  type <- match.arg(type)

  nr <- length(dep)
  n_S <- sum(S == 1)
  n_nS <- ncol(indep_nS)
  n_z <- if (is.null(tvtp_indep)) 0L else ncol(tvtp_indep)

  Coeff <- unpack_raw_params(param, k = k, n_S = n_S, n_nS = n_nS, dist = dist, n_z = n_z)
  bdist <- base_sym_dist(dist)

  if (type == "optim") {
    if (any(!is.finite(param)) ||
        any(Coeff$sigma <= 0) ||
        (n_z == 0L && (any(Coeff$P < 0) || any(Coeff$P > 1))) ||
        (bdist == "t" && any(Coeff$v <= 0)) ||
        (bdist == "GED" && any(Coeff$K <= 0)) ||
        (is_skew_dist(dist) && any(Coeff$skew <= 0))) {
      return(-nr * 100)
    }
  }

  dens <- compute_log_densities(dep, indep_S, indep_nS, Coeff, k, dist)

  if (n_z > 0L) {
    P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
    filt <- hamilton_filter_tvtp_cpp(dens$log_lik, P_arr, init_prob = init_prob)
    if (type == "optim") {
      return(filt$ll)
    }
    Coeff$P_t <- P_arr
    Coeff$P <- apply(P_arr, c(1L, 2L), mean)
    Coeff$tvtp <- tvtp_gamma_to_list(Coeff$tvtp_gamma, n_z, k, colnames(tvtp_indep))
    Coeff$tvtp_gamma <- NULL
  } else {
    filt <- hamilton_filter_cpp(dens$log_lik, Coeff$P, init_prob = init_prob)
    if (type == "optim") {
      return(filt$ll)
    }
  }

  var_vec <- regime_innovation_var(Coeff, dist)
  filt_mom <- mixture_moments(filt$filt_prob, dens$condMean, var_vec)
  pred_mom <- mixture_moments(filt$pred_prob, dens$condMean, var_vec)

  list(
    LL = filt$ll,
    log_ft = filt$log_ft,
    filtProb = filt$filt_prob,
    predProb = filt$pred_prob,
    condMean = filt_mom$mean,
    Coeff = Coeff,
    condStd = filt_mom$std,
    predMean = pred_mom$mean,
    predStd = pred_mom$std,
    stateMean = dens$condMean
  )
}
