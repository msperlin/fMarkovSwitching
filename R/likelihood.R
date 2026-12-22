# Internal helpers for parameter unpacking and unconstrained reparameterization

unpack_raw_params <- function(param, k, n_S, n_nS, dist) {
  P <- matrix(0, nrow = k, ncol = k)
  n_P <- k * (k - 1L)
  P[1:(k - 1L), ] <- param[(length(param) - n_P + 1L):length(param)]
  P[k, ] <- 1 - colSums(P[1:(k - 1L), , drop = FALSE])

  param_sigma <- matrix(param[seq_len(k)], nrow = 1L, ncol = k)

  param_indep_nS <- matrix(0, nrow = n_nS, ncol = 1L)
  if (n_nS > 0L) {
    param_indep_nS[, 1L] <- param[(k + 1L):(k + n_nS)]
  }

  param_indep_S <- matrix(0, nrow = n_S, ncol = k)
  for (i in 0:(k - 1L)) {
    param_indep_S[, i + 1L] <- param[(1L + k + n_nS + i * n_S):(k + n_nS + n_S + n_S * i)]
  }

  if (dist == "t") {
    idx_v_start <- k + n_nS + n_S * k + 1L
    v <- matrix(param[idx_v_start:(idx_v_start + k - 1L)], nrow = 1L, ncol = k)
    list(sigma = param_sigma, indep_nS = param_indep_nS, indep_S = param_indep_S, P = P, v = v)
  } else if (dist == "GED") {
    idx_K_start <- k + n_nS + n_S * k + 1L
    K <- matrix(param[idx_K_start:(idx_K_start + k - 1L)], nrow = 1L, ncol = k)
    list(sigma = param_sigma, indep_nS = param_indep_nS, indep_S = param_indep_S, P = P, K = K)
  } else {
    list(sigma = param_sigma, indep_nS = param_indep_nS, indep_S = param_indep_S, P = P)
  }
}

# Build a parameter specification object that maps between a reduced free
# unconstrained vector `theta_free` (respecting switching_sigma, switching_dist,
# and const_coeff) and the full raw parameter vector `param_raw`.
build_param_spec <- function(k, n_S, n_nS, dist,
                             switching_sigma = TRUE,
                             switching_dist = TRUE,
                             const_coeff = NULL) {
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

  # Dist shape mask (v for t, K for GED)
  has_dist_param <- dist %in% c("t", "GED")
  n_dp <- if (!has_dist_param) 0L else if (switching_dist) k else 1L
  dp_fixed <- rep(NA_real_, n_dp)
  dp_name <- if (dist == "t") "v" else if (dist == "GED") "K" else NULL
  if (has_dist_param && !is.null(const_coeff[[dp_name]])) {
    dp_in <- as.numeric(const_coeff[[dp_name]])
    if (length(dp_in) != n_dp) {
      cli::cli_abort("`const_coeff${dp_name}` must have length {n_dp}.")
    }
    if (dist == "t" && any(!is.na(dp_in) & dp_in <= 1)) {
      cli::cli_abort("Fixed values in `const_coeff$v` must be > 1.")
    }
    if (dist == "GED" && any(!is.na(dp_in) & dp_in <= 0)) {
      cli::cli_abort("Fixed values in `const_coeff$K` must be > 0.")
    }
    dp_fixed <- dp_in
  }

  # Transition matrix P column-wise mask (each column either all NA or fixed probs)
  P_col_fixed <- vector("list", k)
  if (!is.null(const_coeff$P)) {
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
  }

  n_free_sig <- sum(is.na(sig_fixed))
  n_free_nS <- sum(is.na(nS_fixed))
  n_free_S <- sum(is.na(S_fixed))
  n_free_dp <- sum(is.na(dp_fixed))
  free_P_cols <- which(vapply(P_col_fixed, is.null, logical(1)))
  n_free_P <- length(free_P_cols) * (k - 1L)
  n_free <- n_free_sig + n_free_nS + n_free_S + n_free_dp + n_free_P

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
    P_col_fixed = P_col_fixed,
    free_P_cols = free_P_cols,
    n_free = n_free
  )
}

# Pack a full raw parameter vector into the free unconstrained vector theta_free
pack_free_unconstrained <- function(raw_param, spec) {
  coeff <- unpack_raw_params(raw_param, spec$k, spec$n_S, spec$n_nS, spec$dist)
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
  if (spec$dist %in% c("t", "GED")) {
    dp_raw <- if (spec$dist == "t") as.numeric(coeff$v) else as.numeric(coeff$K)
    dp_vals <- if (spec$switching_dist) dp_raw else dp_raw[1L]
    free_dp <- is.na(spec$dp_fixed)
    if (any(free_dp)) {
      if (spec$dist == "t") {
        out <- c(out, log(pmax(dp_vals[free_dp] - 1, 1e-4)))
      } else {
        out <- c(out, log(pmax(dp_vals[free_dp], 1e-4)))
      }
    }
  }

  # Free columns of P
  for (j in spec$free_P_cols) {
    p_col <- pmax(coeff$P[, j], 1e-8)
    p_col <- p_col / sum(p_col)
    eta_col <- log(p_col[1:(spec$k - 1L)] / p_col[spec$k])
    out <- c(out, eta_col)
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
  dp_full <- numeric(0)
  if (spec$dist %in% c("t", "GED")) {
    dp_vec <- spec$dp_fixed
    free_dp <- is.na(dp_vec)
    if (any(free_dp)) {
      raw_u <- take(sum(free_dp))
      if (spec$dist == "t") {
        dp_vec[free_dp] <- 1 + exp(pmin(pmax(raw_u, -12), 12))
      } else {
        dp_vec[free_dp] <- exp(pmin(pmax(raw_u, -8), 8))
      }
    }
    dp_full <- if (spec$switching_dist) dp_vec else rep(dp_vec[1L], spec$k)
  }

  # Transition matrix P (free k*(k-1) entries)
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

  c(sigma_full, nS_vec, S_vec, dp_full, P_free)
}

# Pack/unpack free RAW parameters directly (for Hessian/OPG SE computation in raw space)
pack_free_raw <- function(raw_param, spec) {
  coeff <- unpack_raw_params(raw_param, spec$k, spec$n_S, spec$n_nS, spec$dist)
  out <- numeric(0)

  sig_vals <- if (spec$switching_sigma) as.numeric(coeff$sigma) else as.numeric(coeff$sigma[1L])
  if (any(is.na(spec$sig_fixed))) out <- c(out, sig_vals[is.na(spec$sig_fixed)])

  if (spec$n_nS > 0L && any(is.na(spec$nS_fixed))) {
    out <- c(out, as.numeric(coeff$indep_nS)[is.na(spec$nS_fixed)])
  }
  if (any(is.na(spec$S_fixed))) {
    out <- c(out, as.numeric(coeff$indep_S)[is.na(spec$S_fixed)])
  }
  if (spec$dist %in% c("t", "GED")) {
    dp_raw <- if (spec$dist == "t") as.numeric(coeff$v) else as.numeric(coeff$K)
    dp_vals <- if (spec$switching_dist) dp_raw else dp_raw[1L]
    if (any(is.na(spec$dp_fixed))) out <- c(out, dp_vals[is.na(spec$dp_fixed)])
  }
  for (j in spec$free_P_cols) {
    out <- c(out, coeff$P[1:(spec$k - 1L), j])
  }
  out
}

unpack_free_raw <- function(free_raw, spec) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- free_raw[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  sig_vec <- spec$sig_fixed
  free_sig <- is.na(sig_vec)
  if (any(free_sig)) sig_vec[free_sig] <- take(sum(free_sig))
  sigma_full <- if (spec$switching_sigma) sig_vec else rep(sig_vec[1L], spec$k)

  nS_vec <- spec$nS_fixed
  free_nS <- is.na(nS_vec)
  if (any(free_nS)) nS_vec[free_nS] <- take(sum(free_nS))

  S_vec <- spec$S_fixed
  free_S <- is.na(S_vec)
  if (any(free_S)) S_vec[free_S] <- take(sum(free_S))

  dp_full <- numeric(0)
  if (spec$dist %in% c("t", "GED")) {
    dp_vec <- spec$dp_fixed
    free_dp <- is.na(dp_vec)
    if (any(free_dp)) dp_vec[free_dp] <- take(sum(free_dp))
    dp_full <- if (spec$switching_dist) dp_vec else rep(dp_vec[1L], spec$k)
  }

  P_free <- numeric(spec$k * (spec$k - 1L))
  p_idx <- 1L
  for (j in seq_len(spec$k)) {
    if (is.null(spec$P_col_fixed[[j]])) {
      P_free[p_idx:(p_idx + spec$k - 2L)] <- take(spec$k - 1L)
    } else {
      P_free[p_idx:(p_idx + spec$k - 2L)] <- spec$P_col_fixed[[j]][1:(spec$k - 1L)]
    }
    p_idx <- p_idx + spec$k - 1L
  }

  c(sigma_full, nS_vec, S_vec, dp_full, P_free)
}

# Map a vector of free-parameter SEs into Coeff_Std list matching Coeff
unpack_free_se <- function(se_free, spec) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- se_free[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  sig_se <- rep(0, length(spec$sig_fixed))
  free_sig <- is.na(spec$sig_fixed)
  if (any(free_sig)) sig_se[free_sig] <- take(sum(free_sig))
  sigma_Std <- matrix(if (spec$switching_sigma) sig_se else rep(sig_se[1L], spec$k),
                      nrow = 1L, ncol = spec$k)

  nS_se <- rep(0, spec$n_nS)
  free_nS <- is.na(spec$nS_fixed)
  if (any(free_nS)) nS_se[free_nS] <- take(sum(free_nS))
  indep_nS_Std <- matrix(nS_se, nrow = spec$n_nS, ncol = 1L)

  S_se <- rep(0, spec$n_S * spec$k)
  free_S <- is.na(spec$S_fixed)
  if (any(free_S)) S_se[free_S] <- take(sum(free_S))
  indep_S_Std <- matrix(S_se, nrow = spec$n_S, ncol = spec$k)

  dp_Std <- NULL
  if (spec$dist %in% c("t", "GED")) {
    dp_se <- rep(0, length(spec$dp_fixed))
    free_dp <- is.na(spec$dp_fixed)
    if (any(free_dp)) dp_se[free_dp] <- take(sum(free_dp))
    dp_Std <- matrix(if (spec$switching_dist) dp_se else rep(dp_se[1L], spec$k),
                     nrow = 1L, ncol = spec$k)
  }

  P_Std <- matrix(NA_real_, nrow = spec$k, ncol = spec$k)
  for (j in seq_len(spec$k)) {
    if (is.null(spec$P_col_fixed[[j]])) {
      P_Std[1:(spec$k - 1L), j] <- take(spec$k - 1L)
    } else {
      P_Std[, j] <- 0
    }
  }

  out <- list(
    sigma = sigma_Std,
    indep_nS = indep_nS_Std,
    indep_S = indep_S_Std,
    P = P_Std
  )
  if (spec$dist == "t") out$v <- dp_Std
  if (spec$dist == "GED") out$K <- dp_Std
  out
}

compute_log_densities <- function(dep, indep_S, indep_nS, Coeff, k, dist) {
  nr <- length(dep)
  condMean <- matrix(0, nrow = nr, ncol = k)
  log_lik <- matrix(0, nrow = nr, ncol = k)

  nS_part <- if (ncol(indep_nS) > 0L) as.numeric(indep_nS %*% Coeff$indep_nS) else rep(0, nr)

  for (j in seq_len(k)) {
    condMean[, j] <- as.numeric(indep_S %*% Coeff$indep_S[, j]) + nS_part
    resid <- as.numeric(dep) - condMean[, j]
    sig <- Coeff$sigma[1L, j]
    if (dist == "Normal") {
      log_lik[, j] <- stats::dnorm(resid, mean = 0, sd = sig, log = TRUE)
    } else if (dist == "t") {
      df_j <- Coeff$v[1L, j]
      log_lik[, j] <- stats::dt(resid / sig, df = df_j, log = TRUE) - log(sig)
    } else {
      K_j <- Coeff$K[1L, j]
      log_lik[, j] <- -0.5 * abs(resid / sig)^(1 / K_j) - (K_j + 1) * log(2) - log(sig) - lgamma(K_j + 1)
    }
  }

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
#'   probabilities.
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep_S Numeric matrix of switching explanatory variables (`nr x n_S`).
#' @param indep_nS Numeric matrix of non-switching explanatory variables (`nr x n_nS`).
#' @param k Integer number of regimes (`>= 2`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param dist Error distribution: `"Normal"`, `"t"`, or `"GED"`.
#' @param type Return type: `"optim"` returns the scalar log-likelihood;
#'   `"filtering"` returns a list with `LL`, `log_ft`, `filtProb`, `predProb`,
#'   `condMean`, `Coeff`, and `condStd`.
#'
#' @return A numeric scalar (when `type = "optim"`) or a named list (when
#'   `type = "filtering"`).
#' @export
ms_loglik <- function(param, dep, indep_S, indep_nS, k, S,
                      dist = c("Normal", "t", "GED"),
                      type = c("optim", "filtering")) {
  dist <- match.arg(dist)
  type <- match.arg(type)

  nr <- length(dep)
  n_S <- sum(S == 1)
  n_nS <- ncol(indep_nS)

  Coeff <- unpack_raw_params(param, k = k, n_S = n_S, n_nS = n_nS, dist = dist)

  if (type == "optim") {
    if (any(!is.finite(param)) ||
        any(Coeff$sigma <= 0) ||
        any(Coeff$P < 0) ||
        any(Coeff$P > 1) ||
        (dist == "t" && any(Coeff$v <= 0)) ||
        (dist == "GED" && any(Coeff$K <= 0))) {
      return(-nr * 100)
    }
  }

  dens <- compute_log_densities(dep, indep_S, indep_nS, Coeff, k, dist)
  filt <- hamilton_filter_cpp(dens$log_lik, Coeff$P)

  if (type == "optim") {
    return(filt$ll)
  }

  list(
    LL = filt$ll,
    log_ft = filt$log_ft,
    filtProb = filt$filt_prob,
    predProb = filt$pred_prob,
    condMean = (dens$condMean * filt$filt_prob) %*% matrix(1, nrow = k, ncol = 1L),
    Coeff = Coeff,
    condStd = filt$filt_prob %*% t(Coeff$sigma)
  )
}

#' Legacy Likelihood Function for Markov Switching Regression
#'
#' Backward-compatible wrapper around [ms_loglik()]. Supports both direct
#' argument passing and the legacy `.GlobalEnv` lookup used by `fMarkovSwitching`
#' 1.0.
#'
#' @param param Numeric vector of raw model parameters.
#' @param dep Optional dependent variable vector/matrix (falls back to `.GlobalEnv`).
#' @param indep_S Optional switching explanatory matrix (falls back to `.GlobalEnv`).
#' @param indep_nS Optional non-switching explanatory matrix (falls back to `.GlobalEnv`).
#' @param k Optional integer number of regimes (falls back to `.GlobalEnv`).
#' @param S Optional switching indicator vector (falls back to `.GlobalEnv`).
#' @param distIn Optional distribution `"Normal"`, `"t"`, or `"GED"` (falls back to `.GlobalEnv`).
#' @param typeCall Optional `"optim"` or `"filtering"` (falls back to `.GlobalEnv`).
#'
#' @return A numeric scalar (when `typeCall = "optim"`) or a list of filtered
#'   outputs (when `typeCall = "filtering"`).
#' @export
MS_Regress_Lik <- function(param, dep, indep_S, indep_nS, k, S, distIn, typeCall) {
  if (missing(dep)) dep <- mget("dep", envir = .GlobalEnv, mode = "numeric")$dep
  if (missing(indep_S)) indep_S <- mget("indep_S", envir = .GlobalEnv, mode = "numeric")$indep_S
  if (missing(indep_nS)) indep_nS <- mget("indep_nS", envir = .GlobalEnv, mode = "numeric")$indep_nS
  if (missing(k)) k <- mget("k", envir = .GlobalEnv, mode = "numeric")$k
  if (missing(S)) S <- mget("S", envir = .GlobalEnv, mode = "numeric")$S
  if (missing(distIn)) distIn <- mget("distIn", envir = .GlobalEnv, mode = "character")$distIn
  if (missing(typeCall)) typeCall <- mget("typeCall", envir = .GlobalEnv, mode = "character")$typeCall

  res <- ms_loglik(
    param = param,
    dep = dep,
    indep_S = indep_S,
    indep_nS = indep_nS,
    k = k,
    S = S,
    dist = distIn,
    type = typeCall
  )

  if (typeCall == "filtering") {
    res$predProb <- NULL
    res$log_ft <- NULL
  }
  res
}
