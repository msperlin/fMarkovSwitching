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
  } else {
    list(sigma = param_sigma, indep_nS = param_indep_nS, indep_S = param_indep_S, P = P)
  }
}

pack_unconstrained <- function(raw_param, k, n_S, n_nS, dist) {
  coeff <- unpack_raw_params(raw_param, k, n_S, n_nS, dist)
  log_sigma <- log(pmax(as.numeric(coeff$sigma), 1e-8))
  nS_vec <- as.numeric(coeff$indep_nS)
  S_vec <- as.numeric(coeff$indep_S)

  eta_P <- numeric(k * (k - 1L))
  idx <- 1L
  for (j in seq_len(k)) {
    p_col <- pmax(coeff$P[, j], 1e-8)
    p_col <- p_col / sum(p_col)
    eta_col <- log(p_col[1:(k - 1L)] / p_col[k])
    eta_P[idx:(idx + k - 2L)] <- eta_col
    idx <- idx + k - 1L
  }

  if (dist == "t") {
    log_v_m1 <- log(pmax(as.numeric(coeff$v) - 1, 1e-4))
    c(log_sigma, nS_vec, S_vec, log_v_m1, eta_P)
  } else {
    c(log_sigma, nS_vec, S_vec, eta_P)
  }
}

unpack_unconstrained <- function(theta, k, n_S, n_nS, dist) {
  sigma <- exp(pmin(pmax(theta[seq_len(k)], -20), 20))
  nS_vec <- if (n_nS > 0L) theta[(k + 1L):(k + n_nS)] else numeric(0)
  idx_S_start <- k + n_nS + 1L
  idx_S_end <- k + n_nS + n_S * k
  S_vec <- theta[idx_S_start:idx_S_end]

  if (dist == "t") {
    idx_v_start <- idx_S_end + 1L
    idx_v_end <- idx_S_end + k
    v <- 1 + exp(pmin(pmax(theta[idx_v_start:idx_v_end], -12), 12))
    idx_P_start <- idx_v_end + 1L
  } else {
    v <- NULL
    idx_P_start <- idx_S_end + 1L
  }

  eta_P <- theta[idx_P_start:length(theta)]
  P_free <- numeric(k * (k - 1L))
  idx <- 1L
  for (j in seq_len(k)) {
    eta_col <- pmin(pmax(eta_P[idx:(idx + k - 2L)], -20), 20)
    logits <- c(eta_col, 0)
    m <- max(logits)
    ex <- exp(logits - m)
    probs <- ex / sum(ex)
    P_free[idx:(idx + k - 2L)] <- probs[1:(k - 1L)]
    idx <- idx + k - 1L
  }

  if (dist == "t") {
    c(sigma, nS_vec, S_vec, v, P_free)
  } else {
    c(sigma, nS_vec, S_vec, P_free)
  }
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
    } else {
      df_j <- Coeff$v[1L, j]
      log_lik[, j] <- stats::dt(resid / sig, df = df_j, log = TRUE) - log(sig)
    }
  }

  list(condMean = condMean, log_lik = log_lik)
}

#' Log-Likelihood and Hamilton Filter for Markov Switching Regression
#'
#' Evaluates the log-likelihood of a univariate Markov switching regression model
#' using a numerically stable log-space Hamilton filter implemented in C++.
#'
#' @param param Numeric vector of raw model parameters: `sigma` (`k`),
#'   `indep_nS` (`n_nS`), `indep_S` (`n_S * k`), optionally `v` (`k` for
#'   Student-t), and the `k * (k - 1)` free transition probabilities.
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep_S Numeric matrix of switching explanatory variables (`nr x n_S`).
#' @param indep_nS Numeric matrix of non-switching explanatory variables (`nr x n_nS`).
#' @param k Integer number of regimes (`>= 2`).
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param dist Error distribution: `"Normal"` or `"t"`.
#' @param type Return type: `"optim"` returns the scalar log-likelihood;
#'   `"filtering"` returns a list with `LL`, `filtProb`, `predProb`, `condMean`,
#'   `Coeff`, and `condStd`.
#'
#' @return A numeric scalar (when `type = "optim"`) or a named list (when
#'   `type = "filtering"`).
#' @export
ms_loglik <- function(param, dep, indep_S, indep_nS, k, S,
                      dist = c("Normal", "t"),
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
        (dist == "t" && any(Coeff$v <= 0))) {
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
#' @param distIn Optional distribution `"Normal"` or `"t"` (falls back to `.GlobalEnv`).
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
  }
  res
}
