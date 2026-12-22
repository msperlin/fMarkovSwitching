# Internal helpers for multivariate Markov switching models (Multivariate Normal)

mv_unpack_unconstrained <- function(theta, k, nEq, n_S, n_nS, diag_cov) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- theta[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  indep_nS <- vector("list", nEq)
  indep_S <- vector("list", nEq)
  for (eq in seq_len(nEq)) {
    indep_nS[[eq]] <- matrix(take(n_nS[eq]), nrow = n_nS[eq], ncol = 1L)
    indep_S[[eq]] <- matrix(take(n_S[eq] * k), nrow = n_S[eq], ncol = k)
  }

  covMat <- vector("list", k)
  n_lower <- if (diag_cov) 0L else as.integer(nEq * (nEq - 1L) / 2L)
  for (j in seq_len(k)) {
    diag_vals <- exp(pmin(pmax(take(nEq), -15), 15))
    if (diag_cov) {
      covMat[[j]] <- diag(diag_vals^2, nrow = nEq, ncol = nEq)
    } else {
      L <- diag(diag_vals, nrow = nEq, ncol = nEq)
      if (n_lower > 0L) {
        L[lower.tri(L)] <- take(n_lower)
      }
      covMat[[j]] <- tcrossprod(L)
    }
  }

  P <- matrix(0, nrow = k, ncol = k)
  for (j in seq_len(k)) {
    eta_col <- pmin(pmax(take(k - 1L), -20), 20)
    logits <- c(eta_col, 0)
    m <- max(logits)
    ex <- exp(logits - m)
    P[, j] <- ex / sum(ex)
  }

  list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat, P = P)
}

mv_loglik_core <- function(theta, dep, indep_S_list, indep_nS_list,
                           k, nEq, n_S, n_nS, diag_cov,
                           type = c("optim", "filtering")) {
  type <- match.arg(type)
  nr <- nrow(dep)
  Coeff <- mv_unpack_unconstrained(theta, k, nEq, n_S, n_nS, diag_cov)

  # Compute per-regime conditional means (list of k matrices of size nr x nEq)
  cond_means <- vector("list", k)
  log_lik <- matrix(0, nrow = nr, ncol = k)

  for (j in seq_len(k)) {
    mu_j <- matrix(0, nrow = nr, ncol = nEq)
    for (eq in seq_len(nEq)) {
      nS_part <- if (n_nS[eq] > 0L) as.numeric(indep_nS_list[[eq]] %*% Coeff$indep_nS[[eq]]) else rep(0, nr)
      S_part <- if (n_S[eq] > 0L) as.numeric(indep_S_list[[eq]] %*% Coeff$indep_S[[eq]][, j]) else rep(0, nr)
      mu_j[, eq] <- nS_part + S_part
    }
    cond_means[[j]] <- mu_j
    E <- dep - mu_j

    R_chol <- tryCatch(chol(Coeff$covMat[[j]]), error = function(e) NULL)
    if (is.null(R_chol)) {
      if (type == "optim") return(-nr * 100)
      log_lik[, j] <- -1e6
    } else {
      Z <- backsolve(R_chol, t(E), transpose = TRUE)
      quad <- colSums(Z^2)
      log_det <- 2 * sum(log(diag(R_chol)))
      log_lik[, j] <- -0.5 * (nEq * log(2 * pi) + log_det + quad)
    }
  }

  filt <- hamilton_filter_cpp(log_lik, Coeff$P)
  if (type == "optim") {
    return(filt$ll)
  }

  condMean <- matrix(0, nrow = nr, ncol = nEq)
  condStd <- matrix(0, nrow = nr, ncol = nEq)
  for (j in seq_len(k)) {
    w <- filt$filt_prob[, j]
    condMean <- condMean + cond_means[[j]] * w
    sd_j <- sqrt(pmax(diag(Coeff$covMat[[j]]), 0))
    condStd <- condStd + outer(w, sd_j)
  }

  list(
    LL = filt$ll,
    log_ft = filt$log_ft,
    filtProb = filt$filt_prob,
    predProb = filt$pred_prob,
    condMean = condMean,
    condStd = condStd,
    Coeff = Coeff
  )
}

#' Fit a Multivariate Markov Switching Regression Model
#'
#' Estimates a multivariate Markov switching regression system with Multivariate
#' Normal innovations and either diagonal or full regime-dependent covariance
#' matrices.
#'
#' @param dep Numeric matrix (`nr x nEq`, `nEq >= 2`) of dependent series.
#' @param indep A list of `nEq` numeric matrices (one per equation), or a single
#'   numeric matrix shared across all equations.
#' @param S A list of `nEq` switching indicator vectors (`0`/`1`), or a single
#'   vector shared across all equations.
#' @param k Integer number of regimes (`>= 2`).
#' @param diag_cov Logical; if `TRUE` (default), estimate diagonal regime
#'   covariance matrices; if `FALSE`, estimate full symmetric positive-definite
#'   covariance matrices via unconstrained Cholesky factors.
#' @param std_method Standard error estimator: `"hessian"` or `"opg"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, or `"nlminb"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param control Optional list of optimizer control parameters.
#'
#' @return An S7 object of class [MS_MV_Model].
#' @export
#' @examples
#' set.seed(42)
#' P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)
#' coeff <- list(
#'   P = P,
#'   S = list(c(1), c(1)),
#'   nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
#'   S_param = list(matrix(c(0.5, -0.5), 1, 2), matrix(c(-0.3, 0.4), 1, 2)),
#'   covMat = list(diag(c(0.04, 0.04)), diag(c(0.25, 0.25)))
#' )
#' sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
#' fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
#' print(fit)
ms_fit_mv <- function(dep, indep, S, k = 2L, diag_cov = TRUE,
                      std_method = c("hessian", "opg"),
                      optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                      n_starts = 1L, control = list()) {
  dep <- as.matrix(dep)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  if (ncol(dep) < 2L) {
    cli::cli_abort("`dep` must have at least 2 columns for {.fn ms_fit_mv}. Use {.fn ms_fit_matrix} for univariate models.")
  }
  if (!is.numeric(k) || length(k) != 1L || k < 2) {
    cli::cli_abort("`k` must be an integer >= 2.")
  }

  k <- as.integer(k)
  nEq <- ncol(dep)
  nr <- nrow(dep)

  if (!is.list(indep)) {
    indep <- rep(list(as.matrix(indep)), nEq)
  } else {
    indep <- lapply(indep, as.matrix)
  }
  if (length(indep) != nEq) {
    cli::cli_abort("`indep` list length ({length(indep)}) must equal `ncol(dep)` ({nEq}).")
  }

  if (!is.list(S)) {
    S <- rep(list(as.numeric(S)), nEq)
  } else {
    S <- lapply(S, as.numeric)
  }
  if (length(S) != nEq) {
    cli::cli_abort("`S` list length ({length(S)}) must equal `ncol(dep)` ({nEq}).")
  }

  indep_S_list <- vector("list", nEq)
  indep_nS_list <- vector("list", nEq)
  n_S <- integer(nEq)
  n_nS <- integer(nEq)
  theta0 <- numeric(0)

  for (eq in seq_len(nEq)) {
    if (nrow(indep[[eq]]) != nr) {
      cli::cli_abort("`nrow(indep[[{eq}]])` ({nrow(indep[[eq]])}) must equal `nrow(dep)` ({nr}).")
    }
    if (ncol(indep[[eq]]) != length(S[[eq]])) {
      cli::cli_abort("`ncol(indep[[{eq}]])` ({ncol(indep[[eq]])}) must match `length(S[[{eq}]])` ({length(S[[eq]])}).")
    }
    if (!all(S[[eq]] %in% c(0, 1))) {
      cli::cli_abort("`S[[{eq}]]` must contain only `0` and `1` values.")
    }
    s_idx <- which(S[[eq]] == 1)
    ns_idx <- which(S[[eq]] == 0)
    n_S[eq] <- length(s_idx)
    n_nS[eq] <- length(ns_idx)
    indep_S_list[[eq]] <- indep[[eq]][, s_idx, drop = FALSE]
    indep_nS_list[[eq]] <- indep[[eq]][, ns_idx, drop = FALSE]

    ols_nS <- if (n_nS[eq] > 0L) unname(stats::lm(dep[, eq] ~ indep_nS_list[[eq]] - 1)$coefficients) else numeric(0)
    ols_nS[is.na(ols_nS)] <- 0
    ols_S <- if (n_S[eq] > 0L) unname(stats::lm(dep[, eq] ~ indep_S_list[[eq]] - 1)$coefficients) else numeric(0)
    ols_S[is.na(ols_S)] <- 0

    s_init <- numeric(0)
    if (n_S[eq] > 0L) {
      for (j in seq_len(k)) {
        s_init <- c(s_init, ols_S / j)
      }
    }
    theta0 <- c(theta0, ols_nS, s_init)
  }

  # Initial covariance parameters
  sds <- apply(dep, 2, stats::sd)
  sds <- pmax(sds, 1e-4)
  n_lower <- if (diag_cov) 0L else as.integer(nEq * (nEq - 1L) / 2L)
  scales <- seq(1.2, 0.8, length.out = k)
  for (j in seq_len(k)) {
    theta0 <- c(theta0, log(sds * scales[j]), rep(0, n_lower))
  }

  # Initial transition logits
  initial_pii <- 0.9
  P0 <- matrix((1 - initial_pii) / (k - 1), nrow = k, ncol = k)
  diag(P0) <- initial_pii
  for (j in seq_len(k)) {
    theta0 <- c(theta0, log(P0[1:(k - 1L), j] / P0[k, j]))
  }

  neg_ll <- function(th) {
    -mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov, type = "optim")
  }

  best_opt <- run_optimizer(theta0, neg_ll, optimizer = optimizer, control = control)
  n_starts <- as.integer(n_starts)
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      th_try <- theta0 + stats::rnorm(length(theta0), mean = 0, sd = 0.25)
      cand <- tryCatch(run_optimizer(th_try, neg_ll, optimizer = optimizer, control = control),
                       error = function(e) NULL)
      if (!is.null(cand) && is.finite(cand$value) && cand$value < best_opt$value) {
        best_opt <- cand
      }
    }
  }

  filt_out <- mv_loglik_core(best_opt$par, dep, indep_S_list, indep_nS_list,
                             k, nEq, n_S, n_nS, diag_cov, type = "filtering")

  ll_fn <- function(th) {
    mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov, type = "optim")
  }
  log_ft_fn <- function(th) {
    mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov, type = "filtering")$log_ft[-1L]
  }
  vcov_mat <- compute_param_vcov(best_opt$par, ll_fn, log_ft_fn, std_method = std_method)

  smoothProb <- kim_smoother_cpp(filt_out$filtProb, filt_out$predProb, filt_out$Coeff$P)
  stateDur <- 1 / (1 - diag(filt_out$Coeff$P))

  MS_MV_Model(
    filtProb = filt_out$filtProb,
    smoothProb = smoothProb,
    Coeff = filt_out$Coeff,
    condMean = filt_out$condMean,
    condStd = filt_out$condStd,
    LL = -best_opt$value,
    k = k,
    nEq = nEq,
    paramVec = best_opt$par,
    stateDur = stateDur,
    nParameter = length(best_opt$par),
    sizeModel = list(
      nr = nr,
      nEq = nEq,
      n_S = n_S,
      n_nS = n_nS,
      S = S,
      eq_names = colnames(dep)
    ),
    dep = dep,
    indep = indep,
    vcov = vcov_mat,
    convergence = best_opt$convergence,
    diag_cov = diag_cov,
    std_method = std_method,
    optimizer = optimizer
  )
}

#' Simulate a Multivariate Markov Switching Process
#'
#' Simulates an `nEq`-equation Markov switching regression system with
#' Multivariate Normal innovations.
#'
#' @param nr Positive integer number of observations.
#' @param coeff Named list containing `P` (`k x k`), `S` (list of `nEq`
#'   `0`/`1` vectors), `nS_param` (list of `nEq` matrices), `S_param` (list of
#'   `nEq` matrices with `k` columns), and `covMat` (list of `k` symmetric
#'   positive-definite `nEq x nEq` covariance matrices).
#' @param k Integer number of regimes (`>= 2`).
#'
#' @return An S7 object of class [MS_MV_Simul].
#' @export
ms_simulate_mv <- function(nr, coeff, k = 2L) {
  if (!is.numeric(nr) || length(nr) != 1L || nr <= 0) {
    cli::cli_abort("`nr` must be a positive integer.")
  }
  if (!is.matrix(coeff$P) || !identical(dim(coeff$P), c(as.integer(k), as.integer(k)))) {
    cli::cli_abort("`coeff$P` must be a {k} x {k} matrix.")
  }
  if (any(abs(colSums(coeff$P) - 1) > 1e-3) || any(coeff$P < 0) || any(coeff$P > 1)) {
    cli::cli_abort("Columns of `coeff$P` must be valid probability vectors summing to 1.")
  }

  nr <- as.integer(nr)
  k <- as.integer(k)
  nEq <- length(coeff$S)
  if (nEq < 2L) {
    cli::cli_abort("`coeff$S` must be a list of length >= 2 for multivariate simulation.")
  }

  u <- stats::runif(nr)
  States <- simulate_states_cpp(nr, coeff$P, u)

  indep <- vector("list", nEq)
  dep <- matrix(0, nrow = nr, ncol = nEq)

  # Pre-draw MVN errors per regime
  err_list <- vector("list", k)
  for (j in seq_len(k)) {
    R_chol <- chol(coeff$covMat[[j]])
    err_list[[j]] <- matrix(stats::rnorm(nr * nEq), nrow = nr, ncol = nEq) %*% R_chol
  }

  for (eq in seq_len(nEq)) {
    S_eq <- coeff$S[[eq]]
    n_indep <- length(S_eq)
    X_eq <- matrix(stats::rnorm(nr * n_indep), nrow = nr, ncol = n_indep)
    indep[[eq]] <- X_eq
    s_idx <- which(S_eq == 1)
    ns_idx <- which(S_eq == 0)

    nS_contrib <- if (length(ns_idx) > 0L) as.numeric(X_eq[, ns_idx, drop = FALSE] %*% coeff$nS_param[[eq]]) else rep(0, nr)
    mu_eq <- nS_contrib
    for (j in seq_len(k)) {
      s_contrib <- if (length(s_idx) > 0L) as.numeric(X_eq[, s_idx, drop = FALSE] %*% coeff$S_param[[eq]][, j]) else rep(0, nr)
      mu_eq <- mu_eq + States[, j] * (s_contrib + err_list[[j]][, eq])
    }
    dep[, eq] <- mu_eq
  }

  MS_MV_Simul(
    nr = nr,
    dep = dep,
    indep = indep,
    Coeff = coeff,
    S = coeff$S,
    trueStates = States,
    k = k,
    nEq = nEq
  )
}

#' Forecast from a Fitted Multivariate `MS_MV_Model`
#'
#' Computes 1-step or multi-step ahead forecasts of conditional means,
#' conditional standard deviations, regime covariance matrices, and state
#' probabilities.
#'
#' @param object An S7 object of class [MS_MV_Model].
#' @param newdata A list of `nEq` matrices (or a single matrix shared across
#'   equations) with either 1 row or `n_ahead` rows.
#' @param n_ahead Positive integer forecast horizon (default `1L`).
#'
#' @return A named list with `condMean` (`n_ahead x nEq`), `condStd`
#'   (`n_ahead x nEq`), `condCov` (list of `n_ahead` covariance matrices), and
#'   `stateProb` (`n_ahead x k`).
#' @export
ms_forecast_mv <- function(object, newdata, n_ahead = 1L) {
  if (!S7::S7_inherits(object, MS_MV_Model)) {
    cli::cli_abort("`object` must be an S7 object of class {.cls MS_MV_Model}.")
  }
  nEq <- object@nEq
  k <- object@k
  if (!is.list(newdata)) {
    newdata <- rep(list(as.matrix(newdata)), nEq)
  } else {
    newdata <- lapply(newdata, as.matrix)
  }
  if (length(newdata) != nEq) {
    cli::cli_abort("`newdata` list length ({length(newdata)}) must equal `nEq` ({nEq}).")
  }

  n_ahead <- as.integer(n_ahead)
  if (nrow(newdata[[1L]]) > 1L && n_ahead == 1L) {
    n_ahead <- nrow(newdata[[1L]])
  }
  for (eq in seq_len(nEq)) {
    if (nrow(newdata[[eq]]) == 1L && n_ahead > 1L) {
      newdata[[eq]] <- newdata[[eq]][rep(1L, n_ahead), , drop = FALSE]
    }
    if (nrow(newdata[[eq]]) != n_ahead) {
      cli::cli_abort("`nrow(newdata[[{eq}]])` must be 1 or equal to `n_ahead` ({n_ahead}).")
    }
  }

  condMean <- matrix(0, nrow = n_ahead, ncol = nEq)
  condStd <- matrix(0, nrow = n_ahead, ncol = nEq)
  condCov <- vector("list", n_ahead)
  stateProb <- matrix(0, nrow = n_ahead, ncol = k)

  cur_prob <- as.numeric(object@filtProb[object@sizeModel$nr, ])
  Coeff <- object@Coeff

  for (h in seq_len(n_ahead)) {
    cur_prob <- as.numeric(Coeff$P %*% cur_prob)
    stateProb[h, ] <- cur_prob

    cov_h <- matrix(0, nrow = nEq, ncol = nEq)
    for (j in seq_len(k)) {
      cov_h <- cov_h + cur_prob[j] * Coeff$covMat[[j]]
    }
    condCov[[h]] <- cov_h
    condStd[h, ] <- sqrt(pmax(diag(cov_h), 0))

    for (eq in seq_len(nEq)) {
      S_eq <- object@sizeModel$S[[eq]]
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      x_h <- newdata[[eq]][h, , drop = FALSE]
      nS_part <- if (length(ns_idx) > 0L) as.numeric(x_h[, ns_idx, drop = FALSE] %*% Coeff$indep_nS[[eq]]) else 0
      mean_eq <- nS_part
      for (j in seq_len(k)) {
        s_part <- if (length(s_idx) > 0L) as.numeric(x_h[, s_idx, drop = FALSE] %*% Coeff$indep_S[[eq]][, j]) else 0
        mean_eq <- mean_eq + cur_prob[j] * s_part
      }
      condMean[h, eq] <- mean_eq
    }
  }

  list(condMean = condMean, condStd = condStd, condCov = condCov, stateProb = stateProb)
}
