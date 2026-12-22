#' Fit a Markov Switching Regression Model (Matrix Interface)
#'
#' Estimates a univariate Markov switching regression model by maximum
#' likelihood using unconstrained reparameterization, C++-accelerated Hamilton
#' filtering, and backward Kim smoothing.
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector of length `ncol(indep)` with `1`
#'   for switching variables and `0` for non-switching variables.
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"` or `"t"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#'   Values `> 1` add random perturbations around the OLS-based start to guard
#'   against local optima.
#' @param control Optional list of control parameters passed to [stats::optim()].
#'
#' @return An S7 object of class [MS_Model].
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
#' summary(fit)
ms_fit_matrix <- function(dep, indep, S, k = 2L, dist = "Normal",
                          n_starts = 1L, control = list()) {
  dep <- as.matrix(dep)
  indep <- as.matrix(indep)

  if (!is.character(dist) || length(dist) != 1L || !(dist %in% c("Normal", "t"))) {
    cli::cli_abort("`dist` must be either {.val Normal} or {.val t}.")
  }
  if (ncol(dep) > 1L) {
    cli::cli_abort("`dep` must be a vector or single-column matrix, not a {ncol(dep)}-column matrix.")
  }
  if (nrow(dep) != nrow(indep)) {
    cli::cli_abort("The number of rows in `dep` ({nrow(dep)}) must equal the number of rows in `indep` ({nrow(indep)}).")
  }
  if (!is.numeric(k) || length(k) != 1L || k < 2 || sum(S) == 0) {
    cli::cli_abort("`k` must be an integer >= 2 and `S` must contain at least one `1`.")
  }
  if (ncol(indep) != length(S)) {
    cli::cli_abort("The number of columns in `indep` ({ncol(indep)}) must match the length of `S` ({length(S)}).")
  }
  if (!all(S %in% c(0, 1))) {
    cli::cli_abort("`S` must contain only `0` and `1` values.")
  }
  if (!is.numeric(n_starts) || length(n_starts) != 1L || n_starts < 1) {
    cli::cli_abort("`n_starts` must be a positive integer.")
  }

  k <- as.integer(k)
  n_starts <- as.integer(n_starts)
  nr <- nrow(dep)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)

  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]
  only_S <- (n_nS == 0L)

  OLS_indep_nS <- if (!only_S) {
    unname(stats::lm(dep ~ indep_nS - 1)$coefficients)
  } else {
    numeric(0)
  }
  OLS_indep_nS[is.na(OLS_indep_nS)] <- 0

  OLS_indep_S <- unname(stats::lm(dep ~ indep_S - 1)$coefficients)
  OLS_indep_S[is.na(OLS_indep_S)] <- 0

  param0_indep_S <- OLS_indep_S
  for (i in 2:k) {
    param0_indep_S <- c(param0_indep_S, OLS_indep_S / i)
  }

  initial_pii <- 0.9
  param0_P <- rep((1 - initial_pii) / (k - 1), k * (k - 1L))
  my_seq <- seq(1L, k * (k - 1L), by = k)
  param0_P[my_seq] <- initial_pii

  sd_dep <- max(stats::sd(dep), 1e-4)
  sigma0 <- sd_dep * seq(1.2, 0.8, length.out = k)

  if (dist == "Normal") {
    param0 <- c(sigma0, OLS_indep_nS, param0_indep_S, param0_P)
  } else {
    param0 <- c(sigma0, OLS_indep_nS, param0_indep_S, rep(10, k), param0_P)
  }

  theta0 <- pack_unconstrained(param0, k = k, n_S = n_S, n_nS = n_nS, dist = dist)

  neg_ll_unc <- function(theta) {
    raw_p <- unpack_unconstrained(theta, k = k, n_S = n_S, n_nS = n_nS, dist = dist)
    -ms_loglik(raw_p, dep = dep, indep_S = indep_S, indep_nS = indep_nS,
               k = k, S = S, dist = dist, type = "optim")
  }

  opt_ctrl <- utils::modifyList(list(maxit = 2000L, reltol = 1e-8), control)

  run_one_start <- function(th) {
    res <- stats::optim(par = th, fn = neg_ll_unc, method = "BFGS", control = opt_ctrl)
    if (res$convergence != 0L) {
      res2 <- stats::optim(par = res$par, fn = neg_ll_unc, method = "Nelder-Mead",
                           control = list(maxit = 2000L))
      if (res2$value < res$value) {
        res <- res2
      }
    }
    res
  }

  best_opt <- run_one_start(theta0)
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      th_try <- theta0 + stats::rnorm(length(theta0), mean = 0, sd = 0.25)
      cand <- tryCatch(run_one_start(th_try), error = function(e) NULL)
      if (!is.null(cand) && is.finite(cand$value) && cand$value < best_opt$value) {
        best_opt <- cand
      }
    }
  }

  param_hat <- unpack_unconstrained(best_opt$par, k = k, n_S = n_S, n_nS = n_nS, dist = dist)
  ll_hat <- -best_opt$value

  specOut <- ms_loglik(
    param = param_hat,
    dep = dep,
    indep_S = indep_S,
    indep_nS = indep_nS,
    k = k,
    S = S,
    dist = dist,
    type = "filtering"
  )

  # Raw-parameter Hessian and variance-covariance matrix
  raw_ll_fn <- function(par) {
    ms_loglik(par, dep = dep, indep_S = indep_S, indep_nS = indep_nS,
              k = k, S = S, dist = dist, type = "optim")
  }

  hess <- tryCatch(stats::optimHess(param_hat, raw_ll_fn), error = function(e) NULL)
  vcov_mat <- NULL
  stdCoeff <- rep(NaN, length(param_hat))

  if (!is.null(hess)) {
    inv_res <- try(solve(-hess), silent = TRUE)
    if (!inherits(inv_res, "try-error")) {
      vcov_mat <- inv_res
      stdCoeff <- suppressWarnings(sqrt(diag(vcov_mat)))
    }
  }

  sigma_Std <- matrix(stdCoeff[seq_len(k)], nrow = 1L, ncol = k)
  indep_nS_Std <- matrix(0, nrow = n_nS, ncol = 1L)
  if (n_nS > 0L) {
    indep_nS_Std[, 1L] <- stdCoeff[(k + 1L):(k + n_nS)]
  }
  indep_S_Std <- matrix(0, nrow = n_S, ncol = k)
  for (i in 0:(k - 1L)) {
    indep_S_Std[, i + 1L] <- stdCoeff[(1L + k + n_nS + i * n_S):(k + n_nS + n_S + n_S * i)]
  }

  if (dist == "t") {
    idx_v_start <- k + n_nS + n_S * k + 1L
    v_Std <- matrix(stdCoeff[idx_v_start:(idx_v_start + k - 1L)], nrow = 1L, ncol = k)
    Coeff_Std <- list(sigma = sigma_Std, indep_nS = indep_nS_Std, indep_S = indep_S_Std, v = v_Std)
  } else {
    Coeff_Std <- list(sigma = sigma_Std, indep_nS = indep_nS_Std, indep_S = indep_S_Std)
  }

  stateDur <- 1 / (1 - diag(specOut$Coeff$P))
  smoothProb <- kim_smoother_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P)

  sizeModel <- list(
    n_nS = n_nS,
    n_S = n_S,
    nr = nr,
    nIndep = nIndep,
    S_S = S_S,
    S_nS = S_nS,
    S = as.numeric(S)
  )

  MS_Model(
    filtProb = specOut$filtProb,
    smoothProb = smoothProb,
    Coeff = specOut$Coeff,
    condMean = specOut$condMean,
    condStd = specOut$condStd,
    Coeff_Std = Coeff_Std,
    LL = ll_hat,
    k = k,
    paramVec = param_hat,
    stateDur = stateDur,
    nParameter = length(param_hat),
    sizeModel = sizeModel,
    distrib = dist,
    dep = dep,
    indep = indep,
    vcov = vcov_mat,
    convergence = best_opt$convergence
  )
}

#' Fit a Markov Switching Regression Model (Formula Interface)
#'
#' Estimates a univariate Markov switching regression model specified using a
#' standard R [stats::formula] and data frame.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param switching Optional specification of which predictors switch across
#'   regimes. May be `NULL` (all predictors switch), a one-sided formula such as
#'   `~ 1` or `~ x1` (matched against the columns of `model.matrix(formula)`),
#'   or a numeric/logical `0`/`1` vector matching `ncol(model.matrix(formula))`.
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"` or `"t"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param control Optional list of control parameters passed to [stats::optim()].
#'
#' @return An S7 object of class [MS_Model].
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = dep[1:200], x1 = indep[1:200, 2], x2 = indep[1:200, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)
#' summary(fit)
ms_fit <- function(formula, data, switching = NULL, k = 2L,
                   dist = c("Normal", "t"), n_starts = 1L, control = list()) {
  dist <- match.arg(dist)
  if (!inherits(formula, "formula")) {
    cli::cli_abort("`formula` must be an R {.cls formula} object.")
  }
  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a {.cls data.frame}.")
  }

  mf <- stats::model.frame(formula, data = data)
  dep <- stats::model.response(mf)
  X <- stats::model.matrix(formula, data = mf)

  if (is.null(switching)) {
    S <- rep(1L, ncol(X))
    sw_formula <- NULL
  } else if (inherits(switching, "formula")) {
    X_sw <- stats::model.matrix(switching, data = mf)
    S <- as.integer(colnames(X) %in% colnames(X_sw))
    if (sum(S) == 0L) {
      cli::cli_abort("None of the terms in `switching` matched columns of `model.matrix(formula)`.")
    }
    sw_formula <- switching
  } else {
    S <- as.integer(switching)
    sw_formula <- NULL
  }

  fit <- ms_fit_matrix(
    dep = dep,
    indep = X,
    S = S,
    k = k,
    dist = dist,
    n_starts = n_starts,
    control = control
  )

  fit@formula <- formula
  fit@switching_formula <- sw_formula
  fit
}

#' Estimate a Markov Switching Regression Model (Legacy Interface)
#'
#' Backward-compatible wrapper around [ms_fit_matrix()].
#'
#' @param dep Dependent variable vector or 1-column matrix.
#' @param indep Matrix of explanatory variables.
#' @param S Switching indicator vector (`1` = switching, `0` = non-switching).
#' @param k Integer number of states (`>= 2`).
#' @param distIn Error distribution: `"Normal"` or `"t"`.
#'
#' @return An S7 object of class [MS_Model].
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' myModel <- MS_Regress_Fit(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
#' print(myModel)
MS_Regress_Fit <- function(dep, indep, S, k = 2, distIn = "Normal") {
  ms_fit_matrix(dep = dep, indep = indep, S = S, k = k, dist = distIn)
}
