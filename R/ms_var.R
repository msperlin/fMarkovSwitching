#' Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)
#'
#' Convenience wrapper that constructs lagged design matrices for a univariate
#' Markov switching autoregressive model (MS-AR, when `dep` has 1 column) or a
#' multivariate Markov switching vector autoregression (MS-VAR, when `dep` has
#' 2 or more columns).
#'
#' @param dep Numeric vector or matrix (`nr x nEq`) of endogenous time series.
#' @param n_lag Positive integer number of autoregressive lags (`>= 1`).
#' @param k Integer number of regimes (`>= 2`).
#' @param intercept Logical; include a switching intercept in each equation?
#'   Default `TRUE`.
#' @param diag_cov Logical; for MS-VAR (`nEq >= 2`), estimate diagonal (`TRUE`)
#'   or full (`FALSE`) regime covariance matrices.
#' @param dist Error distribution for univariate MS-AR (`"Normal"`, `"t"`, or
#'   `"GED"`). Multivariate MS-VAR uses `"Normal"`.
#' @param std_method Standard error estimator: `"hessian"` or `"opg"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, or `"nlminb"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param control Optional list of optimizer control parameters.
#'
#' @return An [MS_Model] (when `dep` is univariate) or an [MS_MV_Model] (when
#'   `dep` is multivariate).
#' @export
#' @examples
#' data(gnp_hamilton)
#' gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
#' fit_ar <- ms_var_fit(gnp_growth, n_lag = 1, k = 2, intercept = TRUE)
#' summary(fit_ar)
ms_var_fit <- function(dep, n_lag = 1L, k = 2L, intercept = TRUE,
                       diag_cov = FALSE,
                       dist = c("Normal", "t", "GED"),
                       std_method = c("hessian", "opg"),
                       optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                       n_starts = 1L,
                       control = list()) {
  dep <- as.matrix(dep)
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  if (!is.numeric(n_lag) || length(n_lag) != 1L || n_lag < 1) {
    cli::cli_abort("`n_lag` must be a positive integer >= 1.")
  }
  n_lag <- as.integer(n_lag)
  nr <- nrow(dep)
  nEq <- ncol(dep)
  if (nr <= n_lag + 2L) {
    cli::cli_abort("`dep` has too few observations ({nr}) for `n_lag = {n_lag}`.")
  }

  dep_trimmed <- dep[(n_lag + 1L):nr, , drop = FALSE]
  nr_eff <- nrow(dep_trimmed)

  lag_blocks <- vector("list", n_lag)
  lag_names <- character(0)
  base_names <- if (!is.null(colnames(dep))) colnames(dep) else sprintf("y%d", seq_len(nEq))
  for (l in seq_len(n_lag)) {
    lag_blocks[[l]] <- dep[(n_lag + 1L - l):(nr - l), , drop = FALSE]
    lag_names <- c(lag_names, sprintf("%s_lag%d", base_names, l))
  }
  X_lags <- do.call(cbind, lag_blocks)
  colnames(X_lags) <- lag_names

  if (isTRUE(intercept)) {
    X <- cbind("(Intercept)" = rep(1, nr_eff), X_lags)
  } else {
    X <- X_lags
  }

  S_vec <- rep(1L, ncol(X))

  if (nEq == 1L) {
    fit <- ms_fit_matrix(
      dep = dep_trimmed,
      indep = X,
      S = S_vec,
      k = k,
      dist = dist,
      std_method = std_method,
      optimizer = optimizer,
      n_starts = n_starts,
      control = control
    )
    fit@sizeModel$n_lag <- n_lag
    fit@sizeModel$is_var <- TRUE
    return(fit)
  }

  if (dist != "Normal") {
    cli::cli_abort("Multivariate MS-VAR currently supports only `dist = 'Normal'`.")
  }

  fit <- ms_fit_mv(
    dep = dep_trimmed,
    indep = X,
    S = S_vec,
    k = k,
    diag_cov = diag_cov,
    std_method = std_method,
    optimizer = optimizer,
    n_starts = n_starts,
    control = control
  )
  fit@sizeModel$n_lag <- n_lag
  fit@sizeModel$is_var <- TRUE
  fit
}
