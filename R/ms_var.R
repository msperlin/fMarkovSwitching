#' Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)
#'
#' Convenience wrapper that constructs lagged design matrices for a univariate
#' Markov switching autoregressive model (MS-AR, when `dep` has 1 column) or a
#' multivariate Markov switching vector autoregression (MS-VAR, when `dep` has
#' 2 or more columns). Supports Krolzig-style switching specifications
#' (intercept-only MSI, autoregressive-only MSA, or all coefficients switching),
#' homoskedastic or heteroskedastic regimes, and dynamic multi-step forecasting
#' via [ms_forecast()] / [ms_forecast_mv()] / `predict()`.
#'
#' @param dep Numeric vector or matrix (`nr x nEq`) of endogenous time series.
#' @param n_lag Positive integer number of autoregressive lags (`>= 1`).
#' @param k Integer number of regimes (`>= 2`).
#' @param intercept Logical; include an intercept in each equation? Default `TRUE`.
#' @param switching Character specifying which mean coefficients switch across
#'   regimes: `"all"` (default, intercept and AR lags switch), `"intercept"`
#'   (MSI-AR / MSI-VAR: only intercept switches), `"ar"` (MSA-AR / MSA-VAR:
#'   only AR lags switch), or a custom `0`/`1` numeric vector of length
#'   `intercept + n_lag * ncol(dep)`.
#' @param switching_sigma Logical; for univariate MS-AR, should error variance
#'   switch across regimes? Default `TRUE`.
#' @param diag_cov Logical; for MS-VAR (`nEq >= 2`), estimate diagonal (`TRUE`)
#'   or full (`FALSE`) regime covariance matrices.
#' @param dist Error distribution for univariate MS-AR (`"Normal"`, `"t"`, or
#'   `"GED"`). Multivariate MS-VAR uses `"Normal"`.
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`,
#'   `"nlminb"`, `"EM"`, or `"EM-BFGS"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps (length `nrow(dep)`
#'   or `nrow(dep) - n_lag`). Automatically extracted for `ts`/`zoo`/`xts` inputs.
#' @param parallel Logical; parallelize multi-start optimization on Unix?
#' @param progress Logical; show `cli` progress bar during multi-start?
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
                       switching = "all",
                       switching_sigma = TRUE,
                       diag_cov = FALSE,
                       dist = c("Normal", "t", "GED"),
                       init_prob = "ergodic",
                       std_method = c("hessian", "opg", "sandwich"),
                       optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
                       n_starts = 1L,
                       sort_regimes = FALSE,
                       time_index = NULL,
                       parallel = FALSE,
                       progress = FALSE,
                       control = list()) {
  dep_orig <- dep
  dep <- as.matrix(dep)
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  validate_finite_numeric(dep, "dep")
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

  if (is.null(time_index)) {
    ti_full <- extract_time_index(x = dep_orig, nr = nr)
    time_index_eff <- if (!is.null(ti_full)) ti_full[(n_lag + 1L):nr] else NULL
  } else if (length(time_index) == nr) {
    time_index_eff <- time_index[(n_lag + 1L):nr]
  } else if (length(time_index) == nr_eff) {
    time_index_eff <- time_index
  } else {
    cli::cli_abort("`length(time_index)` ({length(time_index)}) must equal {nr} or {nr_eff}.")
  }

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

  n_cols <- ncol(X)
  if (is.character(switching) && length(switching) == 1L) {
    switching <- match.arg(switching, c("all", "intercept", "ar"))
    if (switching == "all") {
      S_vec <- rep(1L, n_cols)
    } else if (switching == "intercept") {
      if (!isTRUE(intercept)) {
        cli::cli_abort("`switching = 'intercept'` requires `intercept = TRUE`.")
      }
      S_vec <- c(1L, rep(0L, n_cols - 1L))
    } else {
      # "ar"
      if (isTRUE(intercept)) {
        S_vec <- c(0L, rep(1L, n_cols - 1L))
      } else {
        S_vec <- rep(1L, n_cols)
      }
    }
  } else if (is.numeric(switching)) {
    if (length(switching) != n_cols) {
      cli::cli_abort("Numeric `switching` vector must have length {n_cols}.")
    }
    S_vec <- as.integer(switching)
  } else {
    cli::cli_abort("`switching` must be {.val all}, {.val intercept}, {.val ar}, or a `0`/`1` vector.")
  }

  if (nEq == 1L) {
    fit <- ms_fit_matrix(
      dep = dep_trimmed,
      indep = X,
      S = S_vec,
      k = k,
      dist = dist,
      switching_sigma = switching_sigma,
      init_prob = init_prob,
      std_method = std_method,
      optimizer = optimizer,
      n_starts = n_starts,
      sort_regimes = sort_regimes,
      time_index = time_index_eff,
      parallel = parallel,
      progress = progress,
      control = control
    )
    fit@sizeModel$n_lag <- n_lag
    fit@sizeModel$is_var <- TRUE
    fit@sizeModel$intercept <- isTRUE(intercept)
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
    init_prob = init_prob,
    std_method = std_method,
    optimizer = optimizer,
    n_starts = n_starts,
    sort_regimes = sort_regimes,
    time_index = time_index_eff,
    parallel = parallel,
    progress = progress,
    control = control
  )
  fit@sizeModel$n_lag <- n_lag
  fit@sizeModel$is_var <- TRUE
  fit@sizeModel$intercept <- isTRUE(intercept)
  fit
}
