# Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)

Convenience wrapper that constructs lagged design matrices for a
univariate Markov switching autoregressive model (MS-AR, when `dep` has
1 column) or a multivariate Markov switching vector autoregression
(MS-VAR, when `dep` has 2 or more columns).

## Usage

``` r
ms_var_fit(
  dep,
  n_lag = 1L,
  k = 2L,
  intercept = TRUE,
  diag_cov = FALSE,
  dist = c("Normal", "t", "GED"),
  std_method = c("hessian", "opg"),
  optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
  n_starts = 1L,
  control = list()
)
```

## Arguments

- dep:

  Numeric vector or matrix (`nr x nEq`) of endogenous time series.

- n_lag:

  Positive integer number of autoregressive lags (`>= 1`).

- k:

  Integer number of regimes (`>= 2`).

- intercept:

  Logical; include a switching intercept in each equation? Default
  `TRUE`.

- diag_cov:

  Logical; for MS-VAR (`nEq >= 2`), estimate diagonal (`TRUE`) or full
  (`FALSE`) regime covariance matrices.

- dist:

  Error distribution for univariate MS-AR (`"Normal"`, `"t"`, or
  `"GED"`). Multivariate MS-VAR uses `"Normal"`.

- std_method:

  Standard error estimator: `"hessian"` or `"opg"`.

- optimizer:

  Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, or `"nlminb"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- control:

  Optional list of optimizer control parameters.

## Value

An
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
(when `dep` is univariate) or an
[MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
(when `dep` is multivariate).

## Examples

``` r
data(gnp_hamilton)
gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
fit_ar <- ms_var_fit(gnp_growth, n_lag = 1, k = 2, intercept = TRUE)
summary(fit_ar)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 134 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 426.6307
#> • AIC: -837.2614 | BIC: -814.0787
#> • Expected regime durations: R1 = 3.81, R2 = 6.40 periods
```
