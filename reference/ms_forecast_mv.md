# Forecast from a Fitted Multivariate `MS_MV_Model`

Computes 1-step or multi-step ahead forecasts of conditional means,
conditional standard deviations, regime covariance matrices (including
between-regime variance via the Law of Total Variance), and state
probabilities. For MS-VAR models fitted with
[`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md),
omitting `newdata` performs dynamic multi-step forecasting.

## Usage

``` r
ms_forecast_mv(
  object,
  newdata = NULL,
  n_ahead = 1L,
  method = c("analytic", "simulate"),
  n_sim = 500L,
  level = 0.95
)
```

## Arguments

- object:

  An S7 object of class
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md).

- newdata:

  Optional list of `nEq` matrices (or a single matrix shared across
  equations) with either 1 row or `n_ahead` rows. May be omitted
  (`NULL`) for MS-VAR models fitted via
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
  to run dynamic multi-step forecasting.

- n_ahead:

  Positive integer forecast horizon (default `1L`).

- method:

  Forecasting method when running dynamic MS-VAR forecasts: `"analytic"`
  (recursive conditional expectation, default) or `"simulate"` (Monte
  Carlo simulation with predictive intervals).

- n_sim:

  Integer number of Monte Carlo paths when `method = "simulate"`
  (default `500L`).

- level:

  Confidence level for simulation intervals (default `0.95`).

## Value

A named list with `condMean` (`n_ahead x nEq`), `condStd`
(`n_ahead x nEq`), `condCov` (list of `n_ahead` covariance matrices),
and `stateProb` (`n_ahead x k`), plus `lower` and `upper` when
`method = "simulate"`.

## Examples

``` r
set.seed(42)
coeff <- list(
  P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
  S = list(c(1, 0), c(1, 0)),
  nS_param = list(matrix(0.5, 1, 1), matrix(-0.3, 1, 1)),
  S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
  covMat = list(diag(c(0.25, 0.25)), diag(c(1.0, 1.0)))
)
sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
newdata <- list(matrix(c(1, 0), 1, 2), matrix(c(1, 0), 1, 2))
fc <- ms_forecast_mv(fit, newdata = newdata, n_ahead = 2)
fc$condMean
#>           [,1]       [,2]
#> [1,] 0.6888711 -0.7819304
#> [2,] 0.5658731 -0.6534421
```
