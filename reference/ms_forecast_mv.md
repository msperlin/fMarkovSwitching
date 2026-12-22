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
