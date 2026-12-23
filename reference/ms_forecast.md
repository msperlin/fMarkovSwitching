# Forecast Conditional Mean, Volatility, Quantiles & Tail Risk

Computes 1-step or multi-step ahead forecasts of the conditional mean,
conditional standard deviation (and covariance matrices for multivariate
models, including between-regime variance via the Law of Total
Variance), regime probabilities, and (for univariate models) optional
predictive quantiles, Value-at-Risk (`VaR`), and Expected Shortfall
(`ES`) from a fitted `MS_Model` or `MS_MV_Model` object. For MS-AR /
MS-VAR models fitted with
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
omitting `newdata` performs dynamic multi-step forecasting (analytic
recursive or Monte Carlo simulation).

## Usage

``` r
ms_forecast(
  object,
  newdata = NULL,
  n_ahead = 1L,
  tvtp_newdata = NULL,
  method = c("analytic", "simulate"),
  n_sim = 500L,
  level = 0.95,
  quantiles = NULL,
  var_level = NULL,
  init_prob = NULL
)
```

## Arguments

- object:

  An S7 object of class `MS_Model` or `MS_MV_Model`.

- newdata:

  Optional matrix or data frame of new explanatory variables (1 row for
  1-step ahead, or `n_ahead` rows for multi-step ahead), or for
  `MS_MV_Model`, a list of `nEq` matrices (or a single matrix shared
  across equations). May be omitted (`NULL`) for MS-AR / MS-VAR models
  fitted via
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
  to run dynamic multi-step forecasting.

- n_ahead:

  Positive integer number of forecast horizons (default `1L`). If
  `nrow(newdata) > 1` and `n_ahead == 1L`, `n_ahead` is automatically
  set to `nrow(newdata)`.

- tvtp_newdata:

  Optional matrix or data frame of new TVTP covariates for models fitted
  with time-varying transition probabilities. If omitted for a TVTP
  model, the last in-sample TVTP covariate row is held constant.

- method:

  Forecasting method when running dynamic MS-AR forecasts: `"analytic"`
  (recursive conditional expectation, default) or `"simulate"` (Monte
  Carlo simulation returning `lower` and `upper` predictive intervals).

- n_sim:

  Integer number of Monte Carlo paths when `method = "simulate"`
  (default `500L`).

- level:

  Confidence level for simulation intervals (default `0.95`).

- quantiles:

  Optional numeric vector of probabilities in `(0, 1)` (e.g.,
  `c(0.05, 0.5, 0.95)`) at which to compute predictive mixture
  quantiles.

- var_level:

  Optional tail probability in `(0, 0.5)` (e.g., `0.05` for 5% tail
  risk) at which to compute Value-at-Risk (`VaR`) and Expected Shortfall
  (`ES`).

- init_prob:

  Optional numeric probability vector of length `k` giving the
  current-period state probabilities from which to forecast forward.
  Defaults to the final filtered probability row of `object@filtProb`.

## Value

A named list with:

- `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional
  means

- `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional
  standard deviations

- `stateProb`: `n_ahead x k` numeric matrix of forecasted regime
  probabilities

- `quantiles`: optional `n_ahead x length(quantiles)` matrix of
  predictive quantiles

- `VaR`, `ES`: optional `n_ahead x 1` matrices of Value-at-Risk and
  Expected Shortfall

- `lower`, `upper`: `n_ahead x 1` predictive interval bounds (when
  `method = "simulate"`)

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
ms_forecast(fit, newdata = df[201:205, ], n_ahead = 5,
            quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
#> $condMean
#>              [,1]
#> [1,] -0.009335865
#> [2,] -0.020514629
#> [3,]  0.001490039
#> [4,] -0.005556626
#> [5,]  0.017364764
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03521054
#> [2,] 0.03378292
#> [3,] 0.03259370
#> [4,] 0.03161033
#> [5,] 0.03080248
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8379654 0.1620346
#> [2,] 0.7430412 0.2569588
#> [3,] 0.6676719 0.3323281
#> [4,] 0.6078291 0.3921709
#> [5,] 0.5603143 0.4396857
#> 
#> $quantiles
#>            q0.05         q0.5      q0.95
#> [1,] -0.06896227 -0.008438662 0.04799801
#> [2,] -0.07857510 -0.019339848 0.03401842
#> [3,] -0.05506713  0.002782549 0.05365040
#> [4,] -0.06071659 -0.004225364 0.04462836
#> [5,] -0.03653238  0.018696544 0.06592937
#> 
#> $VaR
#>             [,1]
#> [1,] -0.06896227
#> [2,] -0.07857510
#> [3,] -0.05506713
#> [4,] -0.06071659
#> [5,] -0.03653238
#> 
#> $ES
#>             [,1]
#> [1,] -0.08508360
#> [2,] -0.09502323
#> [3,] -0.07181531
#> [4,] -0.07773249
#> [5,] -0.05378033
#> 
```
