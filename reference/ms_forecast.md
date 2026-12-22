# Forecast Conditional Mean, Volatility, Quantiles & Tail Risk from `MS_Model`

Computes 1-step or multi-step ahead forecasts of the conditional mean,
conditional standard deviation (including between-regime variance via
the Law of Total Variance), regime probabilities, and optional
predictive quantiles, Value-at-Risk (`VaR`), and Expected Shortfall
(`ES`) from a fitted
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
object. For MS-AR models fitted with
[`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md),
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
  var_level = NULL
)
```

## Arguments

- object:

  An S7 object of class
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).

- newdata:

  Optional matrix of new explanatory variables (1 row for 1-step ahead,
  or `n_ahead` rows for multi-step ahead), or a data frame when `object`
  was fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md).
  May be omitted (`NULL`) for MS-AR models fitted via
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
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
fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
ms_forecast(fit, newdata = indep[201:205, ], n_ahead = 5,
            quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
#> $condMean
#>              [,1]
#> [1,] -0.009338789
#> [2,] -0.020516911
#> [3,]  0.001488624
#> [4,] -0.005558603
#> [5,]  0.017362280
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03521092
#> [2,] 0.03378326
#> [3,] 0.03259400
#> [4,] 0.03161060
#> [5,] 0.03080272
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8379721 0.1620279
#> [2,] 0.7430424 0.2569576
#> [3,] 0.6676694 0.3323306
#> [4,] 0.6078242 0.3921758
#> [5,] 0.5603079 0.4396921
#> 
#> $quantiles
#>            q0.05         q0.5      q0.95
#> [1,] -0.06896631 -0.008441065 0.04799491
#> [2,] -0.07857883 -0.019341403 0.03401548
#> [3,] -0.05507023  0.002781946 0.05364800
#> [4,] -0.06072042 -0.004226502 0.04462520
#> [5,] -0.03653682  0.018694898 0.06592558
#> 
#> $VaR
#>             [,1]
#> [1,] -0.06896631
#> [2,] -0.07857883
#> [3,] -0.05507023
#> [4,] -0.06072042
#> [5,] -0.03653682
#> 
#> $ES
#>             [,1]
#> [1,] -0.08508770
#> [2,] -0.09502706
#> [3,] -0.07181854
#> [4,] -0.07773648
#> [5,] -0.05378499
#> 
```
