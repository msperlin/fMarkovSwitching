# Forecast Conditional Mean and Volatility from a Fitted `MS_Model`

Computes 1-step or multi-step ahead forecasts of the conditional mean,
conditional standard deviation, and regime probabilities from a fitted
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
object.

## Usage

``` r
ms_forecast(object, newdata, n_ahead = 1L)
```

## Arguments

- object:

  An S7 object of class
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).

- newdata:

  Matrix of new explanatory variables (1 row for 1-step ahead, or
  `n_ahead` rows for multi-step ahead), or a data frame when `object`
  was fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md).

- n_ahead:

  Positive integer number of forecast horizons (default `1L`). If
  `nrow(newdata) > 1` and `n_ahead == 1L`, `n_ahead` is automatically
  set to `nrow(newdata)`.

## Value

A named list with:

- `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional
  means

- `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional
  standard deviations

- `stateProb`: `n_ahead x k` numeric matrix of forecasted regime
  probabilities

## Examples

``` r
data(dep)
data(indep)
fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
ms_forecast(fit, newdata = indep[201:205, ], n_ahead = 5)
#> $condMean
#>              [,1]
#> [1,] -0.008909926
#> [2,] -0.019629328
#> [3,]  0.002026237
#> [4,] -0.005123021
#> [5,]  0.016907783
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03458590
#> [2,] 0.03251694
#> [3,] 0.03090170
#> [4,] 0.02964069
#> [5,] 0.02865622
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8134974 0.1865026
#> [2,] 0.7093015 0.2906985
#> [3,] 0.6279559 0.3720441
#> [4,] 0.5644495 0.4355505
#> [5,] 0.5148701 0.4851299
#> 
```
