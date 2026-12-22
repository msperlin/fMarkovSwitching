# Forecast from a Fitted Multivariate `MS_MV_Model`

Computes 1-step or multi-step ahead forecasts of conditional means,
conditional standard deviations, regime covariance matrices, and state
probabilities.

## Usage

``` r
ms_forecast_mv(object, newdata, n_ahead = 1L)
```

## Arguments

- object:

  An S7 object of class
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md).

- newdata:

  A list of `nEq` matrices (or a single matrix shared across equations)
  with either 1 row or `n_ahead` rows.

- n_ahead:

  Positive integer forecast horizon (default `1L`).

## Value

A named list with `condMean` (`n_ahead x nEq`), `condStd`
(`n_ahead x nEq`), `condCov` (list of `n_ahead` covariance matrices),
and `stateProb` (`n_ahead x k`).
