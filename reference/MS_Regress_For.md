# 1-Step-Ahead Forecast for a Markov Switching Model (Legacy Interface)

Backward-compatible wrapper around
[`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md).

## Usage

``` r
MS_Regress_For(myModel, newIndep)
```

## Arguments

- myModel:

  An S7 object of class
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).

- newIndep:

  Matrix (1 row) of explanatory variables for `t + 1`.

## Value

A list with `condMean` and `condStd` (`1 x 1` numeric matrices).
