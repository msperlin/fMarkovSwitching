# Methods for `MS_Model` Objects

Standard S7 methods for printing, summarizing, extracting model
quantities, predicting, plotting, and tidying fitted
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
objects.

## Arguments

- x, object:

  An
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  object.

- newdata:

  Optional matrix or data frame of new explanatory variables for
  [`predict()`](https://rdrr.io/r/stats/predict.html). May be omitted
  for MS-AR models fitted with
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).

- n_ahead:

  Integer number of forecast steps ahead (default `1L`).

- type:

  For [`fitted()`](https://rdrr.io/r/stats/fitted.values.html):
  `"filtered"` (default), `"predicted"` (1-step-ahead), or `"smoothed"`.
  For [`residuals()`](https://rdrr.io/r/stats/residuals.html):
  `"response"` (default), `"predicted"`, or `"standardized"`. For
  `autoplot()`: `"smooth"` or `"filtered"`.

- ...:

  Additional arguments passed to underlying methods (e.g.
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)).
