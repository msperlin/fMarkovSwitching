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

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) return `x`
  invisibly.

- [`summary()`](https://rdrr.io/r/base/summary.html) returns an
  [MS_Model_Summary](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model_Summary.md)
  object.

- [`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
  vector of estimated parameters.

- [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the
  variance-covariance matrix of estimated parameters.

- [`confint()`](https://rdrr.io/r/stats/confint.html) returns a numeric
  matrix with lower and upper confidence limits.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html) returns an object of
  class `"logLik"`.

- [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) return numeric/integer
  scalars.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) return numeric
  vectors.

- [`predict()`](https://rdrr.io/r/stats/predict.html) returns the
  forecast list from
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md).

- `autoplot()` returns a `ggplot2` object.

- `tidy()`, `glance()`, and `augment()` return data frames.
