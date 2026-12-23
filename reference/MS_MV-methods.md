# Methods for `MS_MV_Model` and `MS_MV_Simul` Objects

Standard S7 methods for multivariate Markov switching models and
simulations.

## Arguments

- x, object:

  An
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  or
  [MS_MV_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Simul.md)
  object.

- newdata:

  Optional list of matrices (or single matrix) of new explanatory
  variables. May be omitted for MS-VAR models fitted with
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).

- n_ahead:

  Integer forecast horizon (default `1L`).

- type:

  For [`fitted()`](https://rdrr.io/r/stats/fitted.values.html):
  `"filtered"`, `"predicted"`, or `"smoothed"`. For
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): `"response"`,
  `"predicted"`, or `"standardized"`. For `autoplot()`: `"smooth"` or
  `"filtered"`.

- ...:

  Additional arguments passed to underlying methods.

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
  matrices (`nr x nEq`).

- [`predict()`](https://rdrr.io/r/stats/predict.html) returns the
  forecast list from
  [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md).

- `autoplot()` returns a `ggplot2` object.

- `tidy()`, `glance()`, and `augment()` return data frames.
