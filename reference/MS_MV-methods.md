# Methods for `MS_MV_Model` and `MS_MV_Simul` Objects

Standard S7 methods for multivariate Markov switching models and
simulations.

## Arguments

- x, object:

  An
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  or
  [MS_MV_Simul](https://msperlin.github.io/markovswitch/reference/MS_MV_Simul.md)
  object.

- as_list:

  Logical for [`coef()`](https://rdrr.io/r/stats/coef.html): if `FALSE`
  (default), returns a named numeric vector of estimated parameters; if
  `TRUE`, returns `object@Coeff`.

- space:

  Character for [`vcov()`](https://rdrr.io/r/stats/vcov.html):
  `"constrained"` (default) returns the named Delta-method
  variance-covariance matrix matching
  [`coef()`](https://rdrr.io/r/stats/coef.html); `"unconstrained"`
  returns `object@vcov`.

- parm:

  Optional subset of parameters for
  [`confint()`](https://rdrr.io/r/stats/confint.html).

- level:

  Confidence level for
  [`confint()`](https://rdrr.io/r/stats/confint.html) (default `0.95`).

- newdata:

  Optional list of matrices (or single matrix) of new explanatory
  variables. May be omitted for MS-VAR models fitted with
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).

- n_ahead:

  Integer forecast horizon (default `1L`).

- type:

  For [`fitted()`](https://rdrr.io/r/stats/fitted.values.html):
  `"filtered"`, `"predicted"`, or `"smoothed"`. For
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): `"response"`,
  `"predicted"`, or `"standardized"`. For `autoplot()`: `"smooth"`,
  `"filtered"`, or `"regimes"`.

- regime:

  Integer regime index to shade when `autoplot(..., type = "regimes")`
  (default `1L`).

- threshold:

  Probability threshold for regime shading (default `0.5`).

- which:

  Integer vector of plot panels for base
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (subset of
  `1:2`: `1` = filtered probabilities, `2` = smoothed probabilities).

- conf.int:

  Logical for
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html):
  include Wald confidence intervals? Default `FALSE`.

- conf.level:

  Confidence level for `generics::tidy(..., conf.int = TRUE)` (default
  `0.95`).

- include_P:

  Logical for
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html):
  include transition probabilities `P[i|j]`? Default `FALSE`.

- include_tvtp:

  Logical for
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html):
  include TVTP logit coefficients? Default `FALSE`.

- evaluate:

  Logical for [`update()`](https://rdrr.io/r/stats/update.html) (default
  `TRUE`).

- nsim:

  Integer number of simulated series for
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) (default `1`).

- seed:

  Optional integer random seed for
  [`simulate()`](https://rdrr.io/r/stats/simulate.html).

- ...:

  Additional arguments passed to underlying methods.

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) return `x`
  invisibly.

- [`summary()`](https://rdrr.io/r/base/summary.html) returns an
  [MS_Model_Summary](https://msperlin.github.io/markovswitch/reference/MS_Model_Summary.md)
  object (whose [`print()`](https://rdrr.io/r/base/print.html) displays
  the full multivariate inference table).

- [`dim()`](https://rdrr.io/r/base/dim.html) returns a named numeric
  vector `c(nr, nEq, nParameter, k)`.

- [`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
  vector (or structured list if `as_list = TRUE`).

- [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns a named
  variance-covariance matrix (or `NULL`).

- [`confint()`](https://rdrr.io/r/stats/confint.html) returns a numeric
  matrix with lower and upper confidence limits.

- [`sigma()`](https://rdrr.io/r/stats/sigma.html) returns a `k x nEq`
  matrix of regime error standard deviations.

- [`update()`](https://rdrr.io/r/stats/update.html) re-fits the model
  with modified arguments (or returns the call).

- [`anova()`](https://rdrr.io/r/stats/anova.html) returns an `"anova"`
  data frame comparing nested models.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) returns a named
  list of `nsim` simulated `nr x nEq` matrices.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html) returns an object of
  class `"logLik"`.

- [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) return numeric/integer
  scalars.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) return numeric
  matrices (`nr x nEq`).

- [`predict()`](https://rdrr.io/r/stats/predict.html) returns an
  `"ms_forecast"` object from
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md).

- `autoplot()` returns a `ggplot2` object.

- `tidy()`, `glance()`, and `augment()` return data frames.

## See also

[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
[MS_MV_Simul](https://msperlin.github.io/markovswitch/reference/MS_MV_Simul.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md)
