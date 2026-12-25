# Methods for `MS_Model` Objects

Standard S7 methods for printing, summarizing, extracting model
quantities, predicting, updating, simulating, comparing, plotting, and
tidying fitted
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
objects.

## Arguments

- x, object:

  An
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object.

- as_list:

  Logical for [`coef()`](https://rdrr.io/r/stats/coef.html): if `FALSE`
  (default), returns a named numeric vector of estimated parameters
  matching [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html); if `TRUE`, returns the
  structured parameter list `object@Coeff` (equivalent to
  [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)).

- space:

  Character for [`vcov()`](https://rdrr.io/r/stats/vcov.html):
  `"constrained"` (default) returns the named Delta-method
  variance-covariance matrix in the parameter space of
  [`coef()`](https://rdrr.io/r/stats/coef.html); `"unconstrained"`
  returns the raw optimizer covariance matrix `object@vcov`.

- parm:

  Optional character or integer subset of parameters for
  [`confint()`](https://rdrr.io/r/stats/confint.html).

- level:

  Confidence level for
  [`confint()`](https://rdrr.io/r/stats/confint.html) (default `0.95`).

- newdata:

  Optional matrix or data frame of new explanatory variables for
  [`predict()`](https://rdrr.io/r/stats/predict.html). May be omitted
  for MS-AR models fitted with
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).

- n_ahead:

  Integer number of forecast steps ahead (default `1L`).

- type:

  For [`fitted()`](https://rdrr.io/r/stats/fitted.values.html):
  `"filtered"` (default), `"predicted"` (1-step-ahead), or `"smoothed"`.
  For [`residuals()`](https://rdrr.io/r/stats/residuals.html):
  `"response"` (default), `"predicted"`, or `"standardized"`. For
  `autoplot()`: `"smooth"` (default), `"filtered"`, or `"regimes"`
  (series with shaded high-probability regime bands).

- regime:

  Integer regime index to shade when `autoplot(..., type = "regimes")`
  (default `1L`).

- threshold:

  Probability threshold in `(0, 1)` used to shade regime spans when
  `autoplot(..., type = "regimes")` (default `0.5`).

- which:

  Integer vector of plot panels for base
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (subset of
  `1:4`: `1` = filtered probabilities, `2` = smoothed probabilities, `3`
  = conditional mean, `4` = conditional standard deviation).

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
  include TVTP logit coefficients (when present)? Default `FALSE`.

- formula.:

  Optional updated formula for
  [`update()`](https://rdrr.io/r/stats/update.html).

- evaluate:

  Logical for [`update()`](https://rdrr.io/r/stats/update.html):
  evaluate the updated call (`TRUE`, default) or return the unevaluated
  call (`FALSE`).

- nsim:

  Integer number of simulated series for
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) (default `1`).

- seed:

  Optional integer random seed for
  [`simulate()`](https://rdrr.io/r/stats/simulate.html).

- ...:

  Additional arguments passed to underlying methods (e.g.
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
  or [`anova()`](https://rdrr.io/r/stats/anova.html)).

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) return `x`
  invisibly.

- [`summary()`](https://rdrr.io/r/base/summary.html) returns an
  [MS_Model_Summary](https://msperlin.github.io/markovswitch/reference/MS_Model_Summary.md)
  object (whose [`print()`](https://rdrr.io/r/base/print.html) displays
  the full parameter inference table).

- [`dim()`](https://rdrr.io/r/base/dim.html) returns a named numeric
  vector `c(nr, nParameter, k)`.

- [`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
  vector (or structured list if `as_list = TRUE`).

- [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns a named
  variance-covariance matrix (or `NULL` if unavailable).

- [`confint()`](https://rdrr.io/r/stats/confint.html) returns a numeric
  matrix with lower and upper confidence limits.

- [`sigma()`](https://rdrr.io/r/stats/sigma.html) returns a named
  numeric vector of regime scale parameters.

- [`formula()`](https://rdrr.io/r/stats/formula.html) and
  [`terms()`](https://rdrr.io/r/stats/terms.html) return the model
  formula / `terms` object (or `NULL`).

- [`update()`](https://rdrr.io/r/stats/update.html) re-fits the model
  with modified arguments (or returns the call).

- [`anova()`](https://rdrr.io/r/stats/anova.html) returns an `"anova"`
  data frame comparing nested models.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) returns a data
  frame of `nsim` simulated response series.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html) returns an object of
  class `"logLik"`.

- [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) return numeric/integer
  scalars.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) return numeric
  vectors.

- [`predict()`](https://rdrr.io/r/stats/predict.html) returns an
  `"ms_forecast"` object from
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md).

- `autoplot()` returns a `ggplot2` object.

- `tidy()`, `glance()`, and `augment()` return data frames.

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)

## Examples

``` r
data(sp500_monthly)
fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2, sort_regimes = "sigma")
print(fit)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> Call: `ms_fit(formula = ret ~ 1, data = sp500_monthly[1:120, ], k = 2,
#> sort_regimes = "sigma")`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 120 | Regimes: 2 | Distribution: "Normal" | Parameters: 6
#> • Log-Likelihood: -318.1668 | AIC: 648.3336 | BIC: 665.0585 | RCM: 25.39
#> • Expected regime durations: R1 = 6.50, R2 = 41.68 periods
#> Use `summary()` for parameter estimates, standard errors, and transition
#> matrix.
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = ret ~ 1, data = sp500_monthly[1:120, ], k = 2,
#> sort_regimes = "sigma")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 120 | Regimes: 2 | Distribution: "Normal" | Parameters: 6
#> • Log-Likelihood: -318.1668 | AIC: 648.3336 | BIC: 665.0585 | RCM: 25.39
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 1.7765 (SE = 0.4588)
#> Regime 2
#> • Sigma: 3.6154 (SE = 0.2711)
#> (Intercept) (col 1)
#> • Regime 1: 2.4442 (SE = 0.5708, p = 0.000)
#> • Regime 2: 0.7508 (SE = 0.3983, p = 0.062)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8461   0.024
#> To R2  0.1539   0.976
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1501  0.0355
#> To R2  0.1501  0.0355
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 6.50 periods
#> • Regime 2: 41.68 periods
coef(fit)
#> (Intercept) [R1] (Intercept) [R2]       sigma [R1]       sigma [R2] 
#>       2.44419208       0.75081424       1.77652523       3.61540676 
#>           P[1|1]           P[2|1]           P[1|2]           P[2|2] 
#>       0.84612996       0.15387004       0.02399374       0.97600626 
confint(fit)
#>                        2.5 %     97.5 %
#> (Intercept) [R1]  1.32547712 3.56290703
#> (Intercept) [R2] -0.02987555 1.53150403
#> sigma [R1]        0.87737934 2.67567113
#> sigma [R2]        3.08404249 4.14677103
#> P[1|1]            0.55202970 1.14023023
#> P[2|1]           -0.14023023 0.44797030
#> P[1|2]           -0.04550050 0.09348797
#> P[2|2]            0.90651203 1.04550050
```
