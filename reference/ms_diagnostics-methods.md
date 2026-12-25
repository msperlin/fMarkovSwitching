# Print and Plot Methods for Forecast and Diagnostic Objects

Concise [`print()`](https://rdrr.io/r/base/print.html) and
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods for `"ms_forecast"`, `"ms_pit"`, `"ms_filter"`, and
`"ms_select"` objects.

## Usage

``` r
# S3 method for class 'ms_forecast'
print(x, ...)

# S3 method for class 'ms_forecast'
autoplot(object, type = c("forecast", "probs"), ...)

# S3 method for class 'ms_pit'
autoplot(object, bins = 10L, level = 0.95, ...)

# S3 method for class 'ms_filter'
autoplot(
  object,
  type = c("smooth", "filtered", "regimes"),
  regime = 1L,
  threshold = 0.5,
  ...
)

# S3 method for class 'ms_select'
autoplot(object, criteria = c("AIC", "BIC", "HQIC", "ICL"), ...)
```

## Arguments

- x, object:

  An object of class `"ms_forecast"`, `"ms_pit"`, `"ms_filter"`, or
  `"ms_select"`.

- ...:

  Additional arguments (currently unused).

- type:

  For `autoplot.ms_forecast()`: `"forecast"` (default, mean + predictive
  interval/quantiles/VaR/ES fan chart) or `"probs"` (forecasted regime
  probabilities). For `autoplot.ms_filter()`: `"smooth"` (default),
  `"filtered"`, or `"regimes"`.

- bins:

  Positive integer number of histogram bins for `autoplot.ms_pit()`
  (default `10L`).

- level:

  Confidence level for the uniform reference band in `autoplot.ms_pit()`
  (default `0.95`).

- regime:

  Integer regime index to shade for
  `autoplot.ms_filter(..., type = "regimes")` (default `1L`).

- threshold:

  Probability threshold for regime shading (default `0.5`).

- criteria:

  Character vector of information criteria to plot in
  `autoplot.ms_select()` (subset of `c("AIC", "BIC", "HQIC", "ICL")`).

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly;
`autoplot()` returns a `ggplot2` object.

## See also

[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md),
[`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md),
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md),
[`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md)
