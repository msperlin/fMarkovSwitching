# Specification Tests for Markov Switching Models

Runs residual and score-based misspecification diagnostics for a fitted
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md):
Ljung-Box tests on standardized 1-step-ahead prediction residuals and
their squares, plus Hamilton (1996) LM score tests for residual
autocorrelation, omitted ARCH effects, and Markov transition
misspecification.

## Usage

``` r
ms_spec_tests(object, lags = 4L)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object.

- lags:

  Integer number of lags for serial correlation and ARCH tests (default
  `4L`).

## Value

An S3 list of class `"ms_spec_tests"` containing `table` (a data frame
of test names, statistics, df, and p-values), `lags`, and `n_obs`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
spec <- ms_spec_tests(fit, lags = 4)
print(spec)
#> 
#> ── Markov Switching Specification Tests ────────────────────────────────────────
#> • Observations: 200 | Lags: 4
#>                                           test statistic df p_value
#>                   Ljung-Box (Residuals, lag 4)   10.0024  4  0.0404
#>           Ljung-Box (Squared Residuals, lag 4)    2.6018  4  0.6265
#>           Hamilton LM (Autocorrelation, lag 4)    9.9659  4  0.0410
#>                      Hamilton LM (ARCH, lag 4)    7.9899  4  0.0920
#>  Markov Property LM (Regime Innovation, lag 4)    5.7507  4  0.2186
```
