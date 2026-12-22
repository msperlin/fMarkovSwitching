# Specification Tests for Markov Switching Models

Runs residual and score-based misspecification diagnostics for a fitted
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md):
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
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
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
fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
spec <- ms_spec_tests(fit, lags = 4)
print(spec)
#> $table
#>                                            test statistic df    p_value
#> 1                  Ljung-Box (Residuals, lag 4) 10.002190  4 0.04039081
#> 2          Ljung-Box (Squared Residuals, lag 4)  2.601269  4 0.62659835
#> 3          Hamilton LM (Autocorrelation, lag 4)  9.965636  4 0.04101054
#> 4                     Hamilton LM (ARCH, lag 4)  7.989369  4 0.09196839
#> 5 Markov Property LM (Regime Innovation, lag 4)  5.750066  4 0.21860718
#> 
#> $lags
#> [1] 4
#> 
#> $n_obs
#> [1] 200
#> 
#> attr(,"class")
#> [1] "ms_spec_tests"
```
