# S7 Class for `MS_Model` Summaries

Returned by [`summary()`](https://rdrr.io/r/base/summary.html) on an
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
or
[MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
object.

## Usage

``` r
MS_Model_Summary(
  logLik = integer(0),
  AIC = integer(0),
  BIC = integer(0),
  k = integer(0),
  nobs = integer(0),
  nParameter = integer(0),
  distrib = character(0),
  convergence = integer(0),
  Coeff = list(),
  Coeff_Std = list(),
  stateDur = integer(0)
)
```

## Arguments

- logLik:

  Numeric scalar log-likelihood.

- AIC:

  Numeric scalar Akaike Information Criterion.

- BIC:

  Numeric scalar Bayesian Information Criterion.

- k:

  Integer number of regimes.

- nobs:

  Integer number of observations.

- nParameter:

  Integer number of estimated parameters.

- distrib:

  Character scalar error distribution.

- convergence:

  Integer optimizer convergence code.

- Coeff:

  List of estimated coefficients.

- Coeff_Std:

  List of coefficient standard errors.

- stateDur:

  Numeric vector of expected regime durations.

## Value

An S7 object of class `MS_Model_Summary`.
