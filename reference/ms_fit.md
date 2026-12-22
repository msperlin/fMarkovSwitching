# Fit a Markov Switching Regression Model (Formula Interface)

Estimates a univariate Markov switching regression model specified using
a standard R [stats::formula](https://rdrr.io/r/stats/formula.html) and
data frame.

## Usage

``` r
ms_fit(
  formula,
  data,
  switching = NULL,
  k = 2L,
  dist = c("Normal", "t", "GED"),
  switching_sigma = TRUE,
  switching_dist = TRUE,
  const_coeff = NULL,
  std_method = c("hessian", "opg"),
  optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
  n_starts = 1L,
  control = list()
)
```

## Arguments

- formula:

  A two-sided model formula of the form `y ~ x1 + x2`.

- data:

  A data frame containing the variables referenced in `formula`.

- switching:

  Optional specification of which predictors switch across regimes. May
  be `NULL` (all predictors switch), a one-sided formula such as `~ 1`
  or `~ x1`, or a numeric/logical `0`/`1` vector matching
  `ncol(model.matrix(formula))`.

- k:

  Integer number of regimes (`>= 2`).

- dist:

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

- switching_sigma:

  Logical; should `sigma` switch across regimes? Default `TRUE`.

- switching_dist:

  Logical; should `v` / `K` switch across regimes? Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (see
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)).

- std_method:

  Standard error estimator: `"hessian"` or `"opg"`.

- optimizer:

  Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, or `"nlminb"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- control:

  Optional list of control parameters passed to the optimizer.

## Value

An S7 object of class
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = dep[1:200], x1 = indep[1:200, 2], x2 = indep[1:200, 3])
fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 446.6408
#> • AIC: -877.2817 | BIC: -850.8952
#> • Expected regime durations: R1 = 6.89, R2 = 13.48 periods
```
