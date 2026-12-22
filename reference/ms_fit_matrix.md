# Fit a Markov Switching Regression Model (Matrix Interface)

Estimates a univariate Markov switching regression model by maximum
likelihood using unconstrained reparameterization, C-accelerated
Hamilton filtering, and backward Kim smoothing.

## Usage

``` r
ms_fit_matrix(
  dep,
  indep,
  S,
  k = 2L,
  dist = "Normal",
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

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep:

  Numeric matrix of explanatory variables (`nr x nIndep`).

- S:

  Numeric/integer indicator vector of length `ncol(indep)` with `1` for
  switching variables and `0` for non-switching variables.

- k:

  Integer number of regimes (`>= 2`).

- dist:

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

- switching_sigma:

  Logical; should the error standard deviation `sigma` switch across
  regimes? Default `TRUE`. Set to `FALSE` for homoskedastic regimes
  (e.g., Hamilton 1989).

- switching_dist:

  Logical; for `"t"` and `"GED"`, should the tail/shape parameter (`v`
  or `K`) switch across regimes? Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `v`, `K`, `P`) where `NA` entries are estimated
  and numeric entries are held fixed.

- std_method:

  Standard error estimator: `"hessian"` (second partial derivatives,
  default) or `"opg"` (Outer Product of Gradients / BHHH).

- optimizer:

  Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`, or
  `"nlminb"`.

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
fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 446.6408
#> • AIC: -877.2817 | BIC: -850.8952
#> • Expected regime durations: R1 = 6.89, R2 = 13.48 periods
```
