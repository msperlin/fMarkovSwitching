# Fit a Markov Switching Regression Model (Matrix Interface)

Estimates a univariate Markov switching regression model by maximum
likelihood using unconstrained reparameterization, C-accelerated
Hamilton filtering, and backward Kim smoothing. Supports constant or
Time-Varying Transition Probabilities (TVTP), EM warm-starts,
multi-start optimization, and Delta-method standard errors.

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
  tvtp_indep = NULL,
  init_prob = "ergodic",
  std_method = c("hessian", "opg", "sandwich"),
  optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
  n_starts = 1L,
  sort_regimes = FALSE,
  time_index = NULL,
  parallel = FALSE,
  progress = FALSE,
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

- tvtp_indep:

  Optional numeric matrix (`nr x n_z`) of covariates driving
  Time-Varying Transition Probabilities (TVTP) via a multinomial logit
  link.

- init_prob:

  Initial state probability specification: `"ergodic"` (default,
  stationary distribution of `P`), `"uniform"`, `"first"`, or a numeric
  probability vector of length `k`.

- std_method:

  Standard error estimator: `"hessian"` (second partial derivatives,
  default), `"opg"` (Outer Product of Gradients / BHHH), or `"sandwich"`
  (Huber-White QML sandwich estimator \\H^{-1} J H^{-1}\\).

- optimizer:

  Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`,
  `"nlminb"`, `"EM"` (closed-form Baum-Welch for unconstrained Normal
  models), or `"EM-BFGS"` (EM warm-start followed by BFGS polish).

- n_starts:

  Integer number of optimization starting points (default `1L`).

- sort_regimes:

  Optional regime ordering after estimation: `FALSE` (default, keep
  optimizer order), or one of `"sigma"`, `"indep_S"`, `"duration"` (see
  [`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md)).

- time_index:

  Optional vector of length `nrow(dep)` giving observation timestamps
  (`Date`, `POSIXt`, or numeric). Automatically extracted when `dep` is
  a `ts`, `zoo`, or `xts` object.

- parallel:

  Logical; run multi-start optimization in parallel on Unix systems when
  `n_starts > 1`? Default `FALSE`.

- progress:

  Logical; display a `cli` progress bar during multi-start optimization?
  Default `FALSE`.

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
#> • Parameters: 8 | Log-Likelihood: 448.2331
#> • AIC: -880.4662 | BIC: -854.0797
#> • Expected regime durations: R1 = 7.79, R2 = 12.87 periods
```
