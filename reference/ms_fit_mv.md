# Fit a Multivariate Markov Switching Regression Model

Estimates a multivariate Markov switching regression system with
Multivariate Normal innovations and either diagonal or full
regime-dependent covariance matrices.

## Usage

``` r
ms_fit_mv(
  dep,
  indep,
  S,
  k = 2L,
  diag_cov = TRUE,
  dist = c("Normal", "t"),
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

  Numeric matrix (`nr x nEq`, `nEq >= 2`) of dependent series.

- indep:

  A list of `nEq` numeric matrices (one per equation), or a single
  numeric matrix shared across all equations.

- S:

  A list of `nEq` switching indicator vectors (`0`/`1`), or a single
  vector shared across all equations.

- k:

  Integer number of regimes (`>= 2`).

- diag_cov:

  Logical; if `TRUE` (default), estimate diagonal regime covariance
  matrices; if `FALSE`, estimate full symmetric positive-definite
  covariance matrices via unconstrained Cholesky factors.

- dist:

  Error distribution: `"Normal"` (default) or `"t"` (Multivariate
  Student-t with regime-specific degrees of freedom `v > 2`).

- tvtp_indep:

  Optional numeric matrix (`nr x n_z`) of covariates driving
  Time-Varying Transition Probabilities (TVTP).

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector of length `k`).

- std_method:

  Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.

- optimizer:

  Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`,
  or `"EM-BFGS"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- sort_regimes:

  Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`, `"indep_S"`, or
  `"duration"`).

- time_index:

  Optional vector of observation timestamps (length `nrow(dep)`).
  Automatically extracted for `ts`, `zoo`, or `xts` inputs.

- parallel:

  Logical; run multi-start optimization in parallel on Unix (capped at 2
  cores per CRAN policy)? Default `FALSE`.

- progress:

  Logical; show `cli` progress bar during multi-start?

- control:

  Optional list of optimizer control parameters.

## Value

An S7 object of class
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md).

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md),
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md),
[`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md),
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)

## Examples

``` r
set.seed(42)
P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)
coeff <- list(
  P = P,
  S = list(c(1), c(1)),
  nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
  S_param = list(matrix(c(0.5, -0.5), 1, 2), matrix(c(-0.3, 0.4), 1, 2)),
  covMat = list(diag(c(0.04, 0.04)), diag(c(0.25, 0.25)))
)
sim <- ms_simulate(nr = 150, coeff = coeff, k = 2)
fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
print(fit)
#> 
#> ── Multivariate Markov Switching Regression Model (<MS_MV_Model>) ──────────────
#> Call: `ms_fit_mv(dep = sim@dep, indep = sim@indep, S = coeff$S, k = 2, diag_cov
#> = TRUE)`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 150 | Equations: 2 | Regimes: 2 | Distribution: "Normal" |
#>   Covariance: "Diagonal"
#> • Parameters: 10 | Log-Likelihood: -119.5809 | AIC: 259.1619 | BIC: 289.2682 |
#>   RCM: 6.24
#> • Expected regime durations: R1 = 14.72, R2 = 9.19 periods
#> Use `summary()` for full regression coefficients, covariance matrices, and
#> transition matrix.
```
