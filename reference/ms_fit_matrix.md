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
  start = NULL,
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

  Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`, `"st"`,
  or `"sGED"`.

- switching_sigma:

  Logical; should the error standard deviation `sigma` switch across
  regimes? Default `TRUE`. Set to `FALSE` for homoskedastic regimes
  (e.g., Hamilton 1989).

- switching_dist:

  Logical; for `"t"`, `"GED"`, `"sNormal"`, `"st"`, and `"sGED"`, should
  the tail/shape and skewness parameters (`v`, `K`, `skew`) switch
  across regimes? Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) where `NA` entries are
  estimated and numeric entries are held fixed.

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

- start:

  Optional warm-start specification: either a previously fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object or an unconstrained numeric parameter vector of length
  `n_free`.

- sort_regimes:

  Optional regime ordering after estimation: `FALSE` (default, keep
  optimizer order), or one of `"sigma"`, `"indep_S"`, `"duration"` (see
  [`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md)).

- time_index:

  Optional vector of length `nrow(dep)` giving observation timestamps
  (`Date`, `POSIXt`, or numeric). Automatically extracted when `dep` is
  a `ts`, `zoo`, or `xts` object.

- parallel:

  Logical; run multi-start optimization in parallel on Unix systems when
  `n_starts > 1` (capped at 2 cores per CRAN policy)? Default `FALSE`.

- progress:

  Logical; display a `cli` progress bar during multi-start optimization?
  Default `FALSE`.

- control:

  Optional list of control parameters passed to the optimizer.

## Value

An S7 object of class
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).
