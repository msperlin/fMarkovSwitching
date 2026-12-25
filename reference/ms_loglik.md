# Log-Likelihood and Hamilton Filter for Markov Switching Regression

Evaluates the log-likelihood of a univariate Markov switching regression
model using a numerically stable log-space Hamilton filter implemented
in C.

## Usage

``` r
ms_loglik(
  param,
  dep,
  indep_S,
  indep_nS,
  k,
  S,
  dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
  type = c("optim", "filtering", "log_ft"),
  init_prob = "ergodic",
  tvtp_indep = NULL
)
```

## Arguments

- param:

  Numeric vector of raw model parameters: `sigma` (`k`), `indep_nS`
  (`n_nS`), `indep_S` (`n_S * k`), optionally `v` (`k` for Student-t) or
  `K` (`k` for GED), and the `k * (k - 1)` free transition probabilities
  (or `n_z * (k - 1) * k` TVTP logistic parameters when `tvtp_indep` is
  supplied).

- dep:

  Numeric vector or 1-column matrix of dependent observations.

- indep_S:

  Numeric matrix of switching explanatory variables (`nr x n_S`).

- indep_nS:

  Numeric matrix of non-switching explanatory variables (`nr x n_nS`).

- k:

  Integer number of regimes (`>= 2`).

- S:

  Numeric/integer indicator vector (`1` = switching, `0` =
  non-switching).

- dist:

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

- type:

  Return type: `"optim"` returns the scalar log-likelihood;
  `"filtering"` returns a list with `LL`, `log_ft`, `filtProb`,
  `predProb`, `condMean`, `Coeff`, `condStd`, `predMean`, `predStd`, and
  `stateMean`.

- init_prob:

  Initial state probability specification: `"ergodic"` (default,
  stationary distribution of `P`), `"uniform"`, `"first"`, or a numeric
  probability vector of length `k`.

- tvtp_indep:

  Optional numeric matrix (`nr x n_z`) of covariates for Time-Varying
  Transition Probabilities (TVTP).

## Value

A numeric scalar (when `type = "optim"`) or a named list (when
`type = "filtering"`).
