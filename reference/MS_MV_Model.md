# S7 Class for Multivariate Markov Switching Regression & MS-VAR Models

Represents the output of
[`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md)
or
[`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
(when `ncol(dep) > 1`).

## Usage

``` r
MS_MV_Model(
  filtProb = integer(0),
  smoothProb = integer(0),
  Coeff = list(),
  condMean = integer(0),
  condStd = integer(0),
  LL = integer(0),
  k = integer(0),
  nEq = integer(0),
  paramVec = integer(0),
  stateDur = integer(0),
  nParameter = integer(0),
  sizeModel = list(),
  dep = integer(0),
  indep = list(),
  vcov = NULL,
  convergence = 0,
  diag_cov = TRUE,
  std_method = "hessian",
  optimizer = "BFGS",
  predProb = NULL,
  Coeff_Std = list(),
  init_prob = "ergodic",
  time_index = NULL,
  distrib = "Normal",
  tvtp_indep = NULL,
  call = NULL
)
```

## Arguments

- filtProb:

  Numeric matrix (`nr x k`) of filtered state probabilities.

- smoothProb:

  Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.

- Coeff:

  List of estimated parameters (`indep_nS` list, `indep_S` list,
  `covMat` list of `k` covariance matrices, and `P`).

- condMean:

  Numeric matrix (`nr x nEq`) of fitted conditional means.

- condStd:

  Numeric matrix (`nr x nEq`) of fitted conditional standard deviations
  (including between-regime variance).

- LL:

  Numeric scalar maximized log-likelihood.

- k:

  Integer number of regimes (`>= 2`).

- nEq:

  Integer number of dependent equations (`>= 2`).

- paramVec:

  Numeric vector of estimated unconstrained parameters.

- stateDur:

  Numeric vector of expected regime durations.

- nParameter:

  Integer total number of estimated parameters.

- sizeModel:

  List of model dimensions and metadata.

- dep:

  Numeric matrix (`nr x nEq`) of dependent observations.

- indep:

  List of `nEq` regressor matrices.

- vcov:

  Optional variance-covariance matrix of free unconstrained parameters.

- convergence:

  Integer optimizer convergence code.

- diag_cov:

  Logical indicating diagonal (`TRUE`) or full (`FALSE`) regime
  covariances.

- std_method:

  Character SE method (`"hessian"`, `"opg"`, or `"sandwich"`).

- optimizer:

  Character optimizer name.

- predProb:

  Optional numeric matrix (`nr x k`) of 1-step-ahead predicted state
  probabilities.

- Coeff_Std:

  List of Delta-method parameter standard errors matching `Coeff`.

- init_prob:

  Initial state probability specification.

- time_index:

  Optional vector of observation timestamps (`Date`, `POSIXt`, or
  numeric time index).

- distrib:

  Character scalar error distribution (`"Normal"` or `"t"`).

- tvtp_indep:

  Optional numeric matrix of TVTP covariates.

- call:

  Optional matched function call preserved for
  [`update()`](https://rdrr.io/r/stats/update.html).

## Value

An S7 object of class `MS_MV_Model`.
