# S7 Class for Multivariate Markov Switching Regression & MS-VAR Models

Represents the output of
[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md)
or
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
(when `ncol(dep) > 1`). Inherits from `MS_BaseModel`.

## Usage

``` r
MS_MV_Model(
  filtProb = integer(0),
  smoothProb = integer(0),
  Coeff = list(),
  condMean = integer(0),
  condStd = integer(0),
  Coeff_Std = list(),
  LL = integer(0),
  k = integer(0),
  paramVec = integer(0),
  stateDur = integer(0),
  nParameter = integer(0),
  sizeModel = list(),
  distrib = "Normal",
  vcov = NULL,
  convergence = 0,
  std_method = "hessian",
  optimizer = "BFGS",
  predProb = NULL,
  init_prob = "ergodic",
  tvtp_indep = NULL,
  time_index = NULL,
  call = NULL,
  nEq = integer(0),
  dep = integer(0),
  indep = list(),
  diag_cov = TRUE
)
```

## Arguments

- filtProb:

  Numeric matrix (`nr x k`) of filtered state probabilities.

- smoothProb:

  Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.

- Coeff:

  List of estimated parameters (`indep_nS` list, `indep_S` list,
  `covMat` list of `k` covariance matrices, optionally `v` for MV
  Student-t, and `P` or `tvtp` / `P_t`).

- condMean:

  Numeric matrix (`nr x nEq`) of fitted conditional means.

- condStd:

  Numeric matrix (`nr x nEq`) of fitted conditional standard deviations
  (including between-regime variance).

- Coeff_Std:

  List of Delta-method parameter standard errors matching `Coeff`.

- LL:

  Numeric scalar maximized log-likelihood.

- k:

  Integer number of regimes (`>= 2`).

- paramVec:

  Numeric vector of estimated unconstrained parameters.

- stateDur:

  Numeric vector of expected regime durations.

- nParameter:

  Integer total number of estimated parameters.

- sizeModel:

  List of model dimensions and metadata.

- distrib:

  Character scalar error distribution (`"Normal"` or `"t"`).

- vcov:

  Optional variance-covariance matrix of free unconstrained parameters.

- convergence:

  Integer optimizer convergence code.

- std_method:

  Character SE method (`"hessian"`, `"opg"`, or `"sandwich"`).

- optimizer:

  Character optimizer name.

- predProb:

  Optional numeric matrix (`nr x k`) of 1-step-ahead predicted state
  probabilities.

- init_prob:

  Initial state probability specification.

- tvtp_indep:

  Optional numeric matrix of TVTP covariates.

- time_index:

  Optional vector of observation timestamps (`Date`, `POSIXt`, or
  numeric time index).

- call:

  Optional matched function call preserved for
  [`update()`](https://rdrr.io/r/stats/update.html).

- nEq:

  Integer number of dependent equations (`>= 2`).

- dep:

  Numeric matrix (`nr x nEq`) of dependent observations.

- indep:

  List of `nEq` regressor matrices.

- diag_cov:

  Logical indicating diagonal (`TRUE`) or full (`FALSE`) regime
  covariances.

## Value

An S7 object of class `MS_MV_Model`.

## See also

[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
[MS_MV-methods](https://msperlin.github.io/markovswitch/reference/MS_MV-methods.md),
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)
