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
  optimizer = "BFGS"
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

  Numeric matrix (`nr x nEq`) of fitted conditional standard deviations.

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

  Optional variance-covariance matrix of free parameters.

- convergence:

  Integer optimizer convergence code.

- diag_cov:

  Logical indicating diagonal (`TRUE`) or full (`FALSE`) regime
  covariances.

- std_method:

  Character SE method (`"hessian"` or `"opg"`).

- optimizer:

  Character optimizer name.

## Value

An S7 object of class `MS_MV_Model`.
