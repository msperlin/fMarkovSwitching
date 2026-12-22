# S7 Class for Fitted Markov Switching Regression Models

Represents the output of
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
or
[`MS_Regress_Fit()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Fit.md).

## Usage

``` r
MS_Model(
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
  distrib = character(0),
  dep = NULL,
  indep = NULL,
  vcov = NULL,
  convergence = 0,
  std_method = "hessian",
  optimizer = "BFGS",
  formula = NULL,
  switching_formula = NULL
)
```

## Arguments

- filtProb:

  Numeric matrix (`nr x k`) of filtered state probabilities.

- smoothProb:

  Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.

- Coeff:

  List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
  `P`, and `v` for Student-t models).

- condMean:

  Numeric matrix (`nr x 1`) of fitted conditional means.

- condStd:

  Numeric matrix (`nr x 1`) of fitted conditional standard deviations.

- Coeff_Std:

  List of parameter standard errors matching `Coeff`.

- LL:

  Numeric scalar with the maximized log-likelihood.

- k:

  Integer number of regimes (`>= 2`).

- paramVec:

  Numeric vector of estimated raw parameters.

- stateDur:

  Numeric vector of length `k` giving expected regime durations.

- nParameter:

  Integer total number of estimated parameters.

- sizeModel:

  List describing model dimensions (`n_nS`, `n_S`, `nr`, `nIndep`,
  `S_S`, `S_nS`, `S`).

- distrib:

  Character scalar error distribution (`"Normal"` or `"t"`).

- dep:

  Optional numeric matrix (`nr x 1`) of dependent observations.

- indep:

  Optional numeric matrix (`nr x nIndep`) of independent variables.

- vcov:

  Optional numeric variance-covariance matrix of raw parameters.

- convergence:

  Integer optimizer convergence code (`0L` indicates convergence).

- std_method:

  Character standard error estimator (`"hessian"` or `"opg"`).

- optimizer:

  Character optimization algorithm used (`"BFGS"`, `"Nelder-Mead"`, or
  `"nlminb"`).

- formula:

  Optional model formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)).

- switching_formula:

  Optional switching formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)).

## Value

An S7 object of class `MS_Model`.
