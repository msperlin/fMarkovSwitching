# S7 Class for Fitted Markov Switching Regression Models

Represents the output of
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
or
[`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md).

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
  switching_formula = NULL,
  predProb = NULL,
  init_prob = "ergodic",
  tvtp_formula = NULL,
  tvtp_indep = NULL,
  time_index = NULL,
  call = NULL
)
```

## Arguments

- filtProb:

  Numeric matrix (`nr x k`) of filtered state probabilities.

- smoothProb:

  Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.

- Coeff:

  List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
  `P`, optionally `v` for Student-t, `K` for GED, and `tvtp` / `P_t` for
  TVTP).

- condMean:

  Numeric matrix (`nr x 1`) of fitted conditional means.

- condStd:

  Numeric matrix (`nr x 1`) of fitted conditional standard deviations
  (including between-regime variance via the Law of Total Variance).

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

  Character scalar error distribution (`"Normal"`, `"t"`, or `"GED"`).

- dep:

  Optional numeric matrix (`nr x 1`) of dependent observations.

- indep:

  Optional numeric matrix (`nr x nIndep`) of independent variables.

- vcov:

  Optional numeric variance-covariance matrix of free parameters.

- convergence:

  Integer optimizer convergence code (`0L` indicates convergence).

- std_method:

  Character standard error estimator (`"hessian"`, `"opg"`, or
  `"sandwich"`).

- optimizer:

  Character optimization algorithm used (`"BFGS"`, `"Nelder-Mead"`,
  `"nlminb"`, `"EM"`, or `"EM-BFGS"`).

- formula:

  Optional model formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)).

- switching_formula:

  Optional switching formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)).

- predProb:

  Optional numeric matrix (`nr x k`) of 1-step-ahead predicted state
  probabilities.

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector).

- tvtp_formula:

  Optional TVTP formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)).

- tvtp_indep:

  Optional numeric matrix of TVTP covariates.

- time_index:

  Optional vector of observation timestamps (`Date`, `POSIXt`, or
  numeric time index) preserved for plotting and `augment()`.

- call:

  Optional matched function call preserved for
  [`update()`](https://rdrr.io/r/stats/update.html).

## Value

An S7 object of class `MS_Model`.
