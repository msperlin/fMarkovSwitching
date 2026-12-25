# S7 Class for Fitted Univariate Markov Switching Regression Models

Represents a fitted univariate Markov switching regression or MS-AR
model returned by
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
or
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).
Inherits from `MS_BaseModel`.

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
  dep = NULL,
  indep = NULL,
  formula = NULL,
  switching_formula = NULL,
  tvtp_formula = NULL
)
```

## Arguments

- filtProb:

  Numeric matrix (`nr x k`) of filtered state probabilities.

- smoothProb:

  Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.

- Coeff:

  List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
  `P`, optionally `v` for Student-t, `K` for GED, `skew` for skewed
  distributions, and `tvtp` / `P_t` for TVTP).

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

  Character scalar error distribution (`"Normal"`, `"t"`, `"GED"`,
  `"sNormal"`, `"st"`, or `"sGED"`).

- vcov:

  Optional numeric variance-covariance matrix of free unconstrained
  parameters.

- convergence:

  Integer optimizer convergence code (`0L` indicates convergence).

- std_method:

  Character standard error estimator (`"hessian"`, `"opg"`, or
  `"sandwich"`).

- optimizer:

  Character optimization algorithm used (`"BFGS"`, `"Nelder-Mead"`,
  `"nlminb"`, `"EM"`, or `"EM-BFGS"`).

- predProb:

  Optional numeric matrix (`nr x k`) of 1-step-ahead predicted state
  probabilities.

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector).

- tvtp_indep:

  Optional numeric matrix of TVTP covariates.

- time_index:

  Optional vector of observation timestamps (`Date`, `POSIXt`, or
  numeric time index) preserved for plotting and `augment()`.

- call:

  Optional matched function call preserved for
  [`update()`](https://rdrr.io/r/stats/update.html).

- dep:

  Optional numeric matrix (`nr x 1`) of dependent observations.

- indep:

  Optional numeric matrix (`nr x nIndep`) of independent variables.

- formula:

  Optional model formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)).

- switching_formula:

  Optional switching formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)).

- tvtp_formula:

  Optional TVTP formula (when fitted via
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)).

## Value

An S7 object of class `MS_Model`.

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
[MS_Model-methods](https://msperlin.github.io/markovswitch/reference/MS_Model-methods.md),
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)
