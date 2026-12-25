# Abstract S7 Base Class for Fitted Markov Switching Models

Shared parent class for
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
and
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
holding properties common to univariate and multivariate Markov
switching models.

## Usage

``` r
MS_BaseModel(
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
  call = NULL
)
```
