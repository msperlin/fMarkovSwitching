# Filter New Observations Using a Frozen Markov Switching Model

Runs the Hamilton filter, backward Kim smoother, and Viterbi decoder on
new data while holding all estimated parameters of `object` fixed.
Useful for real-time regime tracking, out-of-sample regime
classification, and rolling evaluation without re-estimating the model.

## Usage

``` r
ms_filter(
  object,
  newdata,
  dep = NULL,
  tvtp_newdata = NULL,
  init_prob = "last",
  time_index = NULL
)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  object.

- newdata:

  For formula-fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  objects, a `data.frame` containing both the response and predictor
  columns (and TVTP covariates if applicable). Otherwise, a numeric
  matrix (or list of matrices for
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md))
  of explanatory variables.

- dep:

  Optional numeric vector/matrix of new dependent observations (may
  contain `NA` for univariate
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)).
  Ignored when `newdata` is a `data.frame` with a response column for a
  formula-fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).

- tvtp_newdata:

  Optional matrix or data frame of TVTP covariates for TVTP models when
  not already included in `newdata`.

- init_prob:

  Initial state probability specification for the new sample:

  - `"last"` (default): continue the Markov chain from the last
    in-sample filtered probability `object@filtProb[nr, ]` propagated
    one step through `P`

  - `"ergodic"`, `"uniform"`, `"first"`, or a numeric probability vector
    of length `k`.

- time_index:

  Optional vector of observation timestamps for the new data.

## Value

An S3 object of class `"ms_filter"` containing `LL`, `log_ft`,
`filtProb`, `predProb`, `smoothProb`, `viterbi`, `condMean`, `condStd`,
`predMean`, `predStd`, `stateMean`, `dep`, `k`, `distrib`, and
`time_index`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
oos <- ms_filter(fit, newdata = df[201:250, ])
print(oos)
#> 
#> ── Out-of-Sample Markov Switching Filter (<ms_filter>) ─────────────────────────
#> • Observations: 50 | Regimes: 2 | Distribution: "Normal"
#> • Out-of-Sample Log-Likelihood: 110.2924 (Mean Log Score: 2.2058)
```
