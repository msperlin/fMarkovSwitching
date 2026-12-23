# Viterbi Decoding of the Most Likely Regime Sequence

Computes the globally most likely hidden state sequence
\\\arg\max\_{S\_{1:T}} P(S\_{1:T} \mid Y\_{1:T})\\ using the log-space
Viterbi dynamic programming algorithm implemented in C. Unlike marginal
smoothed probabilities (`smoothProb`), which maximize pointwise
accuracy, Viterbi decoding finds the optimal joint path.

## Usage

``` r
ms_viterbi(object)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md),
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
  or `"ms_filter"` object.

## Value

An integer vector of length `T` with entries in `1:k`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:150, ], switching = ~ 1, k = 2)
states <- ms_viterbi(fit)
table(states)
#> states
#>   1   2 
#>  19 131 
```
