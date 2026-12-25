# Extract Regime Probabilities from a Fitted or Filtered Model

Convenience accessor returning the `T x k` matrix of smoothed, filtered,
or 1-step-ahead predicted state probabilities without accessing S7 `@`
slots directly.

## Usage

``` r
ms_probs(object, type = c("smooth", "filtered", "predicted"))
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md),
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
  or `"ms_filter"` object.

- type:

  Character specifying which probabilities to extract: `"smooth"`
  (default, full-sample Kim-smoothed probabilities), `"filtered"`
  (real-time), or `"predicted"` (1-step-ahead ex-ante).

## Value

A numeric matrix (`nr x k`) of regime probabilities with column names
`Regime 1`, ..., `Regime k`.

## See also

[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
[`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md),
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)

## Examples

``` r
data(sp500_monthly)
fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
head(ms_probs(fit, type = "smooth"))
#>          Regime 1  Regime 2
#> [1,] 0.1788785557 0.8211214
#> [2,] 0.1687554097 0.8312446
#> [3,] 0.1571121971 0.8428878
#> [4,] 0.1018287225 0.8981713
#> [5,] 0.0001960937 0.9998039
#> [6,] 0.0593344688 0.9406655
```
