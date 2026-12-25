# Extract Expected Regime Durations

Returns the named numeric vector of expected regime durations \\E\[D_i\]
= 1 / (1 - p\_{ii})\\ for a fitted Markov switching model.

## Usage

``` r
ms_durations(object)
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  object.

## Value

A named numeric vector of length `k`.

## See also

[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)

## Examples

``` r
data(sp500_monthly)
fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
ms_durations(fit)
#>  Regime 1  Regime 2 
#>  6.498991 41.677543 
```
