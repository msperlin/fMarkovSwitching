# Extract the Transition Probability Matrix

Returns the `k x k` column-stochastic transition probability matrix `P`
(where entry `(i, j)` is \\\Pr(S_t = i \mid S\_{t-1} = j)\\), or the
time-specific transition matrix `P_t[, , time]` for TVTP models.

## Usage

``` r
ms_transition(object, time = NULL)
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md),
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md),
  [MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md),
  or
  [MS_MV_Simul](https://msperlin.github.io/markovswitch/reference/MS_MV_Simul.md)
  object.

- time:

  Optional integer time index `t` for TVTP models; when `NULL`
  (default), returns the constant (or sample-average) transition matrix
  `P`.

## Value

A `k x k` numeric matrix with row/column names `To R1..Rk` and
`From R1..Rk`.

## See also

[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
[`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)

## Examples

``` r
data(sp500_monthly)
fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
ms_transition(fit)
#>       From R1    From R2
#> To R1 0.84613 0.02399374
#> To R2 0.15387 0.97600626
```
