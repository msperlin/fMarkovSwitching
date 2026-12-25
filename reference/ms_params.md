# Extract Structured Parameters from a Fitted Markov Switching Model

Returns the structured parameter list (`object@Coeff`) containing regime
coefficients, scale/covariance matrices, distribution parameters, and
transition probabilities. Use
[`stats::coef()`](https://rdrr.io/r/stats/coef.html) for a flat named
numeric vector.

## Usage

``` r
ms_params(object)
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  object.

## Value

A named list of estimated model parameters.

## See also

[MS_Model-methods](https://msperlin.github.io/markovswitch/reference/MS_Model-methods.md),
[`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
[`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
[`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md)

## Examples

``` r
data(sp500_monthly)
fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
ms_params(fit)
#> $sigma
#>          [,1]     [,2]
#> [1,] 1.776525 3.615407
#> 
#> $indep_nS
#>      [,1]
#> 
#> $indep_S
#>          [,1]      [,2]
#> [1,] 2.444192 0.7508142
#> 
#> $P
#>         [,1]       [,2]
#> [1,] 0.84613 0.02399374
#> [2,] 0.15387 0.97600626
#> 
```
