# Reorder Regimes of a Fitted Markov Switching Model

Permutes regime labels consistently across all probabilities,
coefficients, standard errors, and expected durations to resolve label
switching.

## Usage

``` r
ms_order_regimes(
  object,
  by = c("sigma", "indep_S", "duration"),
  decreasing = FALSE,
  order = NULL
)
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  object.

- by:

  Criterion used to order regimes when `order` is `NULL`:

  - `"sigma"` (default): ascending regime standard deviation (or trace
    of regime covariance matrix for
    [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md))

  - `"indep_S"`: ascending first switching regression coefficient

  - `"duration"`: ascending expected regime duration

- decreasing:

  Logical; sort in descending order? Default `FALSE`.

- order:

  Optional explicit integer permutation of `1:k` (overrides `by`).

## Value

A modified
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
or
[MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
with permuted regime labels.

## Examples

``` r
data(dep)
data(indep)
fit <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2)
fit_sorted <- ms_order_regimes(fit, by = "sigma")
fit_sorted@Coeff$sigma
#>            [,1]       [,2]
#> [1,] 0.02246259 0.04302318
```
