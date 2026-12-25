# Reorder Regimes of a Fitted Markov Switching Model

Permutes regime labels consistently across all probabilities,
coefficients, standard errors, parameter vectors, covariance matrices,
TVTP logits, and expected durations to resolve label switching.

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
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  object.

- by:

  Criterion used to order regimes when `order` is `NULL`:

  - `"sigma"` (default): ascending regime standard deviation (or trace
    of regime covariance matrix for
    [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md))

  - `"indep_S"`: ascending first switching regression coefficient

  - `"duration"`: ascending expected regime duration

- decreasing:

  Logical; sort in descending order? Default `FALSE`.

- order:

  Optional explicit integer permutation of `1:k` (overrides `by`).

## Value

A modified
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
or
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
with permuted regime labels.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:150, ], switching = ~ 1, k = 2)
fit_sorted <- ms_order_regimes(fit, by = "sigma")
fit_sorted@Coeff$sigma
#>            [,1]       [,2]
#> [1,] 0.02246259 0.04302318
```
