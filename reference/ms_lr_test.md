# Parametric Bootstrap Likelihood Ratio Test for Regime Switching

Tests the null hypothesis of a single-regime linear regression (`k = 1`)
against a fitted `k`-regime
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).
Because transition probabilities are unidentified under the null (the
Davies 1987 nuisance-parameter problem), the standard chi-squared
asymptotic distribution is invalid; this function computes an empirical
p-value via parametric bootstrap.

## Usage

``` r
ms_lr_test(
  object,
  n_boot = 99L,
  seed = NULL,
  optimizer = "EM-BFGS",
  progress = FALSE
)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  object (currently requires `dist = "Normal"` and stored `dep` /
  `indep`).

- n_boot:

  Integer number of bootstrap replications (default `99L`).

- seed:

  Optional integer random seed for reproducibility.

- optimizer:

  Optimizer used for bootstrap refits (default `"EM-BFGS"`).

- progress:

  Logical; show a `cli` progress bar? Default `FALSE`.

## Value

An S3 list of class `"ms_lr_test"` containing `statistic`, `ll_null`,
`ll_alt`, `p_value` (bootstrap), `boot_stats`, `n_boot`, and `k`.

## Examples

``` r
data(dep)
data(indep)
fit <- ms_fit_matrix(dep[1:100], indep[1:100, ], S = c(1, 0, 0), k = 2)
lr <- ms_lr_test(fit, n_boot = 9L, seed = 42)
print(lr)
#> $statistic
#> [1] 5.395188
#> 
#> $ll_null
#> [1] 203.0285
#> 
#> $ll_alt
#> [1] 205.726
#> 
#> $p_value
#> [1] 0.2
#> 
#> $boot_stats
#> [1] 8.2100730 0.0000000 0.0000000 2.8903028 1.0300638 0.1227994 3.4047269
#> [8] 2.7895226 2.5997460
#> 
#> $n_boot
#> [1] 9
#> 
#> $k
#> [1] 2
#> 
#> attr(,"class")
#> [1] "ms_lr_test"
```
