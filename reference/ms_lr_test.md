# Parametric Bootstrap Likelihood Ratio Test for Regime Switching

Tests the null hypothesis of `k0` regimes (default `k0 = 1`,
single-regime regression) against a fitted `k`-regime
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
(`k0 < k`). Because transition probabilities are unidentified under the
null (the Davies 1987 nuisance-parameter problem), the standard
chi-squared asymptotic distribution is invalid; this function computes
an empirical p-value via parametric bootstrap. Supports `NA` values in
`dep`, recursive AR simulation for MS-AR models, non-Gaussian
distributions (`"t"`, `"GED"`, `"sNormal"`, `"st"`, `"sGED"`),
multi-start refits, and parallel execution on Unix.

## Usage

``` r
ms_lr_test(
  object,
  n_boot = 99L,
  k0 = 1L,
  seed = NULL,
  optimizer = "EM-BFGS",
  n_starts = 1L,
  parallel = FALSE,
  progress = FALSE
)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object with stored `dep` and `indep`.

- n_boot:

  Integer number of bootstrap replications (default `99L`).

- k0:

  Integer number of regimes under the null hypothesis (`1 <= k0 < k`,
  default `1L`).

- seed:

  Optional integer random seed for reproducibility.

- optimizer:

  Optimizer used for bootstrap refits (default `"EM-BFGS"`).

- n_starts:

  Integer number of optimization starting points per bootstrap refit
  (default `1L`).

- parallel:

  Logical; run bootstrap replications in parallel on Unix? Default
  `FALSE`.

- progress:

  Logical; show a `cli` progress bar? Default `FALSE`.

## Value

An S3 list of class `"ms_lr_test"` containing `statistic`, `ll_null`,
`ll_alt`, `p_value` (bootstrap), `boot_stats`, `n_boot`, `k0`, and `k`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:100, ], switching = ~ 1, k = 2)
lr <- ms_lr_test(fit, n_boot = 9L, seed = 42)
print(lr)
#> 
#> ── Parametric Bootstrap LR Test for Regime Switching ───────────────────────────
#> • Null: Linear (k = 1) vs. Alternative: Markov Switching (k = 2)
#> • Log-Likelihood: Null = 203.0285 | Alt = 205.726
#> • LR Statistic: 5.3952 | Bootstrap p-value: 0.2 (9 replications)
```
