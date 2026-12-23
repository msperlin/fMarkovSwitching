# Regime-Dependent Impulse Response Functions (MS-VAR / MS-AR)

Computes regime-dependent impulse response functions for a fitted MS-VAR
([MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md))
or MS-AR
([MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md))
estimated via
[`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).
Supports both within-regime IRFs conditional on remaining in regime
\\j\\ (Ehrmann, Ellison & Valla, 2003) and state-switching Generalized
IRFs (GIRFs) where future regimes evolve according to the Markov
transition matrix `P`.

## Usage

``` r
ms_irf(
  object,
  n_ahead = 12L,
  ortho = TRUE,
  type = c("regime", "generalized"),
  n_boot = 0L,
  ci = 0.95,
  n_sim = 500L,
  seed = NULL
)
```

## Arguments

- object:

  A fitted
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  or
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  produced by
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).

- n_ahead:

  Non-negative integer forecast horizon (default `12L`).

- ortho:

  Logical; if `TRUE` (default), apply lower-triangular Cholesky
  orthogonalization (1-standard-deviation structural shocks). If
  `FALSE`, compute responses to 1-unit reduced-form shocks.

- type:

  Character: `"regime"` (default, conditional on staying in regime `j`)
  or `"generalized"` (Monte Carlo state-switching GIRF).

- n_boot:

  Non-negative integer number of Krinsky-Robb asymptotic parameter draws
  used to construct confidence bands (default `0L`, no bands).

- ci:

  Numeric confidence level in `(0, 1)` when `n_boot > 0` (default
  `0.95`).

- n_sim:

  Integer number of Monte Carlo state paths when `type = "generalized"`
  (default `500L`).

- seed:

  Optional integer random seed for reproducibility.

## Value

An S3 list of class `"ms_irf"` containing:

- `irf`: 4D numeric array `(n_ahead + 1) x nEq x nEq x k` indexed by
  `[horizon, response, impulse, regime]`.

- `lower`, `upper`: 4D arrays of confidence bounds (or `NULL` if
  `n_boot == 0`).

- `horizons`: integer vector `0:n_ahead`.

- `type`, `ortho`, `ci`, `n_boot`, `eq_names`, `k`.

## Examples

``` r
data(us_macro)
Y <- cbind(
  gdp_growth = diff(log(us_macro$gdp)) * 100,
  du = diff(us_macro$unrate)
)
fit <- ms_var_fit(Y[1:120, ], n_lag = 1, k = 2, diag_cov = FALSE)
irf <- ms_irf(fit, n_ahead = 8, ortho = TRUE)
print(irf)
#> 
#> ── Regime-Dependent Impulse Response Functions (<ms_irf>) ──────────────────────
#> • Type: "regime" | Orthogonalized: TRUE | Horizon: 8
#> • Regimes: 2 | Equations: "gdp_growth, du"
#> 
#> ── Impact Responses (h = 0) ──
#> 
#> Regime 1:
#>             impulse
#> response     gdp_growth     du
#>   gdp_growth     1.0562 0.0000
#>   du            -0.1814 0.2605
#> Regime 2:
#>             impulse
#> response     gdp_growth    du
#>   gdp_growth     0.8331 0.000
#>   du            -0.5064 0.046
```
