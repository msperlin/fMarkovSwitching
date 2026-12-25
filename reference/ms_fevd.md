# Regime-Dependent Forecast Error Variance Decomposition (MS-VAR / MS-AR)

Computes within-regime Forecast Error Variance Decompositions (FEVDs)
for a fitted MS-VAR
([MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md))
or MS-AR
([MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md))
produced by
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).
Supports both lower-triangular Cholesky orthogonalization
(`identification = "cholesky"`) and order-invariant Pesaran & Shin
(1998) generalized variance decompositions
(`identification = "generalized"`, normalized so rows sum to 1 across
shocks at each horizon).

## Usage

``` r
ms_fevd(object, n_ahead = 12L, identification = c("cholesky", "generalized"))
```

## Arguments

- object:

  A fitted
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  or
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  produced by
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).

- n_ahead:

  Positive integer maximum forecast horizon (default `12L`).

- identification:

  Character: `"cholesky"` (default) or `"generalized"` (Pesaran & Shin
  1998 order-invariant generalized FEVD).

## Value

An S3 list of class `"ms_fevd"` containing:

- `fevd`: 4D numeric array `n_ahead x nEq x nEq x k` indexed by
  `[horizon, response, shock, regime]`, where entries sum to 1 across
  `shock` for every `(horizon, response, regime)`.

- `horizons`: integer vector `1:n_ahead`.

- `identification`, `eq_names`, `k`.

## Examples

``` r
data(us_macro)
Y <- cbind(
  gdp_growth = diff(log(us_macro$gdp)) * 100,
  du = diff(us_macro$unrate)
)
fit <- ms_var_fit(Y[1:120, ], n_lag = 1, k = 2, diag_cov = FALSE)
fv <- ms_fevd(fit, n_ahead = 8, identification = "generalized")
print(fv)
#> 
#> ── Regime-Dependent Forecast Error Variance Decomposition (<ms_fevd>) ──────────
#> • Identification: "generalized" | Max Horizon: 8
#> • Regimes: 2 | Equations: "gdp_growth, du"
#> 
#> ── Variance Shares at Horizon h = 8 (Rows = Response, Cols = Shock) ──
#> 
#> Regime 1:
#>             shock
#> response     gdp_growth     du
#>   gdp_growth     0.7503 0.2497
#>   du             0.3746 0.6254
#> Regime 2:
#>             shock
#> response     gdp_growth     du
#>   gdp_growth     0.5024 0.4976
#>   du             0.5003 0.4997
```
