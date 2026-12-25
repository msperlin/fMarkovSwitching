# Stability and Mean-Square Stationarity Diagnostics for MS-AR / MS-VAR Models

Evaluates both within-regime stationarity (companion-matrix eigenvalue
moduli \\\max \|\lambda(\mathbf{F}\_j)\| \< 1\\ for each regime \\j = 1,
\dots, k\\) and global Mean-Square Stability (MSS) of a Markov-switching
autoregressive system (Francq & Zakoian, 2001; Costa, Fragoso & Marques,
2005). A switching process is mean-square stationary if and only if the
spectral radius of the coupled second-moment operator \\\mathbf{\Psi} =
\operatorname{diag}(\mathbf{F}\_1 \otimes \mathbf{F}\_1, \dots,
\mathbf{F}\_k \otimes \mathbf{F}\_k)(\mathbf{P} \otimes
\mathbf{I}\_{d^2})\\ is strictly less than 1. Notably, a system can be
globally mean-square stable even when an individual regime is
transiently explosive.

## Usage

``` r
ms_stability(object, tol = 1e-10)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  produced by
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md).

- tol:

  Numerical tolerance for strict unit-circle comparison (default
  `1e-10`).

## Value

An S3 list of class `"ms_stability"` containing:

- `regime_spectral_radius`: numeric vector of length `k` giving \\\max
  \|\lambda(\mathbf{F}\_j)\|\\ in each regime

- `regime_moduli`: list of length `k` of sorted eigenvalue moduli per
  regime

- `regime_stable`: logical vector indicating within-regime stability

- `all_regimes_stable`: logical scalar (`all(regime_stable)`)

- `mss_spectral_radius`: global mean-square stability spectral radius
  \\\rho(\mathbf{\Psi})\\

- `is_mss`: logical scalar (`mss_spectral_radius < 1 - tol`)

- `k`, `nEq`, `n_lag`, `tol`

## Examples

``` r
data(gnp_hamilton)
gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
fit <- ms_var_fit(gnp_growth, n_lag = 1, k = 2)
stab <- ms_stability(fit)
print(stab)
#> 
#> ── Markov Switching Stability & Mean-Square Stationarity (<ms_stability>) ──────
#> • System: nEq = 1, lags = 1, regimes = 2
#> • Global Mean-Square Stability (MSS): rho(Psi) = 0.0544 -> STABLE (< 1)
#> 
#> ── Within-Regime Companion Spectral Radii ──
#> 
#> • Regime 1: max|lambda(F_1)| = 0.2622 (stable)
#> • Regime 2: max|lambda(F_2)| = 0.1642 (stable)
```
