# Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)

Convenience wrapper that constructs lagged design matrices for a
univariate Markov switching autoregressive model (MS-AR, when `dep` has
1 column) or a multivariate Markov switching vector autoregression
(MS-VAR, when `dep` has 2 or more columns). Supports Krolzig-style
switching specifications (intercept-only MSI, autoregressive-only MSA,
or all coefficients switching), homoskedastic or heteroskedastic
regimes, and dynamic multi-step forecasting via
[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
/ [`predict()`](https://rdrr.io/r/stats/predict.html).

## Usage

``` r
ms_var_fit(
  dep,
  n_lag = 1L,
  k = 2L,
  intercept = TRUE,
  type = c("MSI", "MSM"),
  switching = "all",
  switching_sigma = TRUE,
  switching_dist = TRUE,
  const_coeff = NULL,
  diag_cov = FALSE,
  dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
  tvtp_indep = NULL,
  init_prob = "ergodic",
  std_method = c("hessian", "opg", "sandwich"),
  optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
  n_starts = 1L,
  sort_regimes = FALSE,
  time_index = NULL,
  parallel = FALSE,
  progress = FALSE,
  control = list()
)
```

## Arguments

- dep:

  Numeric vector or matrix (`nr x nEq`) of endogenous time series.

- n_lag:

  Positive integer number of autoregressive lags (`>= 1`).

- k:

  Integer number of regimes (`>= 2`).

- intercept:

  Logical; include an intercept in each equation? Default `TRUE`.

- type:

  Character specifying the autoregressive regime-switching form for
  univariate MS-AR models: `"MSI"` (default, Markov-Switching Intercept
  / Krolzig specification) or `"MSM"` (Hamilton 1989 exact
  Markov-Switching Mean specification \\y_t - \mu\_{S_t} = \sum\_{l=1}^p
  \phi_l (y\_{t-l} - \mu\_{S\_{t-l}}) + \sigma\_{S_t}\varepsilon_t\\,
  estimated via exact \\k^{p+1}\\ state-space expansion).

- switching:

  Character specifying which mean coefficients switch across regimes:
  `"all"` (default, intercept and AR lags switch), `"intercept"` (MSI-AR
  / MSI-VAR: only intercept switches), `"ar"` (MSA-AR / MSA-VAR: only AR
  lags switch), or a custom `0`/`1` numeric vector of length
  `intercept + n_lag * ncol(dep)`.

- switching_sigma:

  Logical; for univariate MS-AR, should error variance switch across
  regimes? Default `TRUE`.

- switching_dist:

  Logical; for univariate MS-AR with `"t"`, `"GED"`, `"st"`, or `"sGED"`
  errors, should the tail/shape (and skewness) parameters switch across
  regimes? Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) for univariate MS-AR
  models, where `NA` entries are estimated and numeric entries are held
  fixed.

- diag_cov:

  Logical; for MS-VAR (`nEq >= 2`), estimate diagonal (`TRUE`) or full
  (`FALSE`) regime covariance matrices.

- dist:

  Error distribution for univariate MS-AR (`"Normal"`, `"t"`, `"GED"`,
  `"sNormal"`, `"st"`, `"sGED"`) or multivariate MS-VAR (`"Normal"` or
  `"t"`).

- tvtp_indep:

  Optional numeric matrix (`nrow(dep) x n_z` or
  `(nrow(dep) - n_lag) x n_z`) of covariates driving Time-Varying
  Transition Probabilities (TVTP).

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector of length `k`).

- std_method:

  Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.

- optimizer:

  Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`,
  or `"EM-BFGS"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- sort_regimes:

  Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`, `"indep_S"`, or
  `"duration"`).

- time_index:

  Optional vector of observation timestamps (length `nrow(dep)` or
  `nrow(dep) - n_lag`). Automatically extracted for `ts`/`zoo`/`xts`
  inputs.

- parallel:

  Logical; parallelize multi-start optimization on Unix (capped at 2
  cores per CRAN policy)? Default `FALSE`.

- progress:

  Logical; show `cli` progress bar during multi-start?

- control:

  Optional list of optimizer control parameters.

## Value

An
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
(when `dep` is univariate) or an
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
(when `dep` is multivariate).

## See also

[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md),
[`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md),
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)

## Examples

``` r
data(gnp_hamilton)
gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
fit_ar <- ms_var_fit(gnp_growth, n_lag = 1, k = 2, intercept = TRUE)
summary(fit_ar)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_var_fit(dep = gnp_growth, n_lag = 1, k = 2, intercept = TRUE)`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 134 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 429.719 | AIC: -843.4379 | BIC: -820.2552 | RCM: 60.27
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0106 (SE = 0.0019)
#> Regime 2
#> • Sigma: 0.0076 (SE = 0.0015)
#> (Intercept) (col 1)
#> • Regime 1: -0.0000 (SE = 0.0058, p = 0.994)
#> • Regime 2: 0.0102 (SE = 0.0023, p = 0.000)
#> y1_lag1 (col 2)
#> • Regime 1: 0.2622 (SE = 0.2042, p = 0.202)
#> • Regime 2: 0.1642 (SE = 0.1335, p = 0.221)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.7576  0.1662
#> To R2  0.2424  0.8338
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.2377  0.1448
#> To R2  0.2377  0.1448
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 4.13 periods
#> • Regime 2: 6.02 periods
```
