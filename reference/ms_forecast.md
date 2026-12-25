# Forecast Conditional Mean, Volatility, Quantiles & Tail Risk

Computes 1-step or multi-step ahead forecasts of the conditional mean,
conditional standard deviation (and covariance matrices for multivariate
models, including between-regime variance via the Law of Total
Variance), regime probabilities, and (for univariate models) optional
predictive quantiles, Value-at-Risk (`VaR`), and Expected Shortfall
(`ES`) from a fitted `MS_Model` or `MS_MV_Model` object. For MS-AR /
MS-VAR models fitted with
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
omitting `newdata` performs dynamic multi-step forecasting (analytic
recursive or Monte Carlo simulation).

## Usage

``` r
ms_forecast(
  object,
  newdata = NULL,
  n_ahead = 1L,
  tvtp_newdata = NULL,
  method = c("analytic", "simulate"),
  n_sim = 500L,
  level = 0.95,
  quantiles = NULL,
  var_level = NULL,
  init_prob = NULL
)
```

## Arguments

- object:

  An S7 object of class `MS_Model` or `MS_MV_Model`.

- newdata:

  Optional matrix or data frame of new explanatory variables (1 row for
  1-step ahead, or `n_ahead` rows for multi-step ahead), or for
  `MS_MV_Model`, a list of `nEq` matrices (or a single matrix shared
  across equations). May be omitted (`NULL`) for MS-AR / MS-VAR models
  fitted via
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
  to run dynamic multi-step forecasting.

- n_ahead:

  Positive integer number of forecast horizons (default `1L`). If
  `nrow(newdata) > 1` and `n_ahead == 1L`, `n_ahead` is automatically
  set to `nrow(newdata)`.

- tvtp_newdata:

  Optional matrix or data frame of new TVTP covariates for models fitted
  with time-varying transition probabilities. If omitted for a TVTP
  model, the last in-sample TVTP covariate row is held constant.

- method:

  Forecasting method when running dynamic MS-AR forecasts: `"analytic"`
  (recursive conditional expectation, default) or `"simulate"` (Monte
  Carlo simulation returning `lower` and `upper` predictive intervals).

- n_sim:

  Integer number of Monte Carlo paths when `method = "simulate"`
  (default `500L`).

- level:

  Confidence level for simulation intervals (default `0.95`).

- quantiles:

  Optional numeric vector of probabilities in `(0, 1)` (e.g.,
  `c(0.05, 0.5, 0.95)`) at which to compute predictive mixture
  quantiles.

- var_level:

  Optional tail probability in `(0, 0.5)` (e.g., `0.05` for 5% tail
  risk) at which to compute Value-at-Risk (`VaR`) and Expected Shortfall
  (`ES`).

- init_prob:

  Optional numeric probability vector of length `k` giving the
  current-period state probabilities from which to forecast forward.
  Defaults to the final filtered probability row of `object@filtProb`.

## Value

A named list with:

- `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional
  means

- `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional
  standard deviations

- `stateProb`: `n_ahead x k` numeric matrix of forecasted regime
  probabilities

- `quantiles`: optional `n_ahead x length(quantiles)` matrix of
  predictive quantiles

- `VaR`, `ES`: optional `n_ahead x 1` matrices of Value-at-Risk and
  Expected Shortfall

- `lower`, `upper`: `n_ahead x 1` predictive interval bounds (when
  `method = "simulate"`)

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
ms_forecast(fit, newdata = df[201:205, ], n_ahead = 5,
            quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
#> 
#> ── Markov Switching Forecast (<ms_forecast>) ───────────────────────────────────
#> • Horizon: 5 steps | Equations: 1 | Regimes: 2
#> 
#> ── Forecast Summary ──
#> 
#>  h    Mean    Std     VaR      ES   q0.05    q0.5  q0.95
#>  1 -0.0093 0.0352 -0.0690 -0.0851 -0.0690 -0.0084 0.0480
#>  2 -0.0205 0.0338 -0.0786 -0.0950 -0.0786 -0.0193 0.0340
#>  3  0.0015 0.0326 -0.0551 -0.0718 -0.0551  0.0028 0.0537
#>  4 -0.0056 0.0316 -0.0607 -0.0777 -0.0607 -0.0042 0.0446
#>  5  0.0174 0.0308 -0.0365 -0.0538 -0.0365  0.0187 0.0659
#> 
#> ── Forecasted Regime Probabilities ──
#> 
#>         R1     R2
#> h=1 0.8380 0.1620
#> h=2 0.7430 0.2570
#> h=3 0.6677 0.3323
#> h=4 0.6078 0.3922
#> h=5 0.5603 0.4397
```
