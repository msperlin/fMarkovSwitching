# Rolling or Expanding-Window Out-of-Sample Backtesting

Performs a recursive expanding-window or fixed-length rolling-window
out-of-sample evaluation of a univariate Markov switching regression
model. Re-estimates parameters every `refit_every` observations and
updates state probabilities in real time via
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
between refits. Computes 1-step-ahead point forecasts, Value-at-Risk
(VaR), Expected Shortfall (ES), predictive log scores, Kupiec (1995) and
Christoffersen (1998) VaR backtests, and optional Diebold-Mariano (1995)
/ Amisano-Giacomini (2007) comparisons against a single-regime (`k = 1`)
Normal benchmark.

## Usage

``` r
ms_backtest(
  formula,
  data,
  switching = NULL,
  tvtp = NULL,
  k = 2L,
  dist = "Normal",
  window_type = c("expanding", "rolling"),
  init_window = NULL,
  refit_every = 1L,
  var_level = 0.05,
  benchmark = TRUE,
  optimizer = "BFGS",
  n_starts = 1L,
  progress = FALSE,
  ...
)
```

## Arguments

- formula:

  A two-sided model formula (see
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)).

- data:

  A data frame containing the variables in `formula`.

- switching:

  Optional switching specification passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

- tvtp:

  Optional TVTP formula passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

- k:

  Integer number of regimes (`>= 2`).

- dist:

  Error distribution passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

- window_type:

  Character: `"expanding"` (default) or `"rolling"`.

- init_window:

  Positive integer initial estimation window length. Defaults to
  `floor(0.6 * nrow(data))`.

- refit_every:

  Positive integer specifying how often (in observations) to re-estimate
  the model parameters (default `1L`). Values `> 1` accelerate long
  backtests by freezing parameters between refits and updating state
  probabilities via
  [`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md).

- var_level:

  Lower-tail probability in `(0, 0.5)` for VaR and Expected Shortfall
  (default `0.05`).

- benchmark:

  Logical; if `TRUE` (default), also evaluate a single-regime (`k = 1`)
  Gaussian linear benchmark over the exact same window and run
  Diebold-Mariano and Amisano-Giacomini tests.

- optimizer:

  Optimization algorithm passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
  (default `"BFGS"`).

- n_starts:

  Integer number of starting points per refit (default `1L`).

- progress:

  Logical; display a `cli` progress bar? Default `FALSE`.

- ...:

  Additional arguments passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

## Value

An S3 list of class `"ms_backtest"` containing `forecasts` (data frame),
`metrics` (list), `var_tests` (list), `comparison` (list or `NULL`),
`window_type`, `init_window`, `refit_every`, `var_level`, `k`, and
`dist`.

## Examples

``` r
data(sp500_monthly)
df <- sp500_monthly[1:120, ]
bt <- ms_backtest(
  ret ~ 1,
  data = df,
  k = 2,
  init_window = 90,
  refit_every = 15,
  var_level = 0.05
)
print(bt)
#> 
#> ── Markov Switching Out-of-Sample Backtest (<ms_backtest>) ─────────────────────
#> • Window: "expanding" (init = 90, refit every 15) | OOS obs: 30
#> • Model: k = 2, dist = "Normal" | VaR level: "5.0%"
#> 
#> ── Forecast Accuracy & Density Scoring ──
#> 
#> • RMSE: 3.4484 | MAE: 2.6233 | Mean Log Score: -2.6578
#> 
#> ── Value-at-Risk & Expected Shortfall Calibration Tests ──
#> 
#> • Violations: 3 / 30 (10.00% vs expected 5.00%)
#> • Kupiec POF (UC): LR = 1.239, p = 0.2656
#> • Christoffersen Indep.: LR = 3.229, p = 0.0724
#> • Christoffersen CC: LR = 4.468, p = 0.1071
#> • McNeil-Frey ES: t = -1.04, p = 0.4075 (mean exc. resid = -0.1263)
#> • Acerbi-Szekely Z2: Z2 = 3.1435 (0 = well-calibrated)
#> 
#> ── Comparison vs. Single-Regime (k = 1, Normal) Benchmark ──
#> 
#> • Benchmark RMSE: 3.458 (ratio = 0.9972) | Mean Log Score: -2.6646
#> • Diebold-Mariano (MSE, HAC/HLN): t = -0.436, p = 0.6663
#> • Amisano-Giacomini (LogS, HAC/HLN): t = 0.642, p = 0.5261 (diff = 0.0068)
```
