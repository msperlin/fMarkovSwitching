# Real-Time Filtering, Missing Data, Tail Risk & Regime Visualization

In applied macroeconomics and quantitative finance, fitting an in-sample
model is only the first step. Analysts routinely need to:

1.  Track regimes in real time on **out-of-sample** data without
    re-estimating
    ([`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md))
2.  Handle **missing observations (`NA`)** natively in the Hamilton
    filter
3.  Forecast **predictive quantiles, Value-at-Risk (VaR), and Expected
    Shortfall (ES)**
4.  Score out-of-sample **predictive densities** via Log Score and CRPS
    ([`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md))
5.  Preserve **date/time indices** and plot **NBER-style shaded regime
    bands**
6.  Run **rolling/expanding VaR & Expected Shortfall backtests**
    ([`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md))
    and visualize forecasts, PITs, and filters with `autoplot()`

``` r

library(markovswitch)
```

## 1. Time-Index Preservation & Regime Shading Plots

When `data` contains a `Date` or `POSIXt` column (or when `dep` is a
`ts`, `zoo`, or `xts` object),
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
automatically preserves the timestamps in `fit@time_index` for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), `augment()`,
and
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

Using `autoplot(fit, type = "regimes", regime = 2)` overlays the
observed series with shaded bands whenever the smoothed probability of
Regime 2 exceeds the threshold (default `0.5`):

``` r

data(sp500_monthly)
train_df <- sp500_monthly[1:300, ]
test_df  <- sp500_monthly[301:400, ]

fit_sp <- ms_fit(
  ret ~ 1,
  data = train_df,
  switching = ~ 1,
  k = 2,
  dist = "Normal",
  sort_regimes = "sigma"
)
summary(fit_sp)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = ret ~ 1, data = train_df, switching = ~1, k = 2, dist =
#> "Normal", sort_regimes = "sigma")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal" | Parameters: 6
#> • Log-Likelihood: -817.9927 | AIC: 1647.9855 | BIC: 1670.2082 | RCM: 18.42
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 3.2522 (SE = 0.1655)
#> Regime 2
#> • Sigma: 5.9309 (SE = 0.8216)
#> (Intercept) (col 1)
#> • Regime 1: 0.8837 (SE = 0.2283, p = 0.000)
#> • Regime 2: -1.7611 (SE = 1.0974, p = 0.110)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.9823  0.0911
#> To R2  0.0177  0.9089
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0125  0.0637
#> To R2  0.0125  0.0637
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 56.59 periods
#> • Regime 2: 10.98 periods

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::autoplot(fit_sp, type = "regimes", regime = 2, threshold = 0.5)
}
```

![](filtering-risk-and-visualization_files/figure-html/time-and-shading-1.png)

## 2. Out-of-Sample Real-Time Filtering (`ms_filter()`)

[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
pushes new observations through the C Hamilton filter, Kim smoother, and
Viterbi decoder while keeping all estimated parameters frozen. By
default (`init_prob = "last"`), it continues the Markov chain directly
from the last in-sample filtered state probability:

``` r

oos <- ms_filter(fit_sp, newdata = test_df)
print(oos)
#> 
#> ── Out-of-Sample Markov Switching Filter (<ms_filter>) ─────────────────────────
#> • Observations: 100 | Regimes: 2 | Distribution: "Normal"
#> • Out-of-Sample Log-Likelihood: -294.1252 (Mean Log Score: -2.9413)

# Inspect real-time filtered probability of the high-volatility regime (Regime 2)
head(data.frame(
  date = oos$time_index,
  ret = as.numeric(oos$dep),
  prob_high_vol = round(oos$filtProb[, 2], 4),
  viterbi = oos$viterbi
))
#>         date       ret prob_high_vol viterbi
#> 1 1975-02-28  5.816106        0.8539       1
#> 2 1975-03-31  2.146187        0.6262       1
#> 3 1975-04-30  4.618188        0.4465       1
#> 4 1975-05-30  4.315604        0.2871       1
#> 5 1975-06-30  4.336839        0.1762       1
#> 6 1975-07-31 -7.005147        0.5980       1
```

## 3. Native Missing-Data (`NA`) Handling in the Hamilton Filter

Real-world macro and financial series frequently contain gaps or
ragged-edge observations.
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
handles `NA` values in the dependent variable natively inside the C
Hamilton filter: at missing dates, the log-likelihood contribution is
skipped (`0`) and state probabilities propagate purely through the
transition matrix \\P\\:

``` r

df_gap <- train_df[1:150, ]
df_gap$ret[c(25, 26, 75, 110)] <- NA_real_

fit_gap <- ms_fit(ret ~ 1, data = df_gap, switching = ~ 1, k = 2, optimizer = "EM-BFGS")
c(total_rows = nrow(fit_gap@filtProb), observed_nobs = nobs(fit_gap))
#>    total_rows observed_nobs 
#>           150           146

# At missing dates, filtered probabilities equal predicted probabilities
rbind(
  predicted = fit_gap@predProb[25, ],
  filtered  = fit_gap@filtProb[25, ]
)
#>                [,1]      [,2]
#> predicted 0.0323011 0.9676989
#> filtered  0.0323011 0.9676989
```

## 4. Predictive Quantiles, Value-at-Risk (VaR) & Expected Shortfall (ES)

[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
computes exact predictive mixture quantiles (`quantiles`) as well as
left-tail Value-at-Risk (`VaR`) and Expected Shortfall (`ES`) at any
horizon:

``` r

fc_risk <- ms_forecast(
  fit_sp,
  newdata = test_df[1:5, , drop = FALSE],
  n_ahead = 5,
  quantiles = c(0.05, 0.50, 0.95),
  var_level = 0.05
)

data.frame(
  horizon = 1:5,
  mean = round(as.numeric(fc_risk$condMean), 3),
  sd = round(as.numeric(fc_risk$condStd), 3),
  q05_VaR = round(as.numeric(fc_risk$VaR), 3),
  ES_05 = round(as.numeric(fc_risk$ES), 3),
  q95 = round(fc_risk$quantiles[, "q0.95"], 3)
)
#>   horizon   mean    sd q05_VaR   ES_05   q95
#> 1       1 -1.455 5.748 -11.159 -13.687 7.756
#> 2       2 -1.247 5.612 -10.883 -13.450 7.594
#> 3       3 -1.062 5.480 -10.608 -13.215 7.452
#> 4       4 -0.897 5.355 -10.336 -12.983 7.327
#> 5       5 -0.750 5.237 -10.067 -12.754 7.218
```

## 5. Out-of-Sample Predictive Density Scoring (`ms_score()`)

To compare competing regime-switching models on out-of-sample density
forecasting,
[`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md)
reports the **Mean Log Predictive Score** (higher is better) and
**Continuous Ranked Probability Score (CRPS)** (lower is better),
alongside RMSE and MAE:

``` r

fit_sp_t <- ms_fit(
  ret ~ 1,
  data = train_df,
  switching = ~ 1,
  k = 2,
  dist = "t",
  sort_regimes = "sigma"
)

sc_norm <- ms_score(fit_sp, newdata = test_df)
sc_t    <- ms_score(fit_sp_t, newdata = test_df)

print(sc_norm)
#> 
#> ── Out-of-Sample Predictive Score Evaluation ───────────────────────────────────
#> • Evaluated Observations: 100 | Distribution: "Normal"
#> • Mean Log Predictive Score: -2.9413 (higher is better)
#> • Mean CRPS: 2.486 (lower is better)
#> • Point Accuracy: RMSE = 4.4103 | MAE = 3.5736
print(sc_t)
#> 
#> ── Out-of-Sample Predictive Score Evaluation ───────────────────────────────────
#> • Evaluated Observations: 100 | Distribution: "t"
#> • Mean Log Predictive Score: -2.9466 (higher is better)
#> • Mean CRPS: 2.5001 (lower is better)
#> • Point Accuracy: RMSE = 4.4311 | MAE = 3.5872
```

## 6. Expanding-Window VaR & Expected Shortfall Backtesting (`ms_backtest()`)

[`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md)
automates recursive expanding- or rolling-window out-of-sample
evaluation. Between refits (`refit_every`), it updates regime
probabilities in real time via
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
and computes 1-step-ahead forecasts, VaR, Expected Shortfall (ES),
Kupiec (1995) and Christoffersen (1998) VaR tests, **ES exceedance
residual tests**, and Diebold–Mariano / Amisano–Giacomini comparisons
against a single-regime (`k = 1`) benchmark:

``` r

bt <- ms_backtest(
  ret ~ 1,
  data = sp500_monthly[1:140, ],
  k = 2,
  window_type = "expanding",
  init_window = 90,
  refit_every = 15,
  var_level = 0.05
)
print(bt)
#> 
#> ── Markov Switching Out-of-Sample Backtest (<ms_backtest>) ─────────────────────
#> • Window: "expanding" (init = 90, refit every 15) | OOS obs: 50
#> • Model: k = 2, dist = "Normal" | VaR level: "5.0%"
#> 
#> ── Forecast Accuracy & Density Scoring ──
#> 
#> • RMSE: 3.2618 | MAE: 2.5483 | Mean Log Score: -2.6051
#> 
#> ── Value-at-Risk & Expected Shortfall Calibration Tests ──
#> 
#> • Violations: 4 / 50 (8.00% vs expected 5.00%)
#> • Kupiec POF (UC): LR = 0.808, p = 0.3687
#> • Christoffersen Indep.: LR = 1.709, p = 0.1911
#> • Christoffersen CC: LR = 2.517, p = 0.2841
#> • McNeil-Frey ES: t = -0.686, p = 0.5422 (mean exc. resid = -0.0703)
#> • Acerbi-Szekely Z2: Z2 = 2.6651 (0 = well-calibrated)
#> 
#> ── Comparison vs. Single-Regime (k = 1, Normal) Benchmark ──
#> 
#> • Benchmark RMSE: 3.2539 (ratio = 1.0024) | Mean Log Score: -2.6053
#> • Diebold-Mariano (MSE, HAC/HLN): t = 0.359, p = 0.7208
#> • Amisano-Giacomini (LogS, HAC/HLN): t = 0.018, p = 0.9854 (diff = 2e-04)
```

## 7. `ggplot2::autoplot()` Methods for Forecasts, PITs & Filters

In addition to `autoplot(fit)` for fitted models, `markovswitch`
provides dedicated
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods for `ms_forecast`, `ms_pit`, `ms_filter`, `ms_backtest`,
`ms_select`, `ms_irf`, and `ms_fevd` objects:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # Forecast fan chart (mean, quantiles, VaR, ES)
  print(ggplot2::autoplot(fc_risk, type = "forecast"))

  # 1-step-ahead PIT calibration histogram with uniform confidence band
  pit_sp <- ms_pit(fit_sp, lags = 4)
  print(ggplot2::autoplot(pit_sp, bins = 10))

  # Out-of-sample filtered regime shading on test data
  print(ggplot2::autoplot(oos, type = "regimes", regime = 2, threshold = 0.5))
}
```

![](filtering-risk-and-visualization_files/figure-html/autoplot-gallery-1.png)![](filtering-risk-and-visualization_files/figure-html/autoplot-gallery-2.png)![](filtering-risk-and-visualization_files/figure-html/autoplot-gallery-3.png)
