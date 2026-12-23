# Real-Time Filtering, Missing Data, Tail Risk & Regime Visualization

In applied macroeconomics and quantitative finance, fitting an in-sample
model is only the first step. Analysts routinely need to:

1.  Track regimes in real time on **out-of-sample** data without
    re-estimating
    ([`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md))
2.  Handle **missing observations (`NA`)** natively in the Hamilton
    filter
3.  Forecast **predictive quantiles, Value-at-Risk (VaR), and Expected
    Shortfall (ES)**
4.  Score out-of-sample **predictive densities** via Log Score and CRPS
    ([`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md))
5.  Preserve **date/time indices** and plot **NBER-style shaded regime
    bands**

``` r

library(fMarkovSwitching)
```

## 1. Time-Index Preservation & Regime Shading Plots

When `data` contains a `Date` or `POSIXt` column (or when `dep` is a
`ts`, `zoo`, or `xts` object),
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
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
#> ✔ Optimization converged (code 0)
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 6 | Log-Likelihood: -817.9927
#> • AIC: 1647.9855 | BIC: 1670.2082
#> • Expected regime durations: R1 = 56.59, R2 = 10.98 periods

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::autoplot(fit_sp, type = "regimes", regime = 2, threshold = 0.5)
}
```

![](filtering-risk-and-visualization_files/figure-html/time-and-shading-1.png)

## 2. Out-of-Sample Real-Time Filtering (`ms_filter()`)

[`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md)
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
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
and
[`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)
handle `NA` values in the dependent variable natively inside the C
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

[`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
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
[`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md)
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
