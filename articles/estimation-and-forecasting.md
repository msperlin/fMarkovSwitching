# Estimation and Forecasting with Normal and Student-t Regimes

This vignette demonstrates estimating 2-regime Markov switching
regressions with Normal and Student-*t* innovations and producing
ex-ante conditional mean and volatility forecasts.

``` r

library(markovswitch)
data(dep)
data(indep)
```

## 1. Fitting a 2-State Normal Model

We fit a 2-regime model on the first 200 observations where the
intercept and error variance switch across regimes (`switching = ~ 1`)
while the remaining two explanatory variables have non-switching slopes:

``` r

idx <- 200
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])

fit_norm <- ms_fit(
  y ~ x1 + x2,
  data = df[1:idx, ],
  switching = ~ 1,
  k = 2,
  dist = "Normal"
)

print(fit_norm)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> Call: `ms_fit(formula = y ~ x1 + x2, data = df[1:idx, ], switching = ~1, k = 2,
#> dist = "Normal")`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 448.2331 | AIC: -880.4662 | BIC: -854.0797 | RCM: 46.74
#> • Expected regime durations: R1 = 7.79, R2 = 12.87 periods
#> Use `summary()` for parameter estimates, standard errors, and transition
#> matrix.
plot(fit_norm)
```

![](estimation-and-forecasting_files/figure-html/fit-normal-1.png)

## 2. Fitting a 2-State Student-t Model

Financial return series frequently exhibit heavy tails even within
regimes. We can switch the innovation distribution to `"t"` and compare
both models via information criteria:

``` r

fit_t <- ms_fit(
  y ~ x1 + x2,
  data = df[1:idx, ],
  switching = ~ 1,
  k = 2,
  dist = "t"
)

summary(fit_t)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ x1 + x2, data = df[1:idx, ], switching = ~1, k = 2,
#> dist = "t")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "t" | Parameters: 10
#> • Log-Likelihood: 448.2902 | AIC: -876.5804 | BIC: -843.5972 | RCM: 47.95
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x1 (col 2): 0.4422 (SE = 0.0616, p = 0.000)
#> • x2 (col 3): 0.0221 (SE = 0.0765, p = 0.773)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0355 (SE = 0.0067)
#> • Degrees of freedom (v): 24.3548 (SE = 66.1104)
#> Regime 2
#> • Sigma: 0.0182 (SE = 0.0018)
#> • Degrees of freedom (v): 14914.9252 (SE = 1113166.0824)
#> (Intercept) (col 1)
#> • Regime 1: -0.0054 (SE = 0.0054, p = 0.311)
#> • Regime 2: 0.0030 (SE = 0.0021, p = 0.143)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8784  0.0784
#> To R2  0.1216  0.9216
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0826  0.0431
#> To R2  0.0826  0.0431
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 8.23 periods
#> • Regime 2: 12.75 periods

data.frame(
  model = c("Normal", "Student-t"),
  logLik = c(as.numeric(logLik(fit_norm)), as.numeric(logLik(fit_t))),
  AIC = c(AIC(fit_norm), AIC(fit_t)),
  BIC = c(BIC(fit_norm), BIC(fit_t))
)
#>       model   logLik       AIC       BIC
#> 1    Normal 448.2331 -880.4662 -854.0797
#> 2 Student-t 448.2902 -876.5804 -843.5972
```

## 3. Ex-Ante Forecasting

Using observation `201` (held out from estimation), we compute a
1-step-ahead forecast for the conditional mean and conditional standard
deviation:

``` r

fc_1 <- ms_forecast(fit_norm, newdata = df[idx + 1, , drop = FALSE], n_ahead = 1)
fc_1
#> 
#> ── Markov Switching Forecast (<ms_forecast>) ───────────────────────────────────
#> • Horizon: 1 step | Equations: 1 | Regimes: 2
#> 
#> ── Forecast Summary ──
#> 
#>  h    Mean    Std
#>  1 -0.0093 0.0352
#> 
#> ── Forecasted Regime Probabilities ──
#> 
#>        R1    R2
#> h=1 0.838 0.162
```

We can also forecast multiple horizons ahead using future covariate
rows:

``` r

fc_5 <- predict(fit_norm, newdata = df[(idx + 1):(idx + 5), ], n_ahead = 5)
fc_5
#> 
#> ── Markov Switching Forecast (<ms_forecast>) ───────────────────────────────────
#> • Horizon: 5 steps | Equations: 1 | Regimes: 2
#> 
#> ── Forecast Summary ──
#> 
#>  h    Mean    Std
#>  1 -0.0093 0.0352
#>  2 -0.0205 0.0338
#>  3  0.0015 0.0326
#>  4 -0.0056 0.0316
#>  5  0.0174 0.0308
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
