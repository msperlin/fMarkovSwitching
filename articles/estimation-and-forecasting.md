# Estimation and Forecasting with Normal and Student-t Regimes

This vignette demonstrates estimating 2-regime Markov switching
regressions with Normal and Student-*t* innovations and producing
ex-ante conditional mean and volatility forecasts.

``` r

library(fMarkovSwitching)
data(dep)
data(indep)
```

## 1. Fitting a 2-State Normal Model

We fit a 2-regime model on the first 200 observations where the first
column (intercept) and error variance switch across regimes while the
remaining two explanatory variables have non-switching slopes
(`S = c(1, 0, 0)`):

``` r

idx <- 200
fit_norm <- ms_fit_matrix(
  dep = dep[1:idx],
  indep = indep[1:idx, ],
  S = c(1, 0, 0),
  k = 2,
  dist = "Normal"
)

print(fit_norm)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 446.6408 | AIC: -877.2817 | BIC: -850.8952
#> 
#> ── Non-Switching Parameters ──
#> 
#> • Column 2: 0.4311 (SE = 0.0616, p = 0.000)
#> • Column 3: 0.0160 (SE = 0.0764, p = 0.834)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0383 (SE = 0.0047, p = 0.000)
#> Regime 2
#> • Sigma: 0.0184 (SE = 0.0018, p = 0.000)
#> consVec (col 1)
#> • Regime 1: -0.0047 (SE = 0.0053, p = 0.377)
#> • Regime 2: 0.0029 (SE = 0.0020, p = 0.154)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8549  0.0742
#> To R2  0.1451  0.9258
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 6.89 periods
#> • Regime 2: 13.48 periods
plot(fit_norm)
```

![](estimation-and-forecasting_files/figure-html/fit-normal-1.png)

## 2. Fitting a 2-State Student-t Model

Financial return series frequently exhibit heavy tails even within
regimes. We can switch the innovation distribution to `"t"` and compare
both models via information criteria:

``` r

fit_t <- ms_fit_matrix(
  dep = dep[1:idx],
  indep = indep[1:idx, ],
  S = c(1, 0, 0),
  k = 2,
  dist = "t"
)

summary(fit_t)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "t"
#> • Parameters: 10 | Log-Likelihood: 446.6573
#> • AIC: -873.3146 | BIC: -840.3314
#> • Expected regime durations: R1 = 7.03, R2 = 13.41 periods

data.frame(
  model = c("Normal", "Student-t"),
  logLik = c(as.numeric(logLik(fit_norm)), as.numeric(logLik(fit_t))),
  AIC = c(AIC(fit_norm), AIC(fit_t)),
  BIC = c(BIC(fit_norm), BIC(fit_t))
)
#>       model   logLik       AIC       BIC
#> 1    Normal 446.6408 -877.2817 -850.8952
#> 2 Student-t 446.6573 -873.3146 -840.3314
```

## 3. Ex-Ante Forecasting

Using observation `201` (held out from estimation), we compute a
1-step-ahead forecast for the conditional mean and conditional standard
deviation:

``` r

new_x_1 <- matrix(indep[idx + 1, ], nrow = 1)
fc_1 <- ms_forecast(fit_norm, newdata = new_x_1, n_ahead = 1)
fc_1
#> $condMean
#>              [,1]
#> [1,] -0.008909926
#> 
#> $condStd
#>           [,1]
#> [1,] 0.0345859
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8134974 0.1865026
```

We can also forecast multiple horizons ahead using future covariate
rows:

``` r

new_x_5 <- indep[(idx + 1):(idx + 5), , drop = FALSE]
fc_5 <- predict(fit_norm, newdata = new_x_5, n_ahead = 5)
fc_5
#> $condMean
#>              [,1]
#> [1,] -0.008909926
#> [2,] -0.019629328
#> [3,]  0.002026237
#> [4,] -0.005123021
#> [5,]  0.016907783
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03458590
#> [2,] 0.03251694
#> [3,] 0.03090170
#> [4,] 0.02964069
#> [5,] 0.02865622
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8134974 0.1865026
#> [2,] 0.7093015 0.2906985
#> [3,] 0.6279559 0.3720441
#> [4,] 0.5644495 0.4355505
#> [5,] 0.5148701 0.4851299
```
