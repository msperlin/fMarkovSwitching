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
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 448.2331 | AIC: -880.4662 | BIC: -854.0797 | RCM: 46.73
#> 
#> ── Non-Switching Parameters ──
#> 
#> • Column 2: 0.4392 (SE = 0.0615, p = 0.000)
#> • Column 3: 0.0235 (SE = 0.0767, p = 0.760)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0375 (SE = 0.0045)
#> Regime 2
#> • Sigma: 0.0183 (SE = 0.0018)
#> consVec (col 1)
#> • Regime 1: -0.0047 (SE = 0.0050, p = 0.352)
#> • Regime 2: 0.0029 (SE = 0.0020, p = 0.154)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8717  0.0777
#> To R2  0.1283  0.9223
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0839  0.0422
#> To R2  0.0839  0.0422
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 7.79 periods
#> • Regime 2: 12.87 periods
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
#> • Parameters: 10 | Log-Likelihood: 448.2902
#> • AIC: -876.5804 | BIC: -843.5972
#> • Expected regime durations: R1 = 8.23, R2 = 12.75 periods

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

new_x_1 <- matrix(indep[idx + 1, ], nrow = 1)
fc_1 <- ms_forecast(fit_norm, newdata = new_x_1, n_ahead = 1)
fc_1
#> $condMean
#>              [,1]
#> [1,] -0.009338789
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03521092
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8379721 0.1620279
```

We can also forecast multiple horizons ahead using future covariate
rows:

``` r

new_x_5 <- indep[(idx + 1):(idx + 5), , drop = FALSE]
fc_5 <- predict(fit_norm, newdata = new_x_5, n_ahead = 5)
fc_5
#> $condMean
#>              [,1]
#> [1,] -0.009338789
#> [2,] -0.020516911
#> [3,]  0.001488624
#> [4,] -0.005558603
#> [5,]  0.017362280
#> 
#> $condStd
#>            [,1]
#> [1,] 0.03521092
#> [2,] 0.03378326
#> [3,] 0.03259400
#> [4,] 0.03161060
#> [5,] 0.03080272
#> 
#> $stateProb
#>           [,1]      [,2]
#> [1,] 0.8379721 0.1620279
#> [2,] 0.7430424 0.2569576
#> [3,] 0.6676694 0.3323306
#> [4,] 0.6078242 0.3921758
#> [5,] 0.5603079 0.4396921
```
