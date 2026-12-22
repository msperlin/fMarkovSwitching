# Introduction to fMarkovSwitching

## Overview

`fMarkovSwitching` estimates, simulates, and forecasts univariate Markov
switching regression models where regression parameters and error
variances (and optionally Student-t degrees of freedom) switch across
\\k \ge 2\\ latent regimes governed by a first-order Markov chain.

``` r

library(fMarkovSwitching)
```

## Fitting a Model with the Formula Interface

We use the bundled `dep` and `indep` datasets to fit a 2-regime model
where the intercept and variance switch across regimes while `x1` and
`x2` have non-switching slopes:

``` r

data(dep)
data(indep)

df <- data.frame(
  y = dep[1:200],
  x1 = indep[1:200, 2],
  x2 = indep[1:200, 3]
)

fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2, dist = "Normal")
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 446.6408
#> • AIC: -877.2817 | BIC: -850.8952
#> • Expected regime durations: R1 = 6.89, R2 = 13.48 periods
```

Standard R modeling generics work directly on `MS_Model` S7 objects:

``` r

logLik(fit)
#> 'log Lik.' 446.6408 (df=8)
c(AIC = AIC(fit), BIC = BIC(fit))
#>       AIC       BIC 
#> -877.2817 -850.8952
head(fitted(fit))
#> [1] -0.038700797  0.009459376 -0.010009372  0.007489541  0.022817358
#> [6] -0.004424026
head(residuals(fit))
#> [1] -0.034481676  0.049534873  0.017954605 -0.007489541 -0.015648869
#> [6] -0.043117359
```

## Multi-Step Forecasting

``` r

new_df <- data.frame(
  x1 = indep[201:205, 2],
  x2 = indep[201:205, 3]
)
fc <- predict(fit, newdata = new_df, n_ahead = 5)
fc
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

## Simulating a Markov Switching Process

``` r

set.seed(42)
P <- matrix(c(0.90, 0.10, 0.08, 0.92), nrow = 2, ncol = 2)
coeff <- list(
  P = P,
  S = c(1, 0),
  nS_param = matrix(0.6, nrow = 1, ncol = 1),
  S_param = matrix(c(1.2, -1.2), nrow = 1, ncol = 2),
  sigma = matrix(c(0.15, 0.50), nrow = 1, ncol = 2)
)

sim <- ms_simulate(nr = 200, coeff = coeff, k = 2, dist = "Normal")
print(sim)
#> 
#> ── Simulated Markov Switching Process (<MS_Simul>) ─────────────────────────────
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Predictors: 2 total (1 switching, 1 non-switching)
#> 
#> ── True Non-Switching Parameters ──
#> 
#> • Column 2: 0.6000
#> 
#> ── True Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.1500
#> Regime 2
#> • Sigma: 0.5000
#> Column 1
#> • Regime 1: 1.2000
#> • Regime 2: -1.2000
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1     0.9    0.08
#> To R2     0.1    0.92
```
