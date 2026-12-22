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
#> • Parameters: 8 | Log-Likelihood: 448.2331
#> • AIC: -880.4662 | BIC: -854.0797
#> • Expected regime durations: R1 = 7.79, R2 = 12.87 periods
```

Standard R modeling generics work directly on `MS_Model` S7 objects:

``` r

logLik(fit)
#> 'log Lik.' 448.2331 (df=8)
c(AIC = AIC(fit), BIC = BIC(fit))
#>       AIC       BIC 
#> -880.4662 -854.0797
head(fitted(fit))
#> [1] -0.040831963  0.009060907 -0.010892255  0.007034187  0.022797501
#> [6] -0.005012573
head(residuals(fit))
#> [1] -0.032350510  0.049933342  0.018837489 -0.007034187 -0.015629011
#> [6] -0.042528812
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
