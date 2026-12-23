# Introduction to fMarkovSwitching

## Overview

`fMarkovSwitching` estimates, simulates, diagnoses, and forecasts
univariate, multivariate, and autoregressive (MS-AR / MS-VAR) Markov
switching regression models where regression parameters, error
variances, and distribution shape parameters can switch across \\k \ge
2\\ latent regimes governed by a first-order Markov chain.

This guide walks through a complete beginner workflow on real monthly
S&P 500 returns (`sp500_monthly`):

1.  Fitting a 2-regime model with
    [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
2.  Inspecting parameters, standard errors, and regime probabilities
3.  Visualizing regimes with `autoplot()`
4.  Comparing models with
    [`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md)
    and running quick diagnostics
5.  Producing multi-step forecasts and tail-risk metrics with
    [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
6.  Simulating a synthetic Markov switching process with
    [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md)

``` r

library(fMarkovSwitching)
```

## 1. Fitting Your First Model

We use the bundled `sp500_monthly` dataset (monthly percentage
log-returns of the S&P 500 from 1950 to 1989). A classic question in
financial econometrics is whether equity returns alternate between a
calm, positive-mean **bull** regime and a turbulent, high-volatility
**bear** regime.

Passing `sort_regimes = "sigma"` orders the estimated states by
volatility (\\\sigma_1 \le \sigma_2\\), eliminating arbitrary label
switching across runs:

``` r

data(sp500_monthly)
head(sp500_monthly)
#>         date close        ret
#> 1 1950-02-28 17.22  0.9921295
#> 2 1950-03-31 17.29  0.4056801
#> 3 1950-04-28 17.96  3.8018763
#> 4 1950-05-31 18.78  4.4645411
#> 5 1950-06-30 17.69 -5.9792966
#> 6 1950-07-31 17.84  0.8443619

fit <- ms_fit(
  ret ~ 1,
  data = sp500_monthly,
  k = 2,
  dist = "Normal",
  sort_regimes = "sigma"
)

summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 479 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 6 | Log-Likelihood: -1338.2816
#> • AIC: 2688.5631 | BIC: 2713.5933
#> • Expected regime durations: R1 = 46.36, R2 = 3.14 periods
```

### Formula Specification Recipes

By default (`switching = NULL`), every regressor in `formula` and the
error scale (`switching_sigma = TRUE`) switch across regimes. Common
variations:

- `ms_fit(y ~ x1 + x2, data = df, k = 2)` — all coefficients and
  variance switch.
- `ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)` — only
  intercept and variance switch; `x1` and `x2` have constant slopes.
- `ms_fit(y ~ x1 + x2, data = df, switching = ~ x1 - 1, k = 2)` — only
  the slope of `x1` and variance switch.
- `ms_fit(y ~ 1, data = df, switching_sigma = FALSE, k = 2)` — switching
  mean with constant variance (Hamilton, 1989).
- `ms_fit(y ~ 1, data = df, tvtp = ~ z1, k = 2)` — time-varying
  transition probabilities driven by `z1`.

## 2. Inspecting Results & S7 Access

Fitted models are validated **S7** objects (`MS_Model`). Standard R
modeling generics and `generics` methods (`tidy()`, `glance()`,
`augment()`) work out of the box:

``` r

coef(fit)
#> $sigma
#>          [,1]     [,2]
#> [1,] 3.607875 7.994374
#> 
#> $indep_nS
#>      [,1]
#> 
#> $indep_S
#>          [,1]      [,2]
#> [1,] 0.861362 -2.727936
#> 
#> $P
#>            [,1]      [,2]
#> [1,] 0.97843073 0.3184009
#> [2,] 0.02156927 0.6815991
confint(fit)
#>                        2.5 %      97.5 %
#> (Intercept) [R1]  0.48142963  1.24129439
#> (Intercept) [R2] -7.20189312  1.74602208
#> sigma [R1]        3.25865950  3.95709007
#> sigma [R2]        4.91101516 11.07773282
#> P[1|1]            0.94488412  1.01197734
#> P[2|1]           -0.01197734  0.05511588
#> P[1|2]           -0.01352027  0.65032207
#> P[2|2]            0.34967793  1.01352027
c(logLik = as.numeric(logLik(fit)), AIC = AIC(fit), BIC = BIC(fit))
#>    logLik       AIC       BIC 
#> -1338.282  2688.563  2713.593
```

When you need raw slots directly, use `@` (rather than `$`):

``` r

# Column-stochastic transition matrix: P[i, j] = Pr(S_t = i | S_{t-1} = j)
round(fit@Coeff$P, 4)
#>        [,1]   [,2]
#> [1,] 0.9784 0.3184
#> [2,] 0.0216 0.6816

# Expected duration (in months) of each regime
round(fit@stateDur, 2)
#> [1] 46.36  3.14

# First few smoothed regime probabilities
head(round(fit@smoothProb, 4))
#>        [,1]   [,2]
#> [1,] 0.9870 0.0130
#> [2,] 0.9908 0.0092
#> [3,] 0.9895 0.0105
#> [4,] 0.9826 0.0174
#> [5,] 0.9633 0.0367
#> [6,] 0.9851 0.0149
```

### Understanding the Four Regime Outputs

- `fit@predProb` (**predicted**): \\\Pr(S_t = j \mid
  \mathcal{I}\_{t-1})\\, 1-step-ahead probabilities with no look-ahead.
- `fit@filtProb` (**filtered**): \\\Pr(S_t = j \mid \mathcal{I}\_t)\\,
  real-time probabilities using data up to \\t\\.
- `fit@smoothProb` (**smoothed**): \\\Pr(S_t = j \mid \mathcal{I}\_T)\\,
  full-sample retrospective probabilities (ideal for dating historical
  regimes).
- `ms_viterbi(fit)` (**Viterbi**): globally most likely discrete regime
  sequence.

## 3. Visualizing Regimes

Because `sp500_monthly` contains a `date` column,
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
automatically stores the timestamps in `fit@time_index`. Both base
`plot(fit)` and
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
use these dates automatically:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::autoplot(fit, type = "regimes", regime = 2, threshold = 0.5)
} else {
  plot(fit)
}
```

![](introduction_files/figure-html/plot-regimes-1.png)

## 4. Model Selection & Diagnostics

Use
[`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md)
to compare single-regime (\\k = 1\\) and multi-regime models across
distributions, and
[`ms_rcm()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_rcm.md)
to check how sharply the model separates regimes (Ang & Bekaert’s Regime
Classification Measure: `0` = perfect separation, `100` =
uninformative):

``` r

sel <- ms_select(
  ret ~ 1,
  data = sp500_monthly,
  k = 1:2,
  dist = c("Normal", "t")
)
print(sel)
#> $table
#>       model k   dist n_params    logLik      AIC      BIC     HQIC      ICL
#> 1      k1_t 1      t        3 -1345.188 2696.377 2708.892 2701.297 2708.892
#> 2 k2_Normal 2 Normal        6 -1338.282 2688.563 2713.593 2698.403 2844.643
#> 3      k2_t 2      t        8 -1335.473 2686.947 2720.320 2700.066 2750.537
#> 4 k1_Normal 1 Normal        2 -1358.612 2721.224 2729.567 2724.504 2729.567
#>         RCM convergence
#> 1  0.000000           0
#> 2 14.146284           0
#> 3  3.309937           0
#> 4  0.000000           0
#> 
#> $best
#> $best$LL
#> [1] -1345.188
#> 
#> $best$nParameter
#> [1] 3
#> 
#> $best$nobs
#> [1] 479
#> 
#> $best$k
#> [1] 1
#> 
#> $best$distrib
#> [1] "t"
#> 
#> $best$coef
#> (Intercept) 
#>   0.7513438 
#> 
#> $best$sigma
#>          
#> 3.466055 
#> 
#> $best$v
#>          
#> 7.049745 
#> 
#> $best$convergence
#> [1] 0
#> 
#> 
#> $fits
#> $fits$k1_Normal
#> $fits$k1_Normal$LL
#> [1] -1358.612
#> 
#> $fits$k1_Normal$nParameter
#> [1] 2
#> 
#> $fits$k1_Normal$nobs
#> [1] 479
#> 
#> $fits$k1_Normal$k
#> [1] 1
#> 
#> $fits$k1_Normal$distrib
#> [1] "Normal"
#> 
#> $fits$k1_Normal$coef
#> (Intercept) 
#>   0.6328706 
#> 
#> $fits$k1_Normal$sigma
#> [1] 4.126427
#> 
#> $fits$k1_Normal$convergence
#> [1] 0
#> 
#> 
#> $fits$k2_Normal
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 479 | Regimes: 2 | Distribution: "Normal" | Parameters: 6
#> • Log-Likelihood: -1338.2816 | AIC: 2688.5631 | BIC: 2713.5933 | RCM: 14.15
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 7.9944 (SE = 1.5732)
#> Regime 2
#> • Sigma: 3.6079 (SE = 0.1782)
#> (Intercept) (col 1)
#> • Regime 1: -2.7279 (SE = 2.2827, p = 0.233)
#> • Regime 2: 0.8614 (SE = 0.1938, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.6816  0.0216
#> To R2  0.3184  0.9784
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1694  0.0171
#> To R2  0.1694  0.0171
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 3.14 periods
#> • Regime 2: 46.36 periods
#> 
#> $fits$k1_t
#> $fits$k1_t$LL
#> [1] -1345.188
#> 
#> $fits$k1_t$nParameter
#> [1] 3
#> 
#> $fits$k1_t$nobs
#> [1] 479
#> 
#> $fits$k1_t$k
#> [1] 1
#> 
#> $fits$k1_t$distrib
#> [1] "t"
#> 
#> $fits$k1_t$coef
#> (Intercept) 
#>   0.7513438 
#> 
#> $fits$k1_t$sigma
#>          
#> 3.466055 
#> 
#> $fits$k1_t$v
#>          
#> 7.049745 
#> 
#> $fits$k1_t$convergence
#> [1] 0
#> 
#> 
#> $fits$k2_t
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 479 | Regimes: 2 | Distribution: "t" | Parameters: 8
#> • Log-Likelihood: -1335.4733 | AIC: 2686.9467 | BIC: 2720.3203 | RCM: 3.31
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 1.3422 (SE = 0.9347)
#> • Degrees of freedom (v): 1.0001 (SE = 0.0087)
#> Regime 2
#> • Sigma: 3.5031 (SE = 0.1854)
#> • Degrees of freedom (v): 20.1307 (SE = 17.9988)
#> (Intercept) (col 1)
#> • Regime 1: -8.7482 (SE = 0.6364, p = 0.000)
#> • Regime 2: 0.8812 (SE = 0.1764, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1   0.526  0.0132
#> To R2   0.474  0.9868
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1766  0.0077
#> To R2  0.1766  0.0077
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 2.11 periods
#> • Regime 2: 75.63 periods
#> 
#> 
#> $criterion
#> [1] "BIC"
#> 
#> attr(,"class")
#> [1] "ms_select"

ms_rcm(fit)
#> [1] 14.14628
```

## 5. Multi-Step Forecasting & Tail Risk

[`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
(or [`predict()`](https://rdrr.io/r/stats/predict.html)) projects regime
probabilities forward via \\P^h\\ and computes conditional means,
Law-of-Total-Variance standard deviations, predictive mixture quantiles,
Value-at-Risk (`VaR`), and Expected Shortfall (`ES`):

``` r

fc <- ms_forecast(
  fit,
  newdata = matrix(1, nrow = 5, ncol = 1),
  n_ahead = 5,
  quantiles = c(0.05, 0.50, 0.95),
  var_level = 0.05
)
fc
#> $condMean
#>           [,1]
#> [1,] 0.7535367
#> [2,] 0.7127755
#> [3,] 0.6858720
#> [4,] 0.6681148
#> [5,] 0.6563946
#> 
#> $condStd
#>          [,1]
#> [1,] 3.862774
#> [2,] 3.954091
#> [3,] 4.012998
#> [4,] 4.051311
#> [5,] 4.076359
#> 
#> $stateProb
#>           [,1]       [,2]
#> [1,] 0.9699592 0.03004079
#> [2,] 0.9586029 0.04139709
#> [3,] 0.9511074 0.04889259
#> [4,] 0.9461602 0.05383984
#> [5,] 0.9428948 0.05710517
#> 
#> $quantiles
#>          q0.05      q0.5    q0.95
#> [1,] -5.447123 0.8134340 6.867392
#> [2,] -5.601179 0.7948599 6.895225
#> [3,] -5.707017 0.7824591 6.913830
#> [4,] -5.778760 0.7742118 6.926213
#> [5,] -5.826954 0.7687408 6.934431
#> 
#> $VaR
#>           [,1]
#> [1,] -5.447123
#> [2,] -5.601179
#> [3,] -5.707017
#> [4,] -5.778760
#> [5,] -5.826954
#> 
#> $ES
#>           [,1]
#> [1,] -7.792347
#> [2,] -8.230472
#> [3,] -8.513332
#> [4,] -8.697205
#> [5,] -8.817317
```

## 6. Simulating a Markov Switching Process

Use
[`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md)
to generate synthetic series with known ground-truth regimes—useful for
testing estimation recovery or Monte Carlo studies:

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

## Where to Go Next

- **Core workflows**:
  [`vignette("estimation-and-forecasting")`](https://msperlin.github.io/fMarkovSwitching/articles/estimation-and-forecasting.md)
  and
  [`vignette("simulation-and-regimes")`](https://msperlin.github.io/fMarkovSwitching/articles/simulation-and-regimes.md)
- **Selection & specification tests**:
  [`vignette("diagnostics-and-selection")`](https://msperlin.github.io/fMarkovSwitching/articles/diagnostics-and-selection.md)
- **Real-time filtering, NAs & tail risk**:
  [`vignette("filtering-risk-and-visualization")`](https://msperlin.github.io/fMarkovSwitching/articles/filtering-risk-and-visualization.md)
- **GED, TVTP, constraints, multivariate & MS-VAR**:
  [`vignette("advanced-models")`](https://msperlin.github.io/fMarkovSwitching/articles/advanced-models.md)
- **Classic empirical studies**:
  [`vignette("literature-replications")`](https://msperlin.github.io/fMarkovSwitching/articles/literature-replications.md)
