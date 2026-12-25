# Introduction to markovswitch

## Overview

`markovswitch` estimates, simulates, diagnoses, and forecasts
univariate, multivariate, and autoregressive (MS-AR / MS-VAR) Markov
switching regression models where regression parameters, error
variances, and distribution shape parameters can switch across \\k \ge
2\\ latent regimes governed by a first-order Markov chain.

This guide walks through a complete beginner workflow on real monthly
S&P 500 returns (`sp500_monthly`):

1.  Fitting a 2-regime model with
    [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
2.  Inspecting parameters, standard errors, and regime probabilities
3.  Visualizing regimes with `autoplot()`
4.  Comparing models with
    [`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md)
    and running quick diagnostics
5.  Producing multi-step forecasts and tail-risk metrics with
    [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
6.  Simulating a synthetic Markov switching process with
    [`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)

``` r

library(markovswitch)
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
#> Call: `ms_fit(formula = ret ~ 1, data = sp500_monthly, k = 2, dist = "Normal",
#> sort_regimes = "sigma")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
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
#> • Sigma: 3.6079 (SE = 0.1782)
#> Regime 2
#> • Sigma: 7.9944 (SE = 1.5732)
#> (Intercept) (col 1)
#> • Regime 1: 0.8614 (SE = 0.1938, p = 0.000)
#> • Regime 2: -2.7279 (SE = 2.2827, p = 0.233)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.9784  0.3184
#> To R2  0.0216  0.6816
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0171  0.1694
#> To R2  0.0171  0.1694
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 46.36 periods
#> • Regime 2: 3.14 periods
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
#> (Intercept) [R1] (Intercept) [R2]       sigma [R1]       sigma [R2] 
#>       0.86136181      -2.72791700       3.60787437       7.99436758 
#>           P[1|1]           P[2|1]           P[1|2]           P[2|2] 
#>       0.97843071       0.02156929       0.31840094       0.68159906
confint(fit)
#>                        2.5 %      97.5 %
#> (Intercept) [R1]  0.48142934  1.24129428
#> (Intercept) [R2] -7.20185652  1.74602251
#> sigma [R1]        3.25865900  3.95708975
#> sigma [R2]        4.91101494 11.07772021
#> P[1|1]            0.94488403  1.01197738
#> P[2|1]           -0.01197738  0.05511597
#> P[1|2]           -0.01352028  0.65032216
#> P[2|2]            0.34967784  1.01352028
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
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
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
[`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md)
to compare single-regime (\\k = 1\\) and multi-regime models across
distributions, and
[`ms_rcm()`](https://msperlin.github.io/markovswitch/reference/ms_rcm.md)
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
#> 
#> ── Markov Switching Model Selection (Ranked by BIC) ────────────────────────────
#>      model k   dist n_params   logLik     AIC     BIC    HQIC     ICL   RCM
#>       k1_t 1      t        3 -1345.19 2696.38 2708.89 2701.30 2708.89  0.00
#>  k2_Normal 2 Normal        6 -1338.28 2688.56 2713.59 2698.40 2844.64 14.15
#>       k2_t 2      t        8 -1335.47 2686.95 2720.32 2700.07 2750.54  3.31
#>  k1_Normal 1 Normal        2 -1358.61 2721.22 2729.57 2724.50 2729.57  0.00
#>  convergence
#>            0
#>            0
#>            0
#>            0

ms_rcm(fit)
#> [1] 14.14633
```

## 5. Multi-Step Forecasting & Tail Risk

[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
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
#> 
#> ── Markov Switching Forecast (<ms_forecast>) ───────────────────────────────────
#> • Horizon: 5 steps | Equations: 1 | Regimes: 2
#> 
#> ── Forecast Summary ──
#> 
#>  h   Mean    Std     VaR      ES   q0.05   q0.5  q0.95
#>  1 0.7535 3.8628 -5.4471 -7.7923 -5.4471 0.8134 6.8674
#>  2 0.7128 3.9541 -5.6012 -8.2305 -5.6012 0.7949 6.8952
#>  3 0.6859 4.0130 -5.7070 -8.5133 -5.7070 0.7825 6.9138
#>  4 0.6681 4.0513 -5.7788 -8.6972 -5.7788 0.7742 6.9262
#>  5 0.6564 4.0764 -5.8270 -8.8173 -5.8270 0.7687 6.9344
#> 
#> ── Forecasted Regime Probabilities ──
#> 
#>         R1     R2
#> h=1 0.9700 0.0300
#> h=2 0.9586 0.0414
#> h=3 0.9511 0.0489
#> h=4 0.9462 0.0538
#> h=5 0.9429 0.0571
```

## 6. Simulating a Markov Switching Process

Use
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)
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
  [`vignette("estimation-and-forecasting")`](https://msperlin.github.io/markovswitch/articles/estimation-and-forecasting.md)
  and
  [`vignette("simulation-and-regimes")`](https://msperlin.github.io/markovswitch/articles/simulation-and-regimes.md)
- **Selection & specification tests**:
  [`vignette("diagnostics-and-selection")`](https://msperlin.github.io/markovswitch/articles/diagnostics-and-selection.md)
- **Real-time filtering, NAs & tail risk**:
  [`vignette("filtering-risk-and-visualization")`](https://msperlin.github.io/markovswitch/articles/filtering-risk-and-visualization.md)
- **GED, TVTP, constraints, multivariate & MS-VAR**:
  [`vignette("advanced-models")`](https://msperlin.github.io/markovswitch/articles/advanced-models.md)
- **Classic empirical studies**:
  [`vignette("literature-replications")`](https://msperlin.github.io/markovswitch/articles/literature-replications.md)
