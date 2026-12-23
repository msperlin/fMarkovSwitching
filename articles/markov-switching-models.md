# Introduction to Markov Switching Models

## What Is a Markov Switching Model?

Standard time-series and regression models assume that the relationship
between variables—and the level of noise around it—stays constant over
time. In real economic and financial data, that assumption frequently
breaks down:

- **Economies** alternate between periods of steady expansion and sharp
  recession.
- **Stock markets** shift between calm “bull” periods (positive average
  return, low volatility) and turbulent “bear” or crisis periods
  (negative average return, high volatility).
- **Monetary policy, inflation, and exchange rates** can behave very
  differently depending on the prevailing macroeconomic environment.

A **Markov switching model** (also called a **regime-switching model**,
pioneered in econometrics by Hamilton, 1989) captures this behavior by
allowing the parameters of a regression or time-series model to jump
between a finite number of hidden states—called **regimes**—denoted
\\S_t \in \\1, 2, \dots, k\\\\.

Crucially, we do **not** observe \\S_t\\ directly in the data. Instead,
the model infers the probability of being in each regime at every point
in time directly from the data.

## Seeing Regimes in Real Data

Before looking at any equations, consider monthly S&P 500 returns from
1950 to 1989 (bundled in `fMarkovSwitching` as `sp500_monthly`). A
simple 2-regime model separates the series into a calm regime and a
high-volatility regime automatically:

``` r

library(fMarkovSwitching)

data(sp500_monthly)

fit <- ms_fit(
  ret ~ 1,
  data = sp500_monthly,
  k = 2,
  dist = "Normal",
  sort_regimes = "sigma"
)

# Estimated regime means, volatilities, and expected durations (in months)
data.frame(
  regime = c("Regime 1 (Calm)", "Regime 2 (Turbulent)"),
  mean_return = round(as.numeric(fit@Coeff$indep_S), 3),
  volatility = round(as.numeric(fit@Coeff$sigma), 3),
  expected_duration_months = round(fit@stateDur, 1)
)
#>                 regime mean_return volatility expected_duration_months
#> 1      Regime 1 (Calm)       0.861      3.608                     46.4
#> 2 Regime 2 (Turbulent)      -2.728      7.994                      3.1

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::autoplot(fit, type = "regimes", regime = 2, threshold = 0.5)
} else {
  plot(fit)
}
```

![](markov-switching-models_files/figure-html/visual-example-1.png)

The shaded bands highlight periods where the model estimates a greater
than 50% probability of being in the high-volatility regime—capturing
historical market turbulence such as the 1973–1974 oil shock, the early
1980s recessions, and the October 1987 crash—without ever being told
those dates in advance.

## The Two Building Blocks

A Markov switching model combines two simple ideas:

### 1. A Regime-Dependent Model

Conditional on being in regime \\S_t = j\\, the observed variable
\\y_t\\ follows a regression with regime-specific parameters:

\\y_t = x\_{1,t}' \beta + x\_{2,t}' \delta\_{S_t} + \sigma\_{S_t}
\varepsilon_t\\

- **Non-switching coefficients** (\\\beta\\): effects that stay constant
  across all regimes.
- **Switching coefficients** (\\\delta\_{S_t}\\): intercepts, slopes, or
  autoregressive lags that change when the regime changes.
- **Switching volatility** (\\\sigma\_{S_t}\\): the error standard
  deviation can also differ across regimes (or be held constant if you
  only want the mean to switch).
- **Flexible innovations** (\\\varepsilon_t\\): errors can follow a
  Normal, heavy-tailed Student-*t*, or Generalized Error Distribution
  (GED).

### 2. A Markov Chain for Regime Transitions

How does the economy or market move from one regime to another? In a
first-order **Markov chain**, the probability of being in regime \\i\\
today depends only on which regime \\j\\ prevailed yesterday:

\\p\_{ij} = \Pr(S_t = i \mid S\_{t-1} = j)\\

These probabilities are collected in the \\k \times k\\ transition
matrix \\P\\ (in `fMarkovSwitching`, each **column** sums to 1):

``` r

round(fit@Coeff$P, 3)
#>       [,1]  [,2]
#> [1,] 0.978 0.318
#> [2,] 0.022 0.682
```

- The diagonal entries \\p\_{11}\\ and \\p\_{22}\\ measure
  **persistence** (how likely the system is to stay in the same regime
  next period).

- The **expected duration** of regime \\i\\ follows directly from its
  persistence:

  \\E\[D_i\] = \frac{1}{1 - p\_{ii}}\\

  For example, \\p\_{11} = 0.95\\ implies an average stay of \\1 / (1 -
  0.95) = 20\\ periods before switching.

In an extension called **Time-Varying Transition Probabilities (TVTP)**,
the transition probabilities themselves can depend on leading indicators
(such as yield-curve slopes or credit spreads).

## How Are Hidden Regimes Inferred?

Because \\S_t\\ is unobserved, estimation relies on three classic
algorithms (all implemented in C inside `fMarkovSwitching`):

1.  **Hamilton Filter (`fit@filtProb`)**: Walks forward through time,
    updating regime probabilities at each date \\t\\ using only data
    available up to \\t\\. This is ideal for **real-time monitoring**
    and evaluating the log-likelihood.
2.  **Kim Smoother (`fit@smoothProb`)**: Walks backward from the end of
    the sample to refine probabilities using the **entire** dataset.
    This is ideal for **historical analysis** (e.g., dating past
    recessions).
3.  **Viterbi Decoding
    ([`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md))**:
    Finds the single globally most likely sequence of discrete states
    \\S_1^\*, \dots, S_T^\*\\.

## Where Are Markov Switching Models Used?

Markov switching models are widely used across economics, finance, and
applied time-series analysis whenever a system alternates repeatedly
between distinct environments:

### Macroeconomics & Business Cycles

- **Recession dating & GDP growth**: Hamilton’s (1989) landmark paper
  modeled US GNP growth as switching between expansion and contraction
  regimes, closely matching official NBER recession dates.
- **Structural volatility shifts**: Kim & Nelson (1999) used regime
  switching to identify the “Great Moderation”—a sharp drop in US output
  volatility in the mid-1980s.
- **Co-movement of macro indicators**: Multivariate MS-VAR models
  (Krolzig,
  1997. track joint business-cycle regimes across GDP, unemployment, and
        industrial production simultaneously.

### Financial Markets & Asset Allocation

- **Bull and bear markets**: Modeling equity returns with switching mean
  and volatility (Turner, Startz & Nelson, 1989; Schaller & van Norden,
  1997).
- **Crisis correlations & portfolio allocation**: Ang & Bekaert (2002)
  showed that international equity correlations jump during
  high-volatility bear regimes—precisely when diversification is needed
  most—making regime-aware asset allocation valuable.
- **Factor & beta instability**: Allowing CAPM or multi-factor betas to
  shift between calm and stressed market states.

### Risk Management & Forecasting

- **Tail risk (VaR and Expected Shortfall)**: Even if each regime is
  conditionally Normal, a mixture of low- and high-volatility regimes
  naturally produces **fat tails, skewness, and volatility clustering**.
  Forecasting with the predictive mixture gives more realistic
  Value-at-Risk and Expected Shortfall estimates than single-regime
  models.

### Exchange Rates & Monetary Policy

- **Long swings in currencies**: Engel & Hamilton (1990) modeled major
  exchange rates as switching between persistent appreciation and
  depreciation regimes.
- **Policy regimes**: Studying shifts between hawkish and dovish
  central-bank interest-rate rules or high- vs. low-inflation eras.

### Energy, Commodities & Other Domains

- **Electricity & commodity prices**: Power prices frequently jump
  between normal base-load regimes and brief, extreme spike regimes
  during supply shortages or weather shocks.
- **Credit & macro-prudential monitoring**: Tracking transitions between
  low-default and high-default credit cycles, often with TVTP
  covariates.

## When Should You Use a Markov Switching Model?

| Situation | Recommended Approach |
|----|----|
| Parameters are stable and volatility is constant | Standard linear regression ([`lm()`](https://rdrr.io/r/stats/lm.html)) or ARIMA |
| Volatility evolves smoothly every period without discrete jumps | GARCH / stochastic volatility models |
| A single permanent break occurred at one unknown date | Structural break tests (e.g., Bai–Perron) |
| The system **repeatedly** alternates between 2–4 distinct states (mean, slopes, and/or volatility) | **Markov switching model (`fMarkovSwitching`)** |

### Practical Things to Keep in Mind

- **Keep \\k\\ small**: In most applications, \\k = 2\\ or \\k = 3\\
  regimes have clear economic meaning and estimate reliably. Use
  [`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md)
  to compare \\k = 1\\ (no switching) against \\k = 2, 3\\ via AIC, BIC,
  and ICL.
- **Multiple local optima**: Because regimes are hidden, the
  log-likelihood can have multiple peaks. Using `optimizer = "EM-BFGS"`
  and `n_starts = 5` helps find the global maximum.
- **Label switching**: Regime labels are arbitrary (calling the calm
  state “Regime 1” vs. “Regime 2” gives the exact same likelihood). Use
  `sort_regimes = "sigma"` or
  [`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md)
  for consistent labeling.

## Next Steps

Now that you know what Markov switching models are and where they shine,
head to the hands-on walkthroughs:

- **Package quick start**:
  [`vignette("introduction", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/introduction.md)
- **Normal & Student-*t* estimation and forecasting**:
  [`vignette("estimation-and-forecasting", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/estimation-and-forecasting.md)
- **Model selection & diagnostics**:
  [`vignette("diagnostics-and-selection", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/diagnostics-and-selection.md)
- **Classic empirical replications (Hamilton 1989, Engel & Hamilton
  1990, Krolzig 1997, Ang & Bekaert 2002)**:
  [`vignette("literature-replications", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/literature-replications.md)
