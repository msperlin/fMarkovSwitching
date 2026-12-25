# markovswitch

`markovswitch` provides maximum likelihood and EM estimation,
simulation, diagnostics, and forecasting for univariate, multivariate,
and autoregressive (MS-AR / MS-VAR) Markov switching regression models
in R.

`markovswitch` is a modernized port and successor of
**`fMarkovSwitching`** (originally written by Marcelo Perlin as an R
translation of the MATLAB
[`MS_Regress`](https://www.mathworks.com/matlabcentral/fileexchange/15789)
package). It rebuilds the package from the ground up with a snake-case
`ms_*` API, S7 classes, a formula interface, pure-C Hamilton filtering
(including a sparse exact MSM-AR filter), Kim smoothing, and Viterbi
decoding, analytical gradients for univariate, skewed, and multivariate
models, unconstrained optimization, multi-step density/risk forecasting,
and `cli`-formatted diagnostics.

**Documentation & pkgdown site:**
<https://msperlin.github.io/markovswitch/>

## Installation

Install the development version from GitHub:

``` r

# Using pak (recommended)
pak::pak("msperlin/markovswitch")

# Or using remotes
remotes::install_github("msperlin/markovswitch")
```

## Quick Start

Fit a 2-regime Normal Markov switching model to monthly S&P 500
log-returns (`sp500_monthly`), sorting regimes by volatility so Regime 1
is the low-volatility (“bull”) state and Regime 2 is the high-volatility
(“bear”) state:

``` r

library(markovswitch)

data(sp500_monthly)

fit <- ms_fit(
  ret ~ 1,
  data = sp500_monthly,
  k = 2,
  dist = "Normal",
  sort_regimes = "sigma"
)

# Concise overview vs. detailed parameter & transition tables
print(fit)
summary(fit)

# Plot observed returns with shaded high-volatility regime bands
ggplot2::autoplot(fit, type = "regimes", regime = 2)

# Clean accessors & standard R / tidyverse generics
coef(fit)                 # flat named numeric vector
ms_params(fit)            # structured parameter list
ms_transition(fit)        # k x k column-stochastic transition matrix
ms_durations(fit)         # expected regime durations
head(ms_probs(fit))       # smoothed (or "filtered" / "predicted") probabilities
confint(fit)
AIC(fit)
generics::tidy(fit)

# 5-step-ahead forecast with predictive quantiles, 5% VaR, and Expected Shortfall
ms_forecast(
  fit,
  newdata = matrix(1, nrow = 5, ncol = 1),
  n_ahead = 5,
  quantiles = c(0.05, 0.50, 0.95),
  var_level = 0.05
)
```

## Formula Recipes (`ms_fit()`)

By default (`switching = NULL`), **all** terms in `formula` and the
error standard deviation (`switching_sigma = TRUE`) switch across
regimes. Use `switching`, `switching_sigma`, `dist`, and `tvtp` to
customize the model:

| Goal | Code |
|----|----|
| All coefficients + variance switch (default) | `ms_fit(y ~ x1 + x2, data = df, k = 2)` |
| Only intercept + variance switch (common slopes) | `ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)` |
| Only slope of `x1` + variance switch | `ms_fit(y ~ x1 + x2, data = df, switching = ~ x1 - 1, k = 2)` |
| Switching mean with constant variance (Hamilton 1989) | `ms_fit(y ~ 1, data = df, switching_sigma = FALSE, k = 2)` |
| Heavy-tailed Student-*t* or GED innovations | `ms_fit(y ~ 1, data = df, k = 2, dist = "t")` (or `"GED"`) |
| Time-varying transition probabilities (TVTP) | `ms_fit(y ~ 1, data = df, tvtp = ~ z1, k = 2)` |

## Which Function Should I Use?

| Task | Functions |
|----|----|
| **Estimate a model** | [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md) (formula), [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md) (MSI/MSM MS-AR & MS-VAR), [`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md) (multivariate) |
| **Select \\k\\ & distribution** | [`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md) (AIC, BIC, HQIC, ICL grid), [`anova()`](https://rdrr.io/r/stats/anova.html) (model comparison) |
| **Inspect & visualize** | [`print()`](https://rdrr.io/r/base/print.html), [`summary()`](https://rdrr.io/r/base/summary.html), [`coef()`](https://rdrr.io/r/stats/coef.html), [`confint()`](https://rdrr.io/r/stats/confint.html), [`vcov()`](https://rdrr.io/r/stats/vcov.html), [`sigma()`](https://rdrr.io/r/stats/sigma.html), [`formula()`](https://rdrr.io/r/stats/formula.html), [`terms()`](https://rdrr.io/r/stats/terms.html), [`update()`](https://rdrr.io/r/stats/update.html), [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), [`residuals()`](https://rdrr.io/r/stats/residuals.html), [`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md), [`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md), [`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md), [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html), [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html), [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html), [`generics::glance()`](https://generics.r-lib.org/reference/glance.html), [`generics::augment()`](https://generics.r-lib.org/reference/augment.html) |
| **Diagnose, test & stability** | [`ms_rcm()`](https://msperlin.github.io/markovswitch/reference/ms_rcm.md) (regime sharpness), [`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md) (density calibration), [`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md) (autocorrelation/ARCH/Markov), [`ms_lr_test()`](https://msperlin.github.io/markovswitch/reference/ms_lr_test.md) (bootstrap LR test), [`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md) (regime-wise & global mean-square stationarity), [`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md) |
| **Decode & filter** | [`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md) (most likely state sequence), [`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md) (out-of-sample filtering on frozen parameters) |
| **Forecast, IRF, FEVD & backtest** | [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md) / [`predict()`](https://rdrr.io/r/stats/predict.html) (univariate & multivariate mean, volatility, quantiles, VaR, ES), [`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md) (regime-dependent & generalized IRFs, Cholesky & Pesaran–Shin), [`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md) (forecast error variance decompositions), [`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md) (LogS, CRPS, RMSE, MAE), [`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md) (rolling/expanding VaR/ES & DM/AG tests) |
| **Simulate** | [`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md) (univariate & multivariate), [`simulate()`](https://rdrr.io/r/stats/simulate.html) (from fitted models) |

## Key Concepts for New Users

- **S7 objects (`@` vs. accessors & generics)**: Fitted objects
  (`MS_Model`, `MS_MV_Model`, inheriting from `MS_BaseModel`) are
  validated S7 classes. Use clean accessors
  ([`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
  [`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
  [`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
  [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md))
  and standard generics ([`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html) returning a flat named
  numeric vector, [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`generics::augment()`](https://generics.r-lib.org/reference/augment.html))
  for day-to-day work, or `@` (not `$`) to inspect raw slots directly.
- **Four ways to look at regimes**:
  - `ms_probs(fit, "predicted")` (**predicted**): \\\Pr(S_t = j \mid
    \mathcal{I}\_{t-1})\\ — 1-step-ahead ex-ante probabilities (no
    look-ahead).
  - `ms_probs(fit, "filtered")` (**filtered**): \\\Pr(S_t = j \mid
    \mathcal{I}\_t)\\ — real-time probabilities using data up to time
    \\t\\.
  - `ms_probs(fit, "smooth")` (**smoothed**): \\\Pr(S_t = j \mid
    \mathcal{I}\_T)\\ — full-sample retrospective probabilities (best
    for historical regime dating).
  - `ms_viterbi(fit)` (**Viterbi**): globally most likely discrete state
    path \\S\_{1:T}^\*\\.
- **Label switching**: Regime numbering is arbitrary in mixture models
  (Regime 1 and Regime 2 can swap across runs). Pass
  `sort_regimes = "sigma"` (or `"indep_S"`, `"duration"`) to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
  or call `ms_order_regimes(fit, by = "sigma")` afterward.
- **Transition matrix convention**: `ms_transition(fit)` (`fit@Coeff$P`)
  is **column-stochastic**, meaning \\p\_{ij} = \Pr(S_t = i \mid
  S\_{t-1} = j)\\ is the probability of moving *from* column \\j\\ *to*
  row \\i\\, so each column sums to 1.

## Features

- **Modern S7 OOP, Clean Accessors & Tidy Ecosystem**: `MS_BaseModel`,
  `MS_Model`, `MS_Simul`, `MS_Model_Summary`, `MS_MV_Model`, and
  `MS_MV_Simul` S7 classes with property validation, clean accessors
  ([`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
  [`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
  [`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
  [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)),
  standard R generics ([`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`dim()`](https://rdrr.io/r/base/dim.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  for models, forecasts, PITs, filters, IRFs, FEVDs, backtests, and
  selection grids), and `generics` methods (`tidy()`, `glance()`,
  `augment()`).
- **Univariate, Multivariate, Sparse Exact MSM-AR & MS-VAR Models**: Fit
  univariate models with
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md),
  multivariate Normal or Student-*t* systems with full/diagonal regime
  covariances and TVTP via
  [`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
  Krolzig-style MSI/MSA MS-AR & MS-VAR systems and **sparse-C exact
  Hamilton (1989) MSM(\\k\\)-AR(\\p\\)** models via
  `ms_var_fit(..., type = "MSM")`, regime-wise and global mean-square
  stationarity checks via
  [`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md),
  and **regime-dependent & generalized IRFs
  ([`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md))
  and FEVDs
  ([`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md))**
  with Cholesky and Pesaran–Shin generalized identification.
- **Flexible Distributions, Analytical Gradients, TVTP, Constraints &
  Missing Data**: Supports `"Normal"`, `"t"`, `"GED"`, and mean-zero
  Fernández–Steel skewed innovations (`"sNormal"`, `"st"`, `"sGED"`),
  Time-Varying Transition Probabilities (`tvtp = ~ z1 + z2`) for both
  univariate and multivariate models, optional non-switching variance
  (`switching_sigma = FALSE`) and tail parameters
  (`switching_dist = FALSE`), fixed-parameter constraints
  (`const_coeff`), native `NA` handling in the Hamilton filter, **exact
  analytical gradients via Fisher’s identity** for univariate, skewed,
  and multivariate (`Normal` & `t`) models, selectable optimizers
  (`"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`, `"EM-BFGS"`), and
  Delta-method Hessian, OPG/BHHH, or Huber–White QML **sandwich**
  standard errors.
- **C Acceleration**: Numerically stable log-space Hamilton filter
  (dense and sparse \\O(k^{p+2})\\ MSM-AR), backward Kim (1994)
  smoother, log-space **Viterbi decoder**
  ([`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md)),
  TVTP filter/smoother, univariate (symmetric & skewed), MVN, and MV
  Student-*t* log-densities, and Markov state simulator implemented in
  pure C (`src/hamilton_filter.c`) with zero external build
  dependencies.
- **Model Selection & Diagnostics**: Automated model selection grids
  ([`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md))
  ranking `k = 1:K` and distributions by AIC, BIC, HQIC, and **ICL**
  (Integrated Completed Likelihood); Ang & Bekaert’s (2002) Regime
  Classification Measure
  ([`ms_rcm()`](https://msperlin.github.io/markovswitch/reference/ms_rcm.md));
  parametric bootstrap Likelihood Ratio Test
  ([`ms_lr_test()`](https://msperlin.github.io/markovswitch/reference/ms_lr_test.md));
  1-step-ahead **PIT density calibration**
  ([`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md));
  Hamilton (1996) & Ljung–Box **specification tests**
  ([`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md));
  regime ordering
  ([`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md));
  and optional parallel multi-start estimation (`n_starts`,
  `parallel = TRUE`).
- **Real-Time Filtering, Tail Risk & Out-of-Sample Backtesting**:
  Out-of-sample filtering on frozen parameters via
  [`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md);
  1-step and *h*-step ahead conditional mean, Law-of-Total-Variance
  volatility/covariance, regime probabilities, **predictive mixture
  quantiles**, **Value-at-Risk (VaR)**, and **Expected Shortfall (ES)**
  via
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md);
  out-of-sample **Log Predictive Score & CRPS** via
  [`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md);
  rolling/expanding-window backtesting with Kupiec, Christoffersen,
  Diebold–Mariano & Amisano–Giacomini tests via
  [`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md);
  and automatic `Date`/`ts`/`xts` time-index preservation with
  NBER-style recession/regime shading
  (`autoplot(fit, type = "regimes")`).

## Speed Benchmarks

All likelihood filtering, smoothing, Viterbi decoding, and density
evaluations run in pure C (`src/hamilton_filter.c`), paired with exact
analytical gradients via Fisher’s identity for `BFGS` and `nlminb`.
Measured on an AMD Ryzen 3 5400U (Linux, R 4.6.2, GCC 16.2):

### 1. Hamilton Filter: Pure C vs. Pure R Loop

| Sample Size (\\T\\) | Regimes (\\k\\) | Pure C (`markovswitch`) | Pure R Loop | Speedup |
|---:|---:|---:|---:|---:|
| 500 | 2 | **0.04 ms** | 4.50 ms | **113x** |
| 500 | 3 | **0.05 ms** | 3.70 ms | **82x** |
| 2,000 | 2 | **0.15 ms** | 14.50 ms | **97x** |
| 2,000 | 3 | **0.20 ms** | 14.80 ms | **74x** |
| 10,000 | 2 | **0.70 ms** | 73.00 ms | **104x** |
| 10,000 | 3 | **0.95 ms** | 74.67 ms | **79x** |
| 50,000 | 2 | **3.95 ms** | 368.00 ms | **93x** |
| 50,000 | 3 | **5.20 ms** | 368.00 ms | **71x** |

### 2. End-to-End MLE Estimation (`ms_fit`, Normal)

Includes parameter optimization, Kim smoothing, and Delta-method
standard errors (median elapsed time over 3 runs):

| Sample Size (\\T\\) | Regimes (\\k\\) | `optimizer = "EM"` | `optimizer = "EM-BFGS"` | `optimizer = "BFGS"` (analytic grad) |
|---:|---:|---:|---:|---:|
| 500 | 2 | **22 ms** | 24 ms | 23 ms |
| 500 | 3 | **35 ms** | 73 ms | 41 ms |
| 2,000 | 2 | **29 ms** | 47 ms | 44 ms |
| 2,000 | 3 | **64 ms** | 113 ms | 107 ms |
| 10,000 | 2 | **137 ms** | 174 ms | 183 ms |
| 10,000 | 3 | **282 ms** | 461 ms | 397 ms |

Specialized models on bundled empirical datasets: - **Hamilton (1989)
exact `MSM(2)-AR(4)`** (`gnp_hamilton`, \\T = 131\\, \\2^5 = 32\\
expanded states, sparse C filter): **~331 ms** - **Bivariate `MS-VAR(1)`
with full regime covariance** (`us_macro`, \\T = 176\\, \\k = 2\\,
analytical MV gradients): **~63 ms**

### 3. Head-to-Head Comparison Against Other CRAN Packages (Univariate)

Fitting the same \\k\\-regime Normal switching mean-and-variance model
(\\y_t = \mu\_{S_t} + \sigma\_{S_t}\varepsilon_t\\, \\k \in \\2, 3,
4\\\\) on identical simulated series (median elapsed time over 3 runs;
single run for `MSwM`/`MSGARCH` at \\T = 10{,}000, k \ge 3\\):

| Regimes (\\k\\) | Sample Size (\\T\\) | `markovswitch` (`EM`) | `markovswitch` (`BFGS`) | `depmixS4` (1.5-4) | `MSwM` (1.5) | `MSGARCH` (2.51)\* | Speedup vs. `depmixS4` | Speedup vs. `MSwM` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 500 | **14 ms** | **19 ms** | 468 ms | 1,418 ms | 410 ms | **33x** / **25x** | **101x** / **75x** |
| 2 | 2,000 | **49 ms** | **38 ms** | 689 ms | 4,939 ms | 1,068 ms | **14x** / **18x** | **101x** / **130x** |
| 2 | 10,000 | **73 ms** | **223 ms** | 4,570 ms | —‡ | 6,441 ms | **63x** / **20x** | — |
| 3 | 500 | **26 ms** | **62 ms** | 526 ms | 1,856 ms | 1,880 ms | **20x** / **8x** | **71x** / **30x** |
| 3 | 2,000 | **42 ms** | **109 ms** | 1,301 ms | 6,782 ms | 4,263 ms | **31x** / **12x** | **161x** / **62x** |
| 3 | 10,000 | **184 ms** | **361 ms** | 5,934 ms | 37,616 ms | 15,386 ms | **32x** / **16x** | **204x** / **104x** |
| 4 | 500 | **54 ms** | **74 ms** | 705 ms | 2,811 ms | —† | **13x** / **10x** | **52x** / **38x** |
| 4 | 2,000 | **140 ms** | **191 ms** | 1,699 ms | 10,483 ms | —† | **12x** / **9x** | **75x** / **55x** |
| 4 | 10,000 | **500 ms** | **1,254 ms** | 8,238 ms | 54,429 ms | 40,967 ms | **16x** / **7x** | **109x** / **43x** |

> **Fairness & Model-Equivalence Note**: `markovswitch`, `depmixS4`, and
> `MSwM` all estimate the **exact same** \\k\\-regime Normal switching
> mean-and-variance model (\\y_t = \mu\_{S_t} +
> \sigma\_{S_t}\varepsilon_t\\) using each package’s default convergence
> settings on a single CPU thread (`parallelization = FALSE` for
> `MSwM`), and converge to the same maximized log-likelihood (modulo a
> ~0.5 difference at \\t = 1\\ because `markovswitch` uses ergodic
> initial probabilities by default whereas `depmixS4` estimates
> \\\pi_0\\ freely). Both `markovswitch` and `MSwM` compute Hessian
> standard errors inside the timed call, whereas `depmixS4::fit()` does
> not compute standard errors by default.
>
> *\*`MSGARCH` is **not** an apples-to-apples equivalent model: it
> estimates a zero-mean \\k\\-regime Normal `sGARCH(1,1)` model
> (`CreateSpec` + `FitML`) rather than a switching mean regression, and
> is included solely as a rough reference point for a compiled C++
> (`Rcpp`) package. †`MSGARCH::FitML()` threw an optimizer convergence
> error for \\k = 4\\ at \\T = 500\\ and \\T = 2{,}000\\.
> ‡`MSwM::msmFit()` threw a singular Hessian error
> (`solve.default(res$Hessian)`) at \\k = 2, T = 10{,}000\\.*

### 4. Head-to-Head Comparison: Multivariate Markov Switching (`ms_fit_mv`)

Fitting a \\p\\-equation, \\k\\-regime Multivariate Normal Markov
switching model (\\\mathbf{y}\_t = \boldsymbol{\mu}\_{S_t} +
\boldsymbol{\varepsilon}\_t\\, \\\boldsymbol{\varepsilon}\_t \sim
\mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma}\_{S_t})\\) across \\p \in
\\2, 3\\\\, \\k \in \\2, 3\\\\, and \\T \in \\500, 2{,}000, 10{,}000\\\\
(median elapsed time over 3 runs; single run for `depmixS4` at \\T =
10{,}000, k = 3\\):

| Eqs (\\p\\) | Regimes (\\k\\) | Sample Size (\\T\\) | `markovswitch` EM (`diag`) | `markovswitch` BFGS (`diag`) | `depmixS4` 1.5-4 (`diag`) | Speedup vs. `depmixS4` | `markovswitch` EM (`full`) | `markovswitch` BFGS (`full`) | `mhsmm` 0.5.0 (`full`)\* |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 500 | **18 ms** | 54 ms | 31 ms | **1.7x** | **22 ms** | 70 ms | 7 ms |
| 2 | 2 | 2,000 | **28 ms** | 112 ms | 93 ms | **3.3x** | **33 ms** | 136 ms | 144 ms |
| 2 | 2 | 10,000 | **87 ms** | 378 ms | 429 ms | **4.9x** | **98 ms** | 473 ms | 86 ms |
| 2 | 3 | 500 | **40 ms** | 486 ms | 100 ms | **2.5x** | **47 ms** | 135 ms | 20 ms |
| 2 | 3 | 2,000 | **61 ms** | 165 ms | 305 ms | **5.0x** | **74 ms** | 193 ms | 51 ms |
| 2 | 3 | 10,000 | **238 ms** | 619 ms | 1,731 ms | **7.3x** | **240 ms** | 976 ms | 271 ms |
| 3 | 2 | 500 | **26 ms** | 85 ms | 34 ms | **1.3x** | **35 ms** | 85 ms | 7 ms |
| 3 | 2 | 2,000 | **41 ms** | 183 ms | 91 ms | **2.2x** | **55 ms** | 163 ms | 18 ms |
| 3 | 2 | 10,000 | **134 ms** | 593 ms | 446 ms | **3.3x** | **188 ms** | 599 ms | 76 ms |
| 3 | 3 | 500 | **64 ms** | 128 ms | 119 ms | **1.9x** | **74 ms** | 176 ms | 58 ms |
| 3 | 3 | 2,000 | **100 ms** | 265 ms | 245 ms | **2.5x** | **130 ms** | 346 ms | 67 ms |
| 3 | 3 | 10,000 | **359 ms** | 924 ms | 1,486 ms | **4.1x** | **438 ms** | 1,627 ms | 239 ms |

> **Multivariate Fairness Note**: `depmixS4` estimates independent
> per-equation Gaussian emissions (equivalent to `diag_cov = TRUE`),
> whereas `mhsmm::hmmfit(..., mstep = mstep.mvnorm)` estimates a
> full-covariance Multivariate Normal HMM (equivalent to
> `diag_cov = FALSE`). Both `markovswitch` EM and BFGS compute
> Delta-method Hessian standard errors and automatic initialization
> *inside* the timed call, whereas neither `depmixS4::fit()` nor
> `mhsmm::hmmfit()` computes standard errors and `mhsmm`\* requires
> pre-computed starting values (`kmeans` excluded from its timing) and
> does not support regression covariates, MS-VAR lags, TVTP, or
> Multivariate Student-*t*. See `tools/benchmarks.R` for the complete
> reproducible script.

Reproducible benchmark code

``` r

library(markovswitch)
library(MSwM)
library(depmixS4)
library(MSGARCH)

for (k in c(2L, 3L, 4L)) {
  for (T_len in c(500L, 2000L, 10000L)) {
    set.seed(42 + k)
    P <- matrix((1 - 0.92) / (k - 1), k, k); diag(P) <- 0.92
    coeff <- list(
      P = P, S = c(1),
      nS_param = matrix(numeric(0), 0, 1),
      S_param = matrix(seq(-2.0, 2.0, length.out = k), 1, k),
      sigma = matrix(seq(0.4, 1.6, length.out = k), 1, k)
    )
    sim <- ms_simulate(nr = T_len, coeff = coeff, k = k, dist = "Normal")
    df <- data.frame(y = as.numeric(sim@dep))
    lm0 <- lm(y ~ 1, data = df)

    t_em   <- system.time(ms_fit(y ~ 1, data = df, k = k, optimizer = "EM"))[["elapsed"]] * 1000
    t_bfgs <- system.time(ms_fit(y ~ 1, data = df, k = k, optimizer = "BFGS"))[["elapsed"]] * 1000
    t_dep  <- system.time(depmixS4::fit(depmixS4::depmix(y ~ 1, data = df, nstates = k), verbose = FALSE))[["elapsed"]] * 1000
    t_mswm <- system.time(MSwM::msmFit(lm0, k = k, sw = c(TRUE, TRUE), control = list(parallelization = FALSE)))[["elapsed"]] * 1000

    spec_g <- MSGARCH::CreateSpec(
      variance.spec = list(model = "sGARCH"),
      distribution.spec = list(distribution = "norm"),
      switch.spec = list(K = k)
    )
    t_msg <- tryCatch(
      system.time(MSGARCH::FitML(spec = spec_g, data = df$y))[["elapsed"]] * 1000,
      error = function(e) NA_real_
    )

    cat(sprintf("k=%d, T=%5d | markovswitch(EM): %5.0f ms | markovswitch(BFGS): %5.0f ms | depmixS4: %5.0f ms | MSwM: %6.0f ms | MSGARCH: %6.0f ms\n",
                k, T_len, t_em, t_bfgs, t_dep, t_mswm, t_msg))
  }
}
```

## Comparison with Other R Packages

| Feature | `markovswitch` | `MSwM` | `MSGARCH` | `depmixS4` | `NHMSAR` |
|----|:--:|:--:|:--:|:--:|:--:|
| General MS regression (switching & non-switching \\X\\) | **Yes** (formula & matrix) | Yes (`lm`/`glm`) | No (volatility focus) | Yes (GLM responses) | AR focus |
| Multivariate MS regression & MS-VAR | **Yes** (`ms_fit_mv`, `ms_var_fit`, `ms_irf`) | No | No (univariate) | Yes (independent/MVN) | Yes (MS-AR) |
| Exact Hamilton (1989) MSM(\\k\\)-AR(\\p\\) | **Yes** (`type = "MSM"`) | No | No | No | No |
| Error distributions | **Normal, *t*, GED + skewed (`sNormal`, `st`, `sGED`), MV-*t*** | Normal, GLM | Normal, *t*, GED, skewed | GLM families | Normal |
| Time-varying transition probabilities (TVTP) | **Yes** (univariate & multivariate) | No | No | Yes (`transition = ~ z`) | Yes (non-homog.) |
| Regime-dependent & generalized IRFs | **Yes** (`ms_irf`) | No | No | No | No |
| Rolling/expanding VaR/ES backtesting & DM/AG tests | **Yes** (`ms_backtest`) | No | Backtest | No | No |
| Analytical gradients (Fisher’s identity) | **Yes** (C + exact ergodic adj.) | No | No | Yes (EM) | No |
| Native missing-data (`NA`) handling in filter | **Yes** (C Hamilton filter) | No | No | Yes | No |
| Out-of-sample real-time filtering (`ms_filter`) | **Yes** (frozen params) | No | Yes (`State()`) | Partial | No |
| Viterbi global state decoding (`ms_viterbi`) | **Yes** (C) | No | Yes | Yes | No |
| Quantile, VaR, ES & density scoring (LogS / CRPS) | **Yes** (`ms_forecast`, `ms_score`) | No | Yes (VaR/ES) | No | No |
| Model selection grid with ICL (`ms_select`) | **Yes** (AIC/BIC/HQIC/ICL) | Manual | Manual | Manual | Manual |
| Diagnostics (RCM, Bootstrap LR, PIT, Hamilton LM) | **Yes** | Residual plots | PIT / Backtest | LogLik / AIC / BIC | Basic |
| Standard errors (Hessian, OPG, QML Sandwich, `confint`) | **Yes** (all 3 + Delta method) | Hessian | Hessian / MCMC | Hessian / finite-diff | Hessian |
| Compiled backend (zero external C++ deps) | **Pure C** | Pure R | C++ (`Rcpp`) | Pure R / C | Pure R / C |
| Modern S7 classes, `tidy`/`glance`/`augment`, `autoplot` | **Yes** (incl. regime shading) | S4 | S3 | S4 | S3 |

## Model Specification

### The Mean Equation

The package supports general Markov switching regressions. Any observed
explanatory variables—including intercepts, autoregressive lags, or
exogenous covariates—can be supplied without modifying package code.

The central control for switching effects is the `switching` formula in
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
(or the indicator vector `S` in
[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md)
/
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)),
whose entries are `1` for regime-switching coefficients and `0` for
non-switching coefficients.

For example, with two explanatory variables \\(x\_{1,t}, x\_{2,t})\\:

- **All coefficients switching** (`S = c(1, 1)`):

  \\y_t = \beta\_{1, S_t} x\_{1,t} + \beta\_{2, S_t} x\_{2,t} +
  \sigma\_{S_t} \varepsilon_t\\

- **Only the second coefficient switching** (`S = c(0, 1)`):

  \\y_t = \beta\_{1} x\_{1,t} + \beta\_{2, S_t} x\_{2,t} + \sigma\_{S_t}
  \varepsilon_t\\

- **Only the first coefficient switching** (`S = c(1, 0)`):

  \\y_t = \beta\_{1, S_t} x\_{1,t} + \beta\_{2} x\_{2,t} + \sigma\_{S_t}
  \varepsilon_t\\

where: - \\S_t \in \\1, \dots, k\\\\ is the unobserved regime at time
\\t\\, - \\\sigma\_{S_t}\\ is the regime-dependent error scale /
standard deviation (which switches across regimes by default, or can be
held constant via `switching_sigma = FALSE`), - \\\beta\_{i, S_t}\\ is
the coefficient on explanatory variable \\i\\ in regime \\S_t\\, -
\\\varepsilon_t\\ is a zero-mean innovation following a Normal
(`"Normal"`), Student-*t* (`"t"`, with scale \\\sigma\_{S_t}\\ and
degrees of freedom \\v\_{S_t}\\), or Generalized Error Distribution
(`"GED"`, with scale \\\sigma\_{S_t}\\ and shape \\K\_{S_t}\\).

### Transition Matrix & Expected Regime Durations

Regime transitions are governed by the \\k \times k\\ column-stochastic
transition matrix:

\\P = \begin{bmatrix} p\_{11} & p\_{12} & \cdots & p\_{1k} \\ p\_{21} &
p\_{22} & \cdots & p\_{2k} \\ \vdots & \vdots & \ddots & \vdots \\
p\_{k1} & p\_{k2} & \cdots & p\_{kk} \end{bmatrix}\\

where \\p\_{ij} = \Pr(S_t = i \mid S\_{t-1} = j)\\ is the probability of
switching **from** regime \\j\\ (column \\j\\) **to** regime \\i\\ (row
\\i\\), so each column sums to 1.

Because each column sums to 1, only \\k(k - 1)\\ free transition
probabilities are estimated directly; the last row is determined by
\\p\_{kj} = 1 - \sum\_{i=1}^{k-1} p\_{ij}\\. Standard errors for all
entries of \\P\\ (including the last row) are computed via the Delta
method from the unconstrained parameter covariance matrix.

The expected duration of regime \\i\\ is:

\\E\[D_i\] = \frac{1}{1 - p\_{ii}}\\

## Vignettes & Guides

For fuller walkthroughs, see the [package
website](https://msperlin.github.io/markovswitch/) or the package
vignettes:

- [`vignette("markov-switching-models", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/markov-switching-models.md)
  — Conceptual introduction: what Markov switching models are and where
  they are used
- [`vignette("introduction", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/introduction.md)
  — End-to-end getting started guide
- [`vignette("estimation-and-forecasting", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/estimation-and-forecasting.md)
  — Normal & Student-*t* estimation and forecasting
- [`vignette("simulation-and-regimes", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/simulation-and-regimes.md)
  — Simulating and recovering multi-regime processes
- [`vignette("diagnostics-and-selection", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/diagnostics-and-selection.md)
  — Model selection (`ms_select`), PIT, specification tests & Viterbi
- [`vignette("filtering-risk-and-visualization", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/filtering-risk-and-visualization.md)
  — Out-of-sample filtering, NAs, VaR/ES & regime shading
- [`vignette("advanced-models", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/advanced-models.md)
  — GED, constraints, TVTP, multivariate MS & MS-VAR
- [`vignette("literature-replications", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/literature-replications.md)
  — Six classic macro & finance replications
- [`vignette("benchmarks", package = "markovswitch")`](https://msperlin.github.io/markovswitch/articles/benchmarks.md)
  — Computational performance & cross-package speed benchmarks

## Practical Advice for Your Own Data

If numerical optimization has difficulty converging on your dataset:

1.  **Center and scale your series**: Demeaning or rescaling the
    dependent and explanatory series so they behave around zero improves
    optimizer conditioning.
2.  **Keep models parsimonious**: Avoid starting with large numbers of
    regimes (\\k \> 3\\) and many predictors simultaneously. Parameter
    count grows rapidly with \\k\\ and the number of regressors, which
    increases the risk of converging to a local maximum.
3.  **Use EM warm-starts and multi-start optimization**: Markov
    switching log-likelihoods are often multimodal. Pass
    `optimizer = "EM-BFGS"` and `n_starts = 5` (or higher) to
    [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
    to run multiple perturbed starting points and retain the highest
    log-likelihood solution.

## References

- Alexander, C. (2008). *Market Risk Analysis: Practical Financial
  Econometrics*. Wiley.
- Hamilton, J. D. (1994). *Time Series Analysis*. Princeton University
  Press.
- Hamilton, J. D. (2005). Regime Switching Models. In *Palgrave
  Dictionary of Economics*.
- Kim, C. J., & Nelson, C. R. (1999). *State-Space Models with Regime
  Switching: Classical and Gibbs-Sampling Approaches with Applications*.
  MIT Press.
