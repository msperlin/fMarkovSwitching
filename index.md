# fMarkovSwitching

`fMarkovSwitching` provides maximum likelihood and EM estimation,
simulation, diagnostics, and forecasting for univariate, multivariate,
and autoregressive (MS-AR / MS-VAR) Markov switching regression models
in R.

Originally written by Marcelo Perlin as an R translation of the MATLAB
[`MS_Regress`](http://www.mathworks.com/matlabcentral/fileexchange/15789)
package, version 2.x modernizes the package with S7 classes, a formula
interface, pure-C Hamilton filtering, Kim smoothing, and Viterbi
decoding, unconstrained optimization, multi-step density/risk
forecasting, and `cli`-formatted diagnostics.

**Documentation & pkgdown site:**
<https://msperlin.github.io/fMarkovSwitching/>

## Installation

Install the development version from GitHub:

``` r

# Using pak (recommended)
pak::pak("msperlin/fMarkovSwitching")

# Or using remotes
remotes::install_github("msperlin/fMarkovSwitching")
```

## Quick Start

Fit a 2-regime Normal Markov switching model to monthly S&P 500
log-returns (`sp500_monthly`), sorting regimes by volatility so Regime 1
is the low-volatility (“bull”) state and Regime 2 is the high-volatility
(“bear”) state:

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

summary(fit)

# Plot observed returns with shaded high-volatility regime bands
ggplot2::autoplot(fit, type = "regimes", regime = 2)

# Standard R & tidyverse generics
coef(fit)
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
| **Estimate a model** | [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md) (formula), [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md) (matrix), [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md) (MS-AR / MS-VAR), [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md) (multivariate) |
| **Select \\k\\ & distribution** | [`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md) (AIC, BIC, HQIC, ICL grid) |
| **Inspect & visualize** | [`print()`](https://rdrr.io/r/base/print.html), [`summary()`](https://rdrr.io/r/base/summary.html), [`coef()`](https://rdrr.io/r/stats/coef.html), [`confint()`](https://rdrr.io/r/stats/confint.html), [`vcov()`](https://rdrr.io/r/stats/vcov.html), [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), [`residuals()`](https://rdrr.io/r/stats/residuals.html), [`plot()`](https://rdrr.io/r/graphics/plot.default.html), [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html), [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html), [`generics::glance()`](https://generics.r-lib.org/reference/glance.html), [`generics::augment()`](https://generics.r-lib.org/reference/augment.html) |
| **Diagnose & test** | [`ms_rcm()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_rcm.md) (regime sharpness), [`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md) (density calibration), [`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md) (autocorrelation/ARCH/Markov), [`ms_lr_test()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_lr_test.md) (bootstrap LR test), [`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md) |
| **Decode & filter** | [`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md) (most likely state sequence), [`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md) (out-of-sample filtering on frozen parameters) |
| **Forecast & score** | [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md) / [`predict()`](https://rdrr.io/r/stats/predict.html) (mean, volatility, quantiles, VaR, ES), [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md), [`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md) (LogS, CRPS, RMSE, MAE) |
| **Simulate** | [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md), [`ms_simulate_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate_mv.md) |

## Key Concepts for New Users

- **S7 objects (`@` vs. standard generics)**: Fitted objects
  (`MS_Model`, `MS_MV_Model`) are validated S7 classes. Use standard
  generics ([`coef()`](https://rdrr.io/r/stats/coef.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`generics::augment()`](https://generics.r-lib.org/reference/augment.html))
  for day-to-day work, and `@` (not `$`) to access raw slots directly
  (e.g., `fit@smoothProb`, `fit@filtProb`, `fit@Coeff$P`).
- **Four ways to look at regimes**:
  - `fit@predProb` (**predicted**): \\\Pr(S_t = j \mid
    \mathcal{I}\_{t-1})\\ — 1-step-ahead ex-ante probabilities (no
    look-ahead).
  - `fit@filtProb` (**filtered**): \\\Pr(S_t = j \mid \mathcal{I}\_t)\\
    — real-time probabilities using data up to time \\t\\.
  - `fit@smoothProb` (**smoothed**): \\\Pr(S_t = j \mid
    \mathcal{I}\_T)\\ — full-sample retrospective probabilities (best
    for historical regime dating).
  - `ms_viterbi(fit)` (**Viterbi**): globally most likely discrete state
    path \\S\_{1:T}^\*\\.
- **Label switching**: Regime numbering is arbitrary in mixture models
  (Regime 1 and Regime 2 can swap across runs). Pass
  `sort_regimes = "sigma"` (or `"indep_S"`, `"duration"`) to
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md),
  or call `ms_order_regimes(fit, by = "sigma")` afterward.
- **Transition matrix convention**: `fit@Coeff$P` is
  **column-stochastic**, meaning \\p\_{ij} = \Pr(S_t = i \mid S\_{t-1} =
  j)\\ is the probability of moving *from* column \\j\\ *to* row \\i\\,
  so each column sums to 1.

## Features

- **Modern S7 OOP & Tidy Ecosystem**: `MS_Model`, `MS_Simul`,
  `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul` S7 classes with
  property validation, standard R generics
  ([`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`dim()`](https://rdrr.io/r/base/dim.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)),
  and `generics` methods (`tidy()`, `glance()`, `augment()`).
- **Univariate, Multivariate & MS-VAR Models**: Fit univariate models
  with
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  /
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md),
  multivariate systems with full or diagonal regime covariance matrices
  via
  [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md),
  and Krolzig-style MS-AR / MS-VAR systems (`switching = "all"`,
  `"intercept"`, `"ar"`) via
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).
- **Flexible Distributions, TVTP, Constraints & Missing Data**: Supports
  `"Normal"`, `"t"`, and `"GED"` (Generalized Error Distribution)
  innovations, Time-Varying Transition Probabilities
  (`tvtp = ~ z1 + z2`), optional non-switching variance
  (`switching_sigma = FALSE`) and tail parameters
  (`switching_dist = FALSE`), fixed-parameter constraints
  (`const_coeff`), native `NA` handling in the Hamilton filter,
  selectable optimizers (`"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`,
  `"EM-BFGS"`), and Delta-method Hessian, OPG/BHHH, or Huber–White QML
  **sandwich** standard errors (`std_method = "hessian"`, `"opg"`,
  `"sandwich"`).
- **C Acceleration**: Numerically stable log-space Hamilton filter (with
  ergodic initialization, native `NA` propagation, and full \\t = 1
  \dots T\\ likelihood), backward Kim (1994) smoother, log-space
  **Viterbi decoder**
  ([`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md)),
  TVTP filter/smoother, univariate & MVN log-densities, and Markov state
  simulator implemented in pure C (`src/hamilton_filter.c`) with zero
  external build dependencies.
- **Model Selection & Diagnostics**: Automated model selection grids
  ([`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md))
  ranking `k = 1:K` and distributions by AIC, BIC, HQIC, and **ICL**
  (Integrated Completed Likelihood); Ang & Bekaert’s (2002) Regime
  Classification Measure
  ([`ms_rcm()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_rcm.md));
  parametric bootstrap Likelihood Ratio Test
  ([`ms_lr_test()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_lr_test.md));
  1-step-ahead **PIT density calibration**
  ([`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md));
  Hamilton (1996) & Ljung–Box **specification tests**
  ([`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md));
  regime ordering
  ([`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md));
  and optional parallel multi-start estimation (`n_starts`,
  `parallel = TRUE`).
- **Real-Time Filtering, Tail Risk & Out-of-Sample Scoring**:
  Out-of-sample filtering on frozen parameters via
  [`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md);
  1-step and *h*-step ahead conditional mean, Law-of-Total-Variance
  volatility/covariance, regime probabilities, **predictive mixture
  quantiles**, **Value-at-Risk (VaR)**, and **Expected Shortfall (ES)**
  via
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md);
  out-of-sample **Log Predictive Score & CRPS** via
  [`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md);
  and automatic `Date`/`ts`/`xts` time-index preservation with
  NBER-style recession/regime shading
  (`autoplot(fit, type = "regimes")`).

## Comparison with Other R Packages

| Feature | `fMarkovSwitching` | `MSwM` | `MSGARCH` | `depmixS4` | `NHMSAR` |
|----|:--:|:--:|:--:|:--:|:--:|
| General MS regression (switching & non-switching \\X\\) | **Yes** (formula & matrix) | Yes (`lm`/`glm`) | No (volatility focus) | Yes (GLM responses) | AR focus |
| Multivariate MS regression & MS-VAR | **Yes** (`ms_fit_mv`, `ms_var_fit`) | No | No (univariate) | Yes (independent/MVN) | Yes (MS-AR) |
| Error distributions | **Normal, Student-*t*, GED** | Normal, GLM | Normal, *t*, GED, skewed | GLM families | Normal |
| Time-varying transition probabilities (TVTP) | **Yes** (`tvtp = ~ z`) | No | No | Yes (`transition = ~ z`) | Yes (non-homog.) |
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
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
(or the indicator vector `S` in
[`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)),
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
website](https://msperlin.github.io/fMarkovSwitching/) or the package
vignettes:

- [`vignette("markov-switching-models", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/markov-switching-models.md)
  — Conceptual introduction: what Markov switching models are and where
  they are used
- [`vignette("introduction", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/introduction.md)
  — End-to-end getting started guide
- [`vignette("estimation-and-forecasting", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/estimation-and-forecasting.md)
  — Normal & Student-*t* estimation and forecasting
- [`vignette("simulation-and-regimes", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/simulation-and-regimes.md)
  — Simulating and recovering multi-regime processes
- [`vignette("diagnostics-and-selection", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/diagnostics-and-selection.md)
  — Model selection (`ms_select`), PIT, specification tests & Viterbi
- [`vignette("filtering-risk-and-visualization", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/filtering-risk-and-visualization.md)
  — Out-of-sample filtering, NAs, VaR/ES & regime shading
- [`vignette("advanced-models", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/advanced-models.md)
  — GED, constraints, TVTP, multivariate MS & MS-VAR
- [`vignette("literature-replications", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/literature-replications.md)
  — Six classic macro & finance replications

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
    [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
    /
    [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)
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
