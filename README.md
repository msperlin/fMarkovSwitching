# fMarkovSwitching

`fMarkovSwitching` provides maximum likelihood and EM estimation, simulation, diagnostics, and forecasting for univariate, multivariate, and autoregressive (MS-AR / MS-VAR) Markov switching regression models in R.

Originally written by Marcelo Perlin as an R translation of the MATLAB [`MS_Regress`](http://www.mathworks.com/matlabcentral/fileexchange/15789) package, version 2.0.0 modernizes the package with S7 classes, a formula interface, C-accelerated Hamilton filtering and Kim smoothing, unconstrained optimization, multi-step forecasting, and `cli`-formatted diagnostics.

**Documentation & pkgdown site:** <https://msperlin.github.io/fMarkovSwitching/>

## Features

- **Modern S7 OOP & Tidy Ecosystem**: `MS_Model`, `MS_Simul`, `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul` S7 classes with property validation, standard R generics (`print()`, `summary()`, `dim()`, `coef()`, `vcov()`, `confint()`, `nobs()`, `fitted()`, `residuals()`, `logLik()`, `AIC()`, `BIC()`, `predict()`, `plot()`, `ggplot2::autoplot()`), and `generics` methods (`tidy()`, `glance()`, `augment()`).
- **Univariate, Multivariate & MS-VAR Models**: Fit univariate models with `ms_fit()` / `ms_fit_matrix()`, multivariate systems with full or diagonal regime covariance matrices via `ms_fit_mv()`, and Krolzig-style MS-AR / MS-VAR systems (`switching = "all"`, `"intercept"`, `"ar"`) via `ms_var_fit()`, plus full backward compatibility for `MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`, and `MS_Regress_Lik()`.
- **Flexible Distributions, TVTP, Constraints & Missing Data**: Supports `"Normal"`, `"t"`, and `"GED"` (Generalized Error Distribution) innovations, Time-Varying Transition Probabilities (`tvtp = ~ z1 + z2`), optional non-switching variance (`switching_sigma = FALSE`) and tail parameters (`switching_dist = FALSE`), fixed-parameter constraints (`const_coeff`), native `NA` handling in the Hamilton filter, selectable optimizers (`"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`, `"EM-BFGS"`), and Delta-method Hessian, OPG/BHHH, or Huber–White QML **sandwich** standard errors (`std_method = "hessian"`, `"opg"`, `"sandwich"`).
- **C Acceleration**: Numerically stable log-space Hamilton filter (with ergodic initialization, native `NA` propagation, and full $t = 1 \dots T$ likelihood), backward Kim (1994) smoother, log-space **Viterbi decoder** (`ms_viterbi()`), TVTP filter/smoother, univariate & MVN log-densities, and Markov state simulator implemented in pure C (`src/hamilton_filter.c`) with zero external build dependencies.
- **Model Selection & Diagnostics**: Automated model selection grids (`ms_select()`) ranking `k = 1:K` and distributions by AIC, BIC, HQIC, and **ICL** (Integrated Completed Likelihood); Ang & Bekaert's (2002) Regime Classification Measure (`ms_rcm()`); parametric bootstrap Likelihood Ratio Test (`ms_lr_test()`); 1-step-ahead **PIT density calibration** (`ms_pit()`); Hamilton (1996) & Ljung–Box **specification tests** (`ms_spec_tests()`); regime ordering (`ms_order_regimes()`); and optional parallel multi-start estimation (`n_starts`, `parallel = TRUE`).
- **Real-Time Filtering, Tail Risk & Out-of-Sample Scoring**: Out-of-sample filtering on frozen parameters via `ms_filter()`; 1-step and *h*-step ahead conditional mean, Law-of-Total-Variance volatility/covariance, regime probabilities, **predictive mixture quantiles**, **Value-at-Risk (VaR)**, and **Expected Shortfall (ES)** via `ms_forecast()`; out-of-sample **Log Predictive Score & CRPS** via `ms_score()`; and automatic `Date`/`ts`/`xts` time-index preservation with NBER-style recession/regime shading (`autoplot(fit, type = "regimes")`).

## Comparison with Other R Packages

| Feature | `fMarkovSwitching` | `MSwM` | `MSGARCH` | `depmixS4` | `NHMSAR` |
|---|:---:|:---:|:---:|:---:|:---:|
| General MS regression (switching & non-switching $X$) | **Yes** (formula & matrix) | Yes (`lm`/`glm`) | No (volatility focus) | Yes (GLM responses) | AR focus |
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
| Modern S7 classes, `tidy`/`glance`/`augment`, `autoplot` | **Yes** (incl. regime shading) | S4 | S3 | S4 | S3 |

## Model Specification

### The Mean Equation

The package is designed for general univariate Markov switching regressions. Any observed explanatory variables—including intercepts, autoregressive lags, or exogenous covariates—can be supplied without modifying package code.

The central control for switching effects is the indicator vector `S` (or the `switching` formula in `ms_fit()`), whose entries are `1` for regime-switching coefficients and `0` for non-switching coefficients.

For example, with two explanatory variables $(x_{1,t}, x_{2,t})$:

- **All coefficients switching** (`S = c(1, 1)`):

  $$y_t = \beta_{1, S_t} x_{1,t} + \beta_{2, S_t} x_{2,t} + \sigma_{S_t} \varepsilon_t$$

- **Only the second coefficient switching** (`S = c(0, 1)`):

  $$y_t = \beta_{1} x_{1,t} + \beta_{2, S_t} x_{2,t} + \sigma_{S_t} \varepsilon_t$$

- **Only the first coefficient switching** (`S = c(1, 0)`):

  $$y_t = \beta_{1, S_t} x_{1,t} + \beta_{2} x_{2,t} + \sigma_{S_t} \varepsilon_t$$

where:
- $S_t \in \{1, \dots, k\}$ is the unobserved regime at time $t$,
- $\sigma_{S_t}$ is the regime-dependent error scale / standard deviation (which switches across regimes by default, or can be held constant via `switching_sigma = FALSE`),
- $\beta_{i, S_t}$ is the coefficient on explanatory variable $i$ in regime $S_t$,
- $\varepsilon_t$ is a zero-mean innovation following a Normal (`"Normal"`), Student-*t* (`"t"`, with scale $\sigma_{S_t}$ and degrees of freedom $v_{S_t}$), or Generalized Error Distribution (`"GED"`, with scale $\sigma_{S_t}$ and shape $K_{S_t}$).

For the bundled example with `S = c(1, 0, 0)` and $k = 2$, the model estimates:

$$y_t = \begin{cases} \beta_{1,1} x_{1,t} + \beta_2 x_{2,t} + \beta_3 x_{3,t} + \sigma_1 \varepsilon_t & \text{if } S_t = 1 \\ \beta_{1,2} x_{1,t} + \beta_2 x_{2,t} + \beta_3 x_{3,t} + \sigma_2 \varepsilon_t & \text{if } S_t = 2 \end{cases}$$

### Transition Matrix & Expected Regime Durations

Regime transitions are governed by the $k \times k$ column-stochastic transition matrix:

$$P = \begin{bmatrix} p_{11} & p_{12} & \cdots & p_{1k} \\ p_{21} & p_{22} & \cdots & p_{2k} \\ \vdots & \vdots & \ddots & \vdots \\ p_{k1} & p_{k2} & \cdots & p_{kk} \end{bmatrix}$$

where $p_{ij} = \Pr(S_t = i \mid S_{t-1} = j)$ is the probability of switching **from** regime $j$ (column $j$) **to** regime $i$ (row $i$), so each column sums to 1.

Because each column sums to 1, only $k(k - 1)$ free transition probabilities are estimated directly; the last row is determined by $p_{kj} = 1 - \sum_{i=1}^{k-1} p_{ij}$. Standard errors for all entries of $P$ (including the last row) are computed via the Delta method from the unconstrained parameter covariance matrix.

The expected duration of regime $i$ is:

$$E[D_i] = \frac{1}{1 - p_{ii}}$$

## Quick Start

### Modern Formula Interface

```r
library(fMarkovSwitching)

data(dep)
data(indep)
df <- data.frame(y = dep[1:250], x1 = indep[1:250, 2], x2 = indep[1:250, 3])

# Fit a 2-regime Normal Markov switching model with switching intercept
fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2, dist = "Normal")
print(fit)
summary(fit)

# Standard modeling generics
logLik(fit)
AIC(fit)
BIC(fit)
coef(fit)
fitted(fit)
residuals(fit)

# Multi-step forecast with predictive quantiles, VaR, and Expected Shortfall
new_df <- data.frame(x1 = indep[251:255, 2], x2 = indep[251:255, 3])
ms_forecast(fit, newdata = new_df, n_ahead = 5,
            quantiles = c(0.05, 0.50, 0.95), var_level = 0.05)

# Model selection, diagnostics, Viterbi decoding, and out-of-sample filtering
sel <- ms_select(y ~ x1 + x2, data = df, switching = ~ 1, k = 1:2, dist = c("Normal", "t"))
ms_viterbi(fit)
ms_pit(fit)
ms_spec_tests(fit)
confint(fit)

oos_df <- data.frame(y = dep[251:300], x1 = indep[251:300, 2], x2 = indep[251:300, 3])
ms_filter(fit, newdata = oos_df)
ms_score(fit, newdata = oos_df)
```

### Legacy Matrix Interface

All functions from version 1.0 remain available:

```r
library(fMarkovSwitching)

data(dep)
data(indep)

S <- c(1, 0, 0) # Switching in the first column (intercept) only
k <- 2          # Number of regimes

myModel <- MS_Regress_Fit(dep, indep, S, k, distIn = "Normal")
print(myModel)
plot(myModel)
```

For fuller walkthroughs, see the [package website](https://msperlin.github.io/fMarkovSwitching/) or the package vignettes:

- `vignette("introduction", package = "fMarkovSwitching")`
- `vignette("estimation-and-forecasting", package = "fMarkovSwitching")`
- `vignette("simulation-and-regimes", package = "fMarkovSwitching")`
- `vignette("advanced-models", package = "fMarkovSwitching")`
- `vignette("diagnostics-and-selection", package = "fMarkovSwitching")`
- `vignette("filtering-risk-and-visualization", package = "fMarkovSwitching")`
- `vignette("literature-replications", package = "fMarkovSwitching")`

## Practical Advice for Your Own Data

If numerical optimization has difficulty converging on your dataset:

1. **Center and scale your series**: Demeaning or rescaling the dependent and explanatory series so they behave around zero is a gentle transformation that improves optimizer conditioning.
2. **Keep models parsimonious**: Avoid starting with large numbers of regimes ($k > 3$) and many predictors simultaneously. Parameter count grows rapidly with $k$ and the number of regressors (e.g., $k = 5$ with 4 switching predictors requires 45+ parameters), which increases the risk of converging to a local maximum.
3. **Use multi-start optimization**: Markov switching log-likelihoods are often multimodal. Pass `n_starts = 5` (or higher) to `ms_fit()` / `ms_fit_matrix()` to run multiple perturbed starting points and retain the highest log-likelihood solution.

## References

- Alexander, C. (2008). *Market Risk Analysis: Practical Financial Econometrics*. Wiley.
- Hamilton, J. D. (1994). *Time Series Analysis*. Princeton University Press.
- Hamilton, J. D. (2005). Regime Switching Models. In *Palgrave Dictionary of Economics*.
- Kim, C. J., & Nelson, C. R. (1999). *State-Space Models with Regime Switching: Classical and Gibbs-Sampling Approaches with Applications*. MIT Press.
