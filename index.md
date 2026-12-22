# fMarkovSwitching

`fMarkovSwitching` provides maximum likelihood estimation, simulation,
and forecasting for univariate Markov switching regression models in R.

Originally written by Marcelo Perlin as an R translation of the MATLAB
[`MS_Regress`](http://www.mathworks.com/matlabcentral/fileexchange/15789)
package, version 2.0.0 modernizes the package with S7 classes, a formula
interface, C-accelerated Hamilton filtering and Kim smoothing,
unconstrained optimization, multi-step forecasting, and `cli`-formatted
diagnostics.

## Features

- **Modern S7 OOP**: `MS_Model`, `MS_Simul`, `MS_Model_Summary`,
  `MS_MV_Model`, and `MS_MV_Simul` S7 classes with property validation
  and standard R generics
  ([`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`dim()`](https://rdrr.io/r/base/dim.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)).
- **Univariate, Multivariate & MS-VAR Models**: Fit univariate models
  with
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  /
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md),
  multivariate systems with full or diagonal regime covariance matrices
  via
  [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md),
  and MS-AR / MS-VAR systems via
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md),
  plus full backward compatibility for
  [`MS_Regress_Fit()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Fit.md),
  [`MS_Regress_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Simul.md),
  [`MS_Regress_For()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_For.md),
  and
  [`MS_Regress_Lik()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Lik.md).
- **Flexible Distributions & Constraints**: Supports `"Normal"`, `"t"`,
  and `"GED"` (Generalized Error Distribution) innovations, optional
  non-switching variance (`switching_sigma = FALSE`) and tail parameters
  (`switching_dist = FALSE`), fixed-parameter constraints
  (`const_coeff`), selectable optimizers (`"BFGS"`, `"Nelder-Mead"`,
  `"nlminb"`), and both Hessian and OPG/BHHH standard errors
  (`std_method = "hessian"` or `"opg"`).
- **C Acceleration**: Numerically stable log-space Hamilton filter
  (log-sum-exp), backward Kim (1994) smoother, and Markov state
  simulator implemented in C (`src/hamilton_filter.c`) with zero
  external build dependencies.
- **Unconstrained Reparameterization & Multi-Start Optimization**:
  Smooth log/softmax/Cholesky reparameterization for variances,
  covariance matrices, tail parameters, and transition probabilities,
  with optional multi-start estimation (`n_starts`).
- **Multi-Step Forecasting**: 1-step and *h*-step ahead conditional
  mean, volatility, covariance, and regime probability forecasts via
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md),
  [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md),
  and [`predict()`](https://rdrr.io/r/stats/predict.html).

## Model Specification

### The Mean Equation

The package is designed for general univariate Markov switching
regressions. Any observed explanatory variables—including intercepts,
autoregressive lags, or exogenous covariates—can be supplied without
modifying package code.

The central control for switching effects is the indicator vector `S`
(or the `switching` formula in
[`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)),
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
\\t\\, - \\\sigma\_{S_t}\\ is the regime-dependent error standard
deviation (which always switches across regimes), - \\\beta\_{i, S_t}\\
is the coefficient on explanatory variable \\i\\ in regime \\S_t\\, -
\\\varepsilon_t\\ is a zero-mean, unit-variance innovation following
either a Normal (`"Normal"`) or Student-*t* (`"t"`) distribution.

For the bundled example with `S = c(1, 0, 0)` and \\k = 2\\, the model
estimates:

\\y_t = \begin{cases} \beta\_{1,1} x\_{1,t} + \beta_2 x\_{2,t} + \beta_3
x\_{3,t} + \sigma_1 \varepsilon_t & \text{if } S_t = 1 \\ \beta\_{1,2}
x\_{1,t} + \beta_2 x\_{2,t} + \beta_3 x\_{3,t} + \sigma_2 \varepsilon_t
& \text{if } S_t = 2 \end{cases}\\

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
\\p\_{kj} = 1 - \sum\_{i=1}^{k-1} p\_{ij}\\. Consequently, standard
errors are not printed for the transition matrix.

The expected duration of regime \\i\\ is:

\\E\[D_i\] = \frac{1}{1 - p\_{ii}}\\

## Quick Start

### Modern Formula Interface

``` r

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

# Multi-step forecast
new_df <- data.frame(x1 = indep[251:255, 2], x2 = indep[251:255, 3])
predict(fit, newdata = new_df, n_ahead = 5)
```

### Legacy Matrix Interface

All functions from version 1.0 remain available:

``` r

library(fMarkovSwitching)

data(dep)
data(indep)

S <- c(1, 0, 0) # Switching in the first column (intercept) only
k <- 2          # Number of regimes

myModel <- MS_Regress_Fit(dep, indep, S, k, distIn = "Normal")
print(myModel)
plot(myModel)
```

For fuller walkthroughs, see the package vignettes:

- [`vignette("introduction", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/introduction.md)
- [`vignette("estimation-and-forecasting", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/estimation-and-forecasting.md)
- [`vignette("simulation-and-regimes", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/simulation-and-regimes.md)
- [`vignette("advanced-models", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/advanced-models.md)
- [`vignette("literature-replications", package = "fMarkovSwitching")`](https://msperlin.github.io/fMarkovSwitching/articles/literature-replications.md)

## Practical Advice for Your Own Data

If numerical optimization has difficulty converging on your dataset:

1.  **Center and scale your series**: Demeaning or rescaling the
    dependent and explanatory series so they behave around zero is a
    gentle transformation that improves optimizer conditioning.
2.  **Keep models parsimonious**: Avoid starting with large numbers of
    regimes (\\k \> 3\\) and many predictors simultaneously. Parameter
    count grows rapidly with \\k\\ and the number of regressors (e.g.,
    \\k = 5\\ with 4 switching predictors requires 45+ parameters),
    which increases the risk of converging to a local maximum.
3.  **Use multi-start optimization**: Markov switching log-likelihoods
    are often multimodal. Pass `n_starts = 5` (or higher) to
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
