# Package index

## Univariate Estimation & Forecasting

Modern formula and matrix interfaces for univariate Markov switching
models.

- [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  : Fit a Markov Switching Regression Model (Formula Interface)

- [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)
  : Fit a Markov Switching Regression Model (Matrix Interface)

- [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
  :

  Forecast Conditional Mean, Volatility, Quantiles & Tail Risk from
  `MS_Model`

- [`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md)
  : Filter New Observations Using a Frozen Markov Switching Model

- [`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md)
  : Out-of-Sample Predictive Density and Point Forecast Evaluation

## Diagnostics & Model Selection

Model selection grids, regime ordering, Viterbi decoding, PIT
calibration, and specification tests.

- [`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md)
  : Automated Model Selection Grid for Markov Switching Models
- [`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md)
  : Viterbi Decoding of the Most Likely Regime Sequence
- [`ms_rcm()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_rcm.md)
  : Regime Classification Measure (RCM)
- [`ms_lr_test()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_lr_test.md)
  : Parametric Bootstrap Likelihood Ratio Test for Regime Switching
- [`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md)
  : Probability Integral Transform (PIT) & Density Calibration
  Diagnostics
- [`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md)
  : Specification Tests for Markov Switching Models
- [`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md)
  : Reorder Regimes of a Fitted Markov Switching Model

## Multivariate & MS-VAR Models

Multivariate Markov switching regressions and autoregressive / VAR
wrappers.

- [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md)
  : Fit a Multivariate Markov Switching Regression Model

- [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
  : Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)

- [`ms_simulate_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate_mv.md)
  : Simulate a Multivariate Markov Switching Process

- [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md)
  :

  Forecast from a Fitted Multivariate `MS_MV_Model`

## Simulation & Likelihood

Process simulation and C-accelerated Hamilton filter log-likelihood
evaluation.

- [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md)
  : Simulate a Markov Switching Regression Process
- [`ms_loglik()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_loglik.md)
  : Log-Likelihood and Hamilton Filter for Markov Switching Regression

## S7 Classes & Methods

Validated S7 model/simulation objects and standard R modeling generics.

- [`MS_Model()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  : S7 Class for Fitted Markov Switching Regression Models

- [`MS_Model_Summary()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model_Summary.md)
  :

  S7 Class for `MS_Model` Summaries

- [`MS_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Simul.md)
  : S7 Class for Simulated Markov Switching Processes

- [`MS_MV_Model()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  : S7 Class for Multivariate Markov Switching Regression & MS-VAR
  Models

- [`MS_MV_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Simul.md)
  : S7 Class for Simulated Multivariate Markov Switching Processes

- [`MS_Model-methods`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model-methods.md)
  :

  Methods for `MS_Model` Objects

- [`MS_Simul-methods`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Simul-methods.md)
  :

  Methods for `MS_Simul` Objects

- [`MS_MV-methods`](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV-methods.md)
  :

  Methods for `MS_MV_Model` and `MS_MV_Simul` Objects

## Datasets

Bundled sample and benchmark datasets.

- [`dep`](https://msperlin.github.io/fMarkovSwitching/reference/dep.md)
  : Sample Dependent Variable Time Series
- [`indep`](https://msperlin.github.io/fMarkovSwitching/reference/indep.md)
  : Sample Explanatory Variables Matrix
- [`gnp_hamilton`](https://msperlin.github.io/fMarkovSwitching/reference/gnp_hamilton.md)
  : Hamilton (1989) Quarterly US Real GNP Series
- [`fx_engel_hamilton`](https://msperlin.github.io/fMarkovSwitching/reference/fx_engel_hamilton.md)
  : Engel & Hamilton (1990) Quarterly Exchange Rates (1973–1988)
- [`us_macro`](https://msperlin.github.io/fMarkovSwitching/reference/us_macro.md)
  : Quarterly US Real GDP and Unemployment Rate (1952Q4–1997Q1)
- [`sp500_monthly`](https://msperlin.github.io/fMarkovSwitching/reference/sp500_monthly.md)
  : Monthly S&P 500 Index and Log-Returns (1950–1989)

## Legacy 1.0 Wrappers

Backward-compatible functions preserved from fMarkovSwitching 1.0.

- [`MS_Regress_Fit()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Fit.md)
  : Estimate a Markov Switching Regression Model (Legacy Interface)
- [`MS_Regress_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Simul.md)
  : Simulate a Markov Switching Regression Process (Legacy Interface)
- [`MS_Regress_For()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_For.md)
  : 1-Step-Ahead Forecast for a Markov Switching Model (Legacy
  Interface)
- [`MS_Regress_Lik()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Lik.md)
  : Legacy Likelihood Function for Markov Switching Regression
