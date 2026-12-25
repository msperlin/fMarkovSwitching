# Package index

## Univariate Estimation & Forecasting

Formula interface, forecasting, out-of-sample filtering, scoring, and
backtesting.

- [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
  : Fit a Markov Switching Regression Model (Formula Interface)
- [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
  : Forecast Conditional Mean, Volatility, Quantiles & Tail Risk
- [`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
  : Filter New Observations Using a Frozen Markov Switching Model
- [`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md)
  : Out-of-Sample Predictive Density and Point Forecast Evaluation
- [`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md)
  : Rolling or Expanding-Window Out-of-Sample Backtesting

## Diagnostics, Stability & Model Selection

Model selection grids, stability checks, regime ordering, Viterbi
decoding, PIT calibration, and specification tests.

- [`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md)
  : Automated Model Selection Grid for Markov Switching Models
- [`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md)
  : Stability and Mean-Square Stationarity Diagnostics for MS-AR /
  MS-VAR Models
- [`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md)
  : Viterbi Decoding of the Most Likely Regime Sequence
- [`ms_rcm()`](https://msperlin.github.io/markovswitch/reference/ms_rcm.md)
  : Regime Classification Measure (RCM)
- [`ms_lr_test()`](https://msperlin.github.io/markovswitch/reference/ms_lr_test.md)
  : Parametric Bootstrap Likelihood Ratio Test for Regime Switching
- [`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md)
  : Probability Integral Transform (PIT) & Density Calibration
  Diagnostics
- [`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md)
  : Specification Tests for Markov Switching Models
- [`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md)
  : Reorder Regimes of a Fitted Markov Switching Model

## Multivariate & MS-VAR Models

Multivariate Markov switching regressions, autoregressive / VAR
wrappers, impulse responses, and variance decompositions.

- [`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md)
  : Fit a Multivariate Markov Switching Regression Model
- [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
  : Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)
- [`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md)
  : Regime-Dependent Impulse Response Functions (MS-VAR / MS-AR)
- [`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md)
  : Regime-Dependent Forecast Error Variance Decomposition (MS-VAR /
  MS-AR)

## Accessors

Clean extractors for regime probabilities, transition matrices,
durations, and structured parameters.

- [`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md)
  : Extract Regime Probabilities from a Fitted or Filtered Model
- [`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md)
  : Extract the Transition Probability Matrix
- [`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md)
  : Extract Expected Regime Durations
- [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)
  : Extract Structured Parameters from a Fitted Markov Switching Model

## Simulation

Univariate and multivariate Markov switching process simulation.

- [`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)
  : Simulate a Markov Switching Regression Process

## Classes

Validated S7 classes representing fitted models, summaries, and
simulated Markov switching processes.

- [`MS_BaseModel()`](https://msperlin.github.io/markovswitch/reference/MS_BaseModel.md)
  : Abstract S7 Base Class for Fitted Markov Switching Models

- [`MS_Model()`](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  : S7 Class for Fitted Univariate Markov Switching Regression Models

- [`MS_MV_Model()`](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  : S7 Class for Multivariate Markov Switching Regression & MS-VAR
  Models

- [`MS_Simul()`](https://msperlin.github.io/markovswitch/reference/MS_Simul.md)
  : S7 Class for Simulated Univariate Markov Switching Processes

- [`MS_MV_Simul()`](https://msperlin.github.io/markovswitch/reference/MS_MV_Simul.md)
  : S7 Class for Simulated Multivariate Markov Switching Processes

- [`MS_Model_Summary()`](https://msperlin.github.io/markovswitch/reference/MS_Model_Summary.md)
  :

  S7 Class for `MS_Model` and `MS_MV_Model` Summaries

## S7 & S3 Methods

Standard R modeling, tidy, print, and ggplot2::autoplot generics for
fitted, simulated, forecast, and diagnostic objects.

- [`MS_Model-methods`](https://msperlin.github.io/markovswitch/reference/MS_Model-methods.md)
  :

  Methods for `MS_Model` Objects

- [`MS_Simul-methods`](https://msperlin.github.io/markovswitch/reference/MS_Simul-methods.md)
  :

  Methods for `MS_Simul` Objects

- [`MS_MV-methods`](https://msperlin.github.io/markovswitch/reference/MS_MV-methods.md)
  :

  Methods for `MS_MV_Model` and `MS_MV_Simul` Objects

- [`print(`*`<ms_forecast>`*`)`](https://msperlin.github.io/markovswitch/reference/ms_diagnostics-methods.md)
  [`autoplot(`*`<ms_forecast>`*`)`](https://msperlin.github.io/markovswitch/reference/ms_diagnostics-methods.md)
  [`autoplot(`*`<ms_pit>`*`)`](https://msperlin.github.io/markovswitch/reference/ms_diagnostics-methods.md)
  [`autoplot(`*`<ms_filter>`*`)`](https://msperlin.github.io/markovswitch/reference/ms_diagnostics-methods.md)
  [`autoplot(`*`<ms_select>`*`)`](https://msperlin.github.io/markovswitch/reference/ms_diagnostics-methods.md)
  : Print and Plot Methods for Forecast and Diagnostic Objects

## Datasets

Bundled sample and benchmark datasets.

- [`dep`](https://msperlin.github.io/markovswitch/reference/dep.md) :
  Sample Dependent Variable Time Series
- [`indep`](https://msperlin.github.io/markovswitch/reference/indep.md)
  : Sample Explanatory Variables Matrix
- [`gnp_hamilton`](https://msperlin.github.io/markovswitch/reference/gnp_hamilton.md)
  : Hamilton (1989) Quarterly US Real GNP Series
- [`fx_engel_hamilton`](https://msperlin.github.io/markovswitch/reference/fx_engel_hamilton.md)
  : Engel & Hamilton (1990) Quarterly Exchange Rates (1973–1988)
- [`us_macro`](https://msperlin.github.io/markovswitch/reference/us_macro.md)
  : Quarterly US Real GDP and Unemployment Rate (1952Q4–1997Q1)
- [`sp500_monthly`](https://msperlin.github.io/markovswitch/reference/sp500_monthly.md)
  : Monthly S&P 500 Index and Log-Returns (1950–1989)
