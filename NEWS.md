# markovswitch 0.5.0

Initial release of `markovswitch`, a modernized ground-up port and successor to `fMarkovSwitching` (v1.0) with a snake-case `ms_*` API and broader econometric and time-series scope.

## Core Modeling & Estimation

* **Modern Snake-Case & Formula API**: `ms_fit()` (supporting standard R `formula` + `data`, `switching`, and `tvtp` formulas), `ms_simulate()`, and `ms_forecast()`.
* **S7 Object System & Tidy Generics**: Validated S7 classes (`MS_Model`, `MS_Simul`, `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul`) with standard R modeling generics (`print()`, `summary()`, `dim()`, `coef()`, `vcov()`, `confint()`, `nobs()`, `sigma()`, `formula()`, `terms()`, `update()`, `anova()`, `simulate()`, `fitted()`, `residuals()`, `logLik()`, `AIC()`, `BIC()`, `predict()`, `plot()`, `ggplot2::autoplot()`) and `generics::tidy()`, `generics::glance()`, and `generics::augment()`.
* **Multivariate, Exact MSM-AR & MS-VAR Support**: `ms_fit_mv()`, unified `ms_simulate()`, and unified `ms_forecast()` (with diagonal or full Cholesky-parameterized regime covariance matrices, Multivariate Student-*t*, Multivariate TVTP, and Delta-method SEs), plus `ms_var_fit()` for Krolzig-style MSI/MSA MS-AR & MS-VAR models and exact Hamilton (1989) $k^{p+1}$ state-space `MSM-AR` models (`type = "MSM"`).
* **Regime-Dependent Impulse Response Functions (`ms_irf()`)**: Ehrmann, Ellison & Valla (2003) within-regime IRFs and Monte Carlo state-switching Generalized IRFs (GIRFs) for MS-VAR and MS-AR models, with Krinsky–Robb asymptotic confidence bands.
* **Flexible Distributions, TVTP & Constraints**: Supports `"Normal"`, `"t"`, `"GED"`, and Fernández–Steel skewed innovations (`"sNormal"`, `"st"`, `"sGED"`), Time-Varying Transition Probabilities (`tvtp` / `tvtp_indep`), optional non-switching variance (`switching_sigma = FALSE`) and tail parameters (`switching_dist = FALSE`), fixed-parameter constraints (`const_coeff`), and native `NA` handling in the Hamilton filter.
* **Optimization & Inference**: Replaces the defunct `Rdonlp2` dependency with unconstrained reparameterization (`"BFGS"`, `"Nelder-Mead"`, `"nlminb"`), closed-form Baum–Welch EM (`"EM"`, `"EM-BFGS"`), exact analytical gradients via Fisher's identity, multi-start optimization (`n_starts`, `parallel = TRUE`), and Delta-method Hessian, OPG/BHHH, and Huber–White QML sandwich standard errors.

## Diagnostics, Filtering, Risk & Backtesting

* **Automated Model Selection (`ms_select()`)**: Grid search across `k` (including the `k = 1` baseline) and distributions, ranking candidates by AIC, BIC, HQIC, and Integrated Completed Likelihood (ICL).
* **Diagnostics & Regime Decoding**: Ang & Bekaert's (2002) Regime Classification Measure (`ms_rcm()`), parametric bootstrap Likelihood Ratio Test (`ms_lr_test()`), 1-step-ahead PIT density calibration (`ms_pit()`), Hamilton (1996) & Ljung–Box specification tests (`ms_spec_tests()`), regime ordering (`ms_order_regimes()` / `sort_regimes`), and C-accelerated log-space Viterbi decoding (`ms_viterbi()`).
* **Out-of-Sample Filtering, Tail Risk & Backtesting**: Frozen-parameter real-time filtering (`ms_filter()`), Law-of-Total-Variance forecasts with exact predictive mixture quantiles, VaR, and Expected Shortfall (`ms_forecast()`), out-of-sample Log Predictive Score and CRPS (`ms_score()`), rolling/expanding-window backtesting with Kupiec, Christoffersen, Diebold–Mariano, and Amisano–Giacomini tests (`ms_backtest()`), and automatic `Date`/`ts`/`xts` time-index preservation with regime shading (`autoplot(..., type = "regimes")`).

## Performance & Datasets

* **Pure-C Core**: Log-space Hamilton filter (with ergodic initialization and full $t = 1 \dots T$ likelihood), backward Kim (1994) smoother, Viterbi decoder, univariate and multivariate log-densities, and Markov state simulator in pure C (`src/hamilton_filter.c`) with zero external C/C++ build dependencies.
* **Bundled Datasets & Documentation**: Classic macro and finance datasets (`gnp_hamilton`, `fx_engel_hamilton`, `us_macro`, `sp500_monthly`), nine vignettes, `roxygen2` documentation, and a comprehensive `testthat` (edition 3) test suite.

# fMarkovSwitching 1.0

* Original CRAN release providing `MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`, `MS_Regress_Lik()`, S4 classes `MS_Model` and `MS_Simul`, and sample datasets `dep` and `indep`.
