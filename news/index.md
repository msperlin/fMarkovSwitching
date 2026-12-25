# Changelog

## markovswitch 0.5.0

Initial release of `markovswitch`, a modernized ground-up port and
successor to `fMarkovSwitching` (v1.0) with a snake-case `ms_*` API and
broader econometric and time-series scope.

### Core Modeling & Estimation

- **Modern Snake-Case & Formula API**:
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
  (supporting standard R `formula` + `data`, `switching`, `tvtp`, and
  optional `start` warm-starts),
  [`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md),
  and
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md).
- **S7 Object System, Clean Accessors & Tidy Generics**: Validated S7
  class hierarchy (`MS_BaseModel` parent class with `MS_Model`,
  `MS_MV_Model`, `MS_Simul`, `MS_MV_Simul`, and `MS_Model_Summary`),
  clean accessors
  ([`ms_probs()`](https://msperlin.github.io/markovswitch/reference/ms_probs.md),
  [`ms_transition()`](https://msperlin.github.io/markovswitch/reference/ms_transition.md),
  [`ms_durations()`](https://msperlin.github.io/markovswitch/reference/ms_durations.md),
  [`ms_params()`](https://msperlin.github.io/markovswitch/reference/ms_params.md)),
  concise [`print()`](https://rdrr.io/r/base/print.html) + detailed
  [`summary()`](https://rdrr.io/r/base/summary.html), flat named-vector
  [`coef()`](https://rdrr.io/r/stats/coef.html) paired with matching
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), standard R modeling
  generics ([`dim()`](https://rdrr.io/r/base/dim.html),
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
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)), dedicated
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  methods for models, `ms_forecast`, `ms_pit`, `ms_filter`, `ms_select`,
  `ms_backtest`, `ms_irf`, and `ms_fevd`, plus
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`generics::glance()`](https://generics.r-lib.org/reference/glance.html),
  and
  [`generics::augment()`](https://generics.r-lib.org/reference/augment.html).
- **Multivariate, Sparse Exact MSM-AR & MS-VAR Support**:
  [`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
  unified
  [`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md),
  and unified
  [`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)
  (with diagonal or full Cholesky-parameterized regime covariance
  matrices, exact full-covariance EM updates, Multivariate Student-*t*,
  Multivariate TVTP, exact Krolzig/Francq–Zakoian multi-step covariance
  recursion, and Delta-method SEs), plus
  [`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
  for Krolzig-style MSI/MSA MS-AR & MS-VAR models and exact
  Hamilton (1989) \\k^{p+1}\\ state-space `MSM-AR` models
  (`type = "MSM"`) powered by a sparse \\O(k^{p+2})\\ C Hamilton filter.
- **Impulse Responses, Variance Decompositions & Stability**: Ehrmann,
  Ellison & Valla (2003) within-regime IRFs and Monte Carlo
  state-switching Generalized IRFs
  ([`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md)),
  Forecast Error Variance Decompositions
  ([`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md))
  with both Cholesky and order-invariant Pesaran & Shin (1998)
  generalized identification, and within-regime + global Mean-Square
  Stability diagnostics
  ([`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md)).
- **Flexible Distributions, TVTP & Constraints**: Supports `"Normal"`,
  `"t"`, `"GED"`, and mean-zero Fernández–Steel skewed innovations
  (`"sNormal"`, `"st"`, `"sGED"`), Time-Varying Transition Probabilities
  (`tvtp` / `tvtp_indep`) for both univariate and multivariate models,
  optional non-switching variance (`switching_sigma = FALSE`) and tail
  parameters (`switching_dist = FALSE`), fixed-parameter constraints
  (`const_coeff`), and native `NA` handling in the Hamilton filter.
- **Optimization & Inference**: Replaces the defunct `Rdonlp2`
  dependency with unconstrained reparameterization (`"BFGS"`,
  `"Nelder-Mead"`, `"nlminb"`), closed-form Baum–Welch EM (`"EM"`,
  `"EM-BFGS"`), exact analytical gradients via Fisher’s identity for
  univariate, skewed, and multivariate (`Normal` and `t`) models,
  multi-start optimization (`n_starts`, `parallel = TRUE`), and
  Delta-method Hessian, OPG/BHHH, and Huber–White QML sandwich standard
  errors.

### Diagnostics, Filtering, Risk & Backtesting

- **Automated Model Selection
  ([`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md))**:
  Grid search across `k` (including the `k = 1` baseline) and
  distributions, ranking candidates by AIC, BIC, HQIC, and Integrated
  Completed Likelihood (ICL).
- **Diagnostics & Regime Decoding**: Ang & Bekaert’s (2002) Regime
  Classification Measure
  ([`ms_rcm()`](https://msperlin.github.io/markovswitch/reference/ms_rcm.md)),
  parametric bootstrap Likelihood Ratio Test
  ([`ms_lr_test()`](https://msperlin.github.io/markovswitch/reference/ms_lr_test.md)),
  1-step-ahead PIT density calibration
  ([`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md)),
  Hamilton (1996) & Ljung–Box specification tests
  ([`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md)),
  regime ordering
  ([`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md)
  / `sort_regimes`), and C-accelerated log-space Viterbi decoding
  ([`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md)).
- **Out-of-Sample Filtering, Tail Risk & Backtesting**: Frozen-parameter
  real-time filtering
  ([`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)),
  Law-of-Total-Variance forecasts with exact predictive mixture
  quantiles, VaR, and Expected Shortfall
  ([`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md)),
  out-of-sample Log Predictive Score and CRPS
  ([`ms_score()`](https://msperlin.github.io/markovswitch/reference/ms_score.md)),
  rolling/expanding-window backtesting with Kupiec, Christoffersen,
  Expected Shortfall (ES) exceedance tests, and Diebold–Mariano /
  Amisano–Giacomini comparisons
  ([`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md)),
  and automatic `Date`/`ts`/`xts` time-index preservation with regime
  shading (`autoplot(..., type = "regimes")`).

### Performance & Datasets

- **Pure-C Core**: Hardened log-space Hamilton filter (dense and sparse
  \\O(k^{p+2})\\ MSM-AR, with ergodic initialization and full \\t = 1
  \dots T\\ likelihood), backward Kim (1994) smoother, Viterbi decoder,
  univariate (symmetric & mean-zero skewed) and multivariate (`Normal` &
  `t`) log-densities, and Markov state simulator in pure C
  (`src/hamilton_filter.c`) with zero external C/C++ build dependencies.
- **Bundled Datasets & Documentation**: Classic macro and finance
  datasets (`gnp_hamilton`, `fx_engel_hamilton`, `us_macro`,
  `sp500_monthly`), nine vignettes, reproducible benchmark runner
  (`tools/benchmarks.R`), `roxygen2` documentation, and a comprehensive
  `testthat` (edition 3) test suite.
