# Changelog

## fMarkovSwitching 2.2.0

### New Features

- **Regime-Dependent Impulse Response Functions
  ([`ms_irf()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_irf.md))**:
  Added Ehrmann, Ellison & Valla (2003) within-regime IRFs and Monte
  Carlo state-switching Generalized IRFs (GIRFs) for MS-VAR and MS-AR
  models, with Krinsky–Robb asymptotic confidence bands and
  [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  methods.
- **Exact Hamilton (1989) `MSM-AR` Estimation
  (`ms_var_fit(..., type = "MSM")`)**: Added exact \\k^{p+1}\\
  state-space expansion for Markov-Switching Mean autoregressive models
  (\\y_t - \mu\_{S_t} = \sum\_{\ell=1}^p \phi\_\ell (y\_{t-\ell} -
  \mu\_{S\_{t-\ell}}) + \sigma\_{S_t} \varepsilon_t\\), reproducing
  Hamilton (1989) Table I to 4 decimal places.
- **Rolling & Expanding-Window Backtesting
  ([`ms_backtest()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_backtest.md))**:
  Added recursive out-of-sample evaluation with configurable
  `refit_every` (using
  [`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md)
  between refits), Kupiec (1995) POF and Christoffersen (1998)
  independence/conditional-coverage VaR tests, and
  Diebold–Mariano (1995) / Amisano–Giacomini (2007) comparisons against
  a `k = 1` benchmark, with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  methods.
- **Exact Analytical Gradients via Fisher’s Identity**: Implemented
  exact expected complete-data score gradients for univariate Normal,
  Student-*t*, and GED models (including TVTP, constraints, missing
  data, and exact adjoint differentiation of ergodic initial
  probabilities) for `BFGS`, `nlminb`, and Hessian/sandwich covariance
  computation.
- **Skewed Univariate Distributions & Multivariate Student-*t* / TVTP**:
  Added Fernández–Steel skewed univariate distributions (`"sNormal"`,
  `"st"`, `"sGED"`) in pure C with full
  CDF/quantile/VaR/ES/PIT/simulation support, plus Multivariate
  Student-*t* (`mvt_log_density_c`) and Multivariate TVTP in
  [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md)
  and
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).
- **Standard R Modeling Generics**: Added
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html), and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) S7 methods for
  `MS_Model` and `MS_MV_Model`, and fixed S7 `print`/`plot` external
  generic registration so S3 `print.*`/`plot.*` methods dispatch cleanly
  alongside S7 classes.

## fMarkovSwitching 2.1.0

### New Features

- **Out-of-Sample Real-Time Filtering
  ([`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md))**:
  Run the C Hamilton filter, backward Kim smoother, and Viterbi decoder
  on new observations while holding estimated parameters fixed
  (supporting both `MS_Model` and `MS_MV_Model`).
- **Viterbi Decoding
  ([`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md))**:
  Added C-accelerated log-space Viterbi dynamic programming
  (`src/hamilton_filter.c`) to recover the globally most likely state
  path for constant-transition, TVTP, and multivariate models.
- **Native Missing-Data (`NA`) Support**: Updated the C Hamilton filter,
  Viterbi decoder, and EM algorithm to handle `NA` observations in `dep`
  natively by skipping observation likelihood updates while propagating
  state probabilities through `P`.
- **Automated Model Selection
  ([`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md))**:
  Grid search across `k` (including the `k = 1` single-regime baseline)
  and distributions (`"Normal"`, `"t"`, `"GED"`), ranking candidates by
  AIC, BIC, HQIC, and Integrated Completed Likelihood (ICL).
- **Density Calibration & Specification Tests
  ([`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md),
  [`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md))**:
  Added 1-step-ahead Probability Integral Transform (PIT) calibration
  diagnostics (KS uniformity and Ljung-Box quantile-residual tests) and
  Hamilton (1996) / Ljung-Box specification tests (autocorrelation,
  ARCH, and Markov property).
- **Mixture Quantiles, Tail Risk & Out-of-Sample Scoring
  ([`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md),
  [`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md))**:
  Extended
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
  with exact predictive mixture `quantiles`, Value-at-Risk (`VaR`), and
  Expected Shortfall (`ES`), and added
  [`ms_score()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_score.md)
  for out-of-sample Mean Log Predictive Score, CRPS (exact for Normal
  mixtures), RMSE, and MAE.
- **QML Sandwich SEs & Standard Generics**: Added Huber-White sandwich
  standard errors (`std_method = "sandwich"`), plus
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) S7 methods for
  `MS_Model` and `MS_MV_Model`.
- **Time-Index Preservation & Regime Shading Plots**: Automatically
  preserves `Date`/`POSIXt` columns and `ts`/`zoo`/`xts` indices in
  `@time_index` for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), `augment()`,
  and
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  and adds NBER-style recession/regime shading via
  `autoplot(..., type = "regimes")`.

### Performance & Documentation

- **C-Accelerated Density Evaluation**: Moved univariate Normal,
  Student-t, and GED log-density evaluations into pure C
  (`univariate_log_densities_c` in `src/hamilton_filter.c`).
- **New Vignettes & Package Comparison**: Added
  `vignettes/diagnostics-and-selection.Rmd` and
  `vignettes/filtering-risk-and-visualization.Rmd`, and expanded
  `README.md` with a feature comparison against `MSwM`, `MSGARCH`,
  `depmixS4`, and `NHMSAR`.

### Breaking Changes

- Removed the legacy `MS_Regress_*` wrapper functions
  (`MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`,
  `MS_Regress_Lik()`) in favor of the modern snake-case API
  ([`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md),
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md),
  [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md),
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md),
  [`ms_loglik()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_loglik.md)).

## fMarkovSwitching 2.0.0

### New Features

- **S7 Object System & Tidy Generics**: Migrated `MS_Model`, `MS_Simul`,
  `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul` to validated S7
  classes
  ([`S7::new_class()`](https://rconsortium.github.io/S7/reference/new_class.html))
  with full `@` property compatibility, standard R modeling generics,
  and
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`generics::glance()`](https://generics.r-lib.org/reference/glance.html),
  and
  [`generics::augment()`](https://generics.r-lib.org/reference/augment.html).
- **Multivariate & MS-VAR Support**: Added
  [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md),
  [`ms_simulate_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate_mv.md),
  [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md)
  (with diagonal or full Cholesky-parameterized regime covariance
  matrices and Delta-method SEs), and the
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
  wrapper for Krolzig-style MS-AR and MS-VAR models
  (`switching = "all"`, `"intercept"`, `"ar"`) with dynamic recursive
  and Monte Carlo multi-step forecasting.
- **EM Algorithm & TVTP**: Added closed-form Baum-Welch EM estimation
  (`optimizer = "EM"`) and hybrid EM warm-start
  (`optimizer = "EM-BFGS"`), plus Time-Varying Transition Probabilities
  (`tvtp` formula / `tvtp_indep`) with C-accelerated filtering and
  smoothing.
- **Diagnostics & Regime Ordering**: Added Ang & Bekaert’s (2002) Regime
  Classification Measure
  ([`ms_rcm()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_rcm.md)),
  parametric bootstrap Likelihood Ratio Test
  ([`ms_lr_test()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_lr_test.md)),
  and regime label ordering
  ([`ms_order_regimes()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_order_regimes.md)
  / `sort_regimes`).
- **Ergodic Filter Initialization, Law of Total Variance & Delta-Method
  SEs**: Updated the C Hamilton filter to initialize from ergodic (or
  custom) probabilities and include \\t = 1\\ in the log-likelihood;
  updated conditional standard deviations and covariances to include
  between-regime variance via the Law of Total Variance; switched SE
  calculation to unconstrained Hessian/OPG with Delta-method
  transformation (providing SEs for all entries of `P` and
  `MS_MV_Model`); added `type = "predicted"` / `"smoothed"` to
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `type = "predicted"` / `"standardized"` to
  [`residuals()`](https://rdrr.io/r/stats/residuals.html).
- **GED Distribution, Optional Switching & Constraints**: Added
  Generalized Error Distribution (`dist = "GED"`), optional
  homoskedastic/non-switching variance (`switching_sigma = FALSE`) and
  distribution parameters (`switching_dist = FALSE`), fixed-parameter
  constraints (`const_coeff`), selectable optimizers (`"BFGS"`,
  `"Nelder-Mead"`, `"nlminb"`, `"EM"`, `"EM-BFGS"`), OPG/BHHH standard
  errors (`std_method = "opg"`), and classic macro/finance datasets
  (`gnp_hamilton`, `fx_engel_hamilton`, `us_macro`, `sp500_monthly`).
- **Modern Snake-Case & Formula API**: Added
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  (supporting standard R `formula` + `data`, `switching`, and `tvtp`
  formulas),
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md),
  [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md),
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md),
  and
  [`ms_loglik()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_loglik.md).
  Legacy functions (`MS_Regress_Fit()`, `MS_Regress_Simul()`,
  `MS_Regress_For()`, `MS_Regress_Lik()`) are preserved as
  backward-compatible wrappers.
- **Multi-Start Optimization**: Added `n_starts`, optional Unix
  `parallel = TRUE`, and `cli` progress bars (`progress = TRUE`) to
  guard against local optima.

### Performance & Numerical Stability

- **C-Accelerated Core**: Implemented the log-space Hamilton filter
  (using log-sum-exp to prevent underflow), backward Kim (1994)
  smoother, and Markov state simulator in C (`src/hamilton_filter.c`)
  with zero external C/C++ build dependencies.
- **Unconstrained Reparameterization**: Replaced the defunct `Rdonlp2`
  dependency with unconstrained `stats::optim(..., method = "BFGS")`
  over log-transformed standard deviations, log-shifted degrees of
  freedom (`v > 1`), and column-wise softmax transition probabilities.

### Bug Fixes

- Fixed `MS_Regress_Simul()` referencing an undefined `S` variable
  instead of `Coeff$S`.
- Fixed Student-t degrees-of-freedom indexing (`v` and `v_Std`) for
  models with `k > 2` regimes.
- Fixed all-switching models (`n_nS == 0`) failing during parameter
  unpacking and `upper` bound construction.
- Eliminated `.GlobalEnv` side effects during estimation and restored
  [`graphics::par()`](https://rdrr.io/r/graphics/par.html) state in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
- Fixed non-UTF-8 (Windows-1252) characters in source and documentation
  files.

### Infrastructure & Documentation

- Migrated documentation and `NAMESPACE` generation to `roxygen2`.
- Added a comprehensive `testthat` (edition 3) test suite, an
  introductory vignette (`vignettes/introduction.Rmd`), `README.md`,
  `.Rbuildignore`, `.gitignore`, and GitHub Actions `R-CMD-check` CI.

## fMarkovSwitching 1.0

- Initial release providing `MS_Regress_Fit()`, `MS_Regress_Simul()`,
  `MS_Regress_For()`, `MS_Regress_Lik()`, S4 classes `MS_Model` and
  `MS_Simul`, and sample datasets `dep` and `indep`.
