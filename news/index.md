# Changelog

## fMarkovSwitching 2.0.0

### New Features

- **S7 Object System**: Migrated `MS_Model`, `MS_Simul`,
  `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul` to validated S7
  classes
  ([`S7::new_class()`](https://rconsortium.github.io/S7/reference/new_class.html))
  with full `@` property compatibility.
- **Multivariate & MS-VAR Support**: Added
  [`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md),
  [`ms_simulate_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate_mv.md),
  [`ms_forecast_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast_mv.md)
  (with diagonal or full Cholesky-parameterized regime covariance
  matrices), and the
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)
  wrapper for MS-AR and MS-VAR models.
- **GED Distribution, Optional Switching & Constraints**: Added
  Generalized Error Distribution (`dist = "GED"`), optional
  homoskedastic/non-switching variance (`switching_sigma = FALSE`) and
  distribution parameters (`switching_dist = FALSE`), fixed-parameter
  constraints (`const_coeff`), selectable optimizers (`"BFGS"`,
  `"Nelder-Mead"`, `"nlminb"`), OPG/BHHH standard errors
  (`std_method = "opg"`), transition probability SEs (`Coeff_Std$P`),
  and the Hamilton (1989) `gnp_hamilton` dataset.
- **Modern Snake-Case & Formula API**: Added
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  (supporting standard R `formula` + `data` and a `switching` formula),
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md),
  [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md),
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md),
  and
  [`ms_loglik()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_loglik.md).
  Legacy functions
  ([`MS_Regress_Fit()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Fit.md),
  [`MS_Regress_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Simul.md),
  [`MS_Regress_For()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_For.md),
  [`MS_Regress_Lik()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Lik.md))
  are preserved as backward-compatible wrappers.
- **Standard Modeling Generics**: Added S7 methods for
  [`print()`](https://rdrr.io/r/base/print.html),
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
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).
- **Multi-Step Forecasting**: Extended forecasting via
  [`ms_forecast()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_forecast.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) to support
  `n_ahead >= 1` horizons with both matrix and `data.frame` inputs,
  returning `condMean`, `condStd`, and `stateProb`.
- **Multi-Start Optimization**: Added `n_starts` to
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  and
  [`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md)
  to guard against local optima.
- **CLI Formatting & Diagnostics**: Standardized all printed output and
  validation errors on `cli` (`cli_fmt()`, `cli_h1()`, `cli_bullets()`,
  `cli_alert_*()`, `cli_abort()`).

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

- Fixed
  [`MS_Regress_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Simul.md)
  referencing an undefined `S` variable instead of `Coeff$S`.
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

- Initial release providing
  [`MS_Regress_Fit()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Fit.md),
  [`MS_Regress_Simul()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Simul.md),
  [`MS_Regress_For()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_For.md),
  [`MS_Regress_Lik()`](https://msperlin.github.io/fMarkovSwitching/reference/MS_Regress_Lik.md),
  S4 classes `MS_Model` and `MS_Simul`, and sample datasets `dep` and
  `indep`.
