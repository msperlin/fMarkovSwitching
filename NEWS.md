# fMarkovSwitching 2.0.0

## New Features

* **S7 Object System**: Migrated `MS_Model`, `MS_Simul`, and `MS_Model_Summary` to validated S7 classes (`S7::new_class()`) with full `@` property compatibility.
* **Modern Snake-Case & Formula API**: Added `ms_fit()` (supporting standard R `formula` + `data` and a `switching` formula), `ms_fit_matrix()`, `ms_simulate()`, `ms_forecast()`, and `ms_loglik()`. Legacy functions (`MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`, `MS_Regress_Lik()`) are preserved as backward-compatible wrappers.
* **Standard Modeling Generics**: Added S7 methods for `print()`, `summary()`, `dim()`, `coef()`, `vcov()`, `fitted()`, `residuals()`, `logLik()`, `AIC()`, `BIC()`, `predict()`, `plot()`, and `ggplot2::autoplot()`.
* **Multi-Step Forecasting**: Extended forecasting via `ms_forecast()` and `predict()` to support `n_ahead >= 1` horizons with both matrix and `data.frame` inputs, returning `condMean`, `condStd`, and `stateProb`.
* **Multi-Start Optimization**: Added `n_starts` to `ms_fit()` and `ms_fit_matrix()` to guard against local optima.
* **CLI Formatting & Diagnostics**: Standardized all printed output and validation errors on `cli` (`cli_fmt()`, `cli_h1()`, `cli_bullets()`, `cli_alert_*()`, `cli_abort()`).

## Performance & Numerical Stability

* **C-Accelerated Core**: Implemented the log-space Hamilton filter (using log-sum-exp to prevent underflow), backward Kim (1994) smoother, and Markov state simulator in C (`src/hamilton_filter.c`) with zero external C/C++ build dependencies.
* **Unconstrained Reparameterization**: Replaced the defunct `Rdonlp2` dependency with unconstrained `stats::optim(..., method = "BFGS")` over log-transformed standard deviations, log-shifted degrees of freedom (`v > 1`), and column-wise softmax transition probabilities.

## Bug Fixes

* Fixed `MS_Regress_Simul()` referencing an undefined `S` variable instead of `Coeff$S`.
* Fixed Student-t degrees-of-freedom indexing (`v` and `v_Std`) for models with `k > 2` regimes.
* Fixed all-switching models (`n_nS == 0`) failing during parameter unpacking and `upper` bound construction.
* Eliminated `.GlobalEnv` side effects during estimation and restored `graphics::par()` state in `plot()` methods.
* Fixed non-UTF-8 (Windows-1252) characters in source and documentation files.

## Infrastructure & Documentation

* Migrated documentation and `NAMESPACE` generation to `roxygen2`.
* Added a comprehensive `testthat` (edition 3) test suite, an introductory vignette (`vignettes/introduction.Rmd`), `README.md`, `.Rbuildignore`, `.gitignore`, and GitHub Actions `R-CMD-check` CI.

# fMarkovSwitching 1.0

* Initial release providing `MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`, `MS_Regress_Lik()`, S4 classes `MS_Model` and `MS_Simul`, and sample datasets `dep` and `indep`.
