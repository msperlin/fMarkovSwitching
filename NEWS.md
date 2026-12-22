# fMarkovSwitching 2.0.0

## New Features

* **S7 Object System & Tidy Generics**: Migrated `MS_Model`, `MS_Simul`, `MS_Model_Summary`, `MS_MV_Model`, and `MS_MV_Simul` to validated S7 classes (`S7::new_class()`) with full `@` property compatibility, standard R modeling generics, and `generics::tidy()`, `generics::glance()`, and `generics::augment()`.
* **Multivariate & MS-VAR Support**: Added `ms_fit_mv()`, `ms_simulate_mv()`, `ms_forecast_mv()` (with diagonal or full Cholesky-parameterized regime covariance matrices and Delta-method SEs), and the `ms_var_fit()` wrapper for Krolzig-style MS-AR and MS-VAR models (`switching = "all"`, `"intercept"`, `"ar"`) with dynamic recursive and Monte Carlo multi-step forecasting.
* **EM Algorithm & TVTP**: Added closed-form Baum-Welch EM estimation (`optimizer = "EM"`) and hybrid EM warm-start (`optimizer = "EM-BFGS"`), plus Time-Varying Transition Probabilities (`tvtp` formula / `tvtp_indep`) with C-accelerated filtering and smoothing.
* **Diagnostics & Regime Ordering**: Added Ang & Bekaert's (2002) Regime Classification Measure (`ms_rcm()`), parametric bootstrap Likelihood Ratio Test (`ms_lr_test()`), and regime label ordering (`ms_order_regimes()` / `sort_regimes`).
* **Ergodic Filter Initialization, Law of Total Variance & Delta-Method SEs**: Updated the C Hamilton filter to initialize from ergodic (or custom) probabilities and include $t = 1$ in the log-likelihood; updated conditional standard deviations and covariances to include between-regime variance via the Law of Total Variance; switched SE calculation to unconstrained Hessian/OPG with Delta-method transformation (providing SEs for all entries of `P` and `MS_MV_Model`); added `type = "predicted"` / `"smoothed"` to `fitted()` and `type = "predicted"` / `"standardized"` to `residuals()`.
* **GED Distribution, Optional Switching & Constraints**: Added Generalized Error Distribution (`dist = "GED"`), optional homoskedastic/non-switching variance (`switching_sigma = FALSE`) and distribution parameters (`switching_dist = FALSE`), fixed-parameter constraints (`const_coeff`), selectable optimizers (`"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`, `"EM-BFGS"`), OPG/BHHH standard errors (`std_method = "opg"`), and classic macro/finance datasets (`gnp_hamilton`, `fx_engel_hamilton`, `us_macro`, `sp500_monthly`).
* **Modern Snake-Case & Formula API**: Added `ms_fit()` (supporting standard R `formula` + `data`, `switching`, and `tvtp` formulas), `ms_fit_matrix()`, `ms_simulate()`, `ms_forecast()`, and `ms_loglik()`. Legacy functions (`MS_Regress_Fit()`, `MS_Regress_Simul()`, `MS_Regress_For()`, `MS_Regress_Lik()`) are preserved as backward-compatible wrappers.
* **Multi-Start Optimization**: Added `n_starts`, optional Unix `parallel = TRUE`, and `cli` progress bars (`progress = TRUE`) to guard against local optima.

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
