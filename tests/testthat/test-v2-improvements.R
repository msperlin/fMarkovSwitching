test_that("Hamilton filter includes t=1 and supports ergodic, uniform, and custom init_prob", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  d <- as.matrix(dep[1:80])
  x_s <- as.matrix(indep[1:80, 1, drop = FALSE])
  x_ns <- as.matrix(indep[1:80, 2:3, drop = FALSE])
  S <- c(1, 0, 0)
  param <- c(0.03, 0.015, 0.4, 0.1, 0.005, -0.005, 0.9, 0.2)

  f_erg <- ms_loglik(param, d, x_s, x_ns, k = 2, S = S, dist = "Normal", type = "filtering", init_prob = "ergodic")
  f_uni <- ms_loglik(param, d, x_s, x_ns, k = 2, S = S, dist = "Normal", type = "filtering", init_prob = "uniform")
  f_cus <- ms_loglik(param, d, x_s, x_ns, k = 2, S = S, dist = "Normal", type = "filtering", init_prob = c(0.2, 0.8))

  # t=1 log_ft is non-zero and contributes to LL
  expect_true(f_erg$log_ft[1] != 0)
  expect_equal(sum(f_erg$log_ft), f_erg$LL, tolerance = 1e-10)
  expect_equal(f_uni$predProb[1, ], c(0.5, 0.5), tolerance = 1e-10)
  expect_equal(f_cus$predProb[1, ], c(0.2, 0.8), tolerance = 1e-10)

  # Ergodic stationary distribution for P = [[0.9, 0.2], [0.1, 0.8]] is (2/3, 1/3)
  expect_equal(f_erg$predProb[1, ], c(2 / 3, 1 / 3), tolerance = 1e-6)
  expect_false(isTRUE(all.equal(f_erg$LL, f_uni$LL)))
})

test_that("Input validation rejects NaN/Inf in dep and NA/NaN/Inf in indep", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  d_nan <- dep[1:60]
  d_nan[10] <- NaN
  expect_error(ms_fit_matrix(d_nan, indep[1:60, ], S = c(1, 0, 0), k = 2), "NaN")

  x_inf <- indep[1:60, ]
  x_inf[5, 2] <- Inf
  expect_error(ms_fit_matrix(dep[1:60], x_inf, S = c(1, 0, 0), k = 2), "infinite")

  Y_na <- cbind(dep[1:60], dep[1:60])
  Y_na[3, 1] <- NaN
  expect_error(ms_fit_mv(Y_na, indep[1:60, ], S = c(1, 0, 0), k = 2), "NaN")
})

test_that("fitted() and residuals() support predicted, smoothed, and standardized types", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  fit <- ms_fit_matrix(dep[1:120], indep[1:120, ], S = c(1, 0, 0), k = 2)
  f_filt <- fitted(fit, type = "filtered")
  f_pred <- fitted(fit, type = "predicted")
  f_sm <- fitted(fit, type = "smoothed")

  expect_length(f_pred, 120)
  expect_length(f_sm, 120)
  expect_false(isTRUE(all.equal(f_filt, f_pred)))

  r_resp <- residuals(fit, type = "response")
  r_pred <- residuals(fit, type = "predicted")
  r_std <- residuals(fit, type = "standardized")
  expect_equal(r_resp, dep[1:120] - f_filt, tolerance = 1e-10)
  expect_equal(r_pred, dep[1:120] - f_pred, tolerance = 1e-10)
  expect_true(all(is.finite(r_std)))
})

test_that("EM and EM-BFGS optimizers work for univariate and multivariate Normal models", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  d <- dep[1:150]
  x <- indep[1:150, ]

  f_bfgs <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "BFGS")
  f_em <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "EM")
  f_hyb <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "EM-BFGS")

  expect_equal(f_em@optimizer, "EM")
  expect_equal(f_hyb@optimizer, "EM-BFGS")
  expect_true(is.finite(f_em@LL))
  expect_true(is.finite(f_hyb@LL))
  expect_equal(f_hyb@LL, f_bfgs@LL, tolerance = 0.5)

  # Multivariate EM and EM-BFGS
  set.seed(10)
  P <- matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)
  coeff <- list(
    P = P, S = list(c(1), c(1)),
    nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
    S_param = list(matrix(c(0.6, -0.6), 1, 2), matrix(c(-0.5, 0.5), 1, 2)),
    covMat = list(diag(c(0.05, 0.05)), diag(c(0.3, 0.3)))
  )
  sim_mv <- ms_simulate_mv(120, coeff, k = 2)
  fit_mv_em <- ms_fit_mv(sim_mv@dep, sim_mv@indep, S = coeff$S, k = 2, optimizer = "EM")
  fit_mv_hyb <- ms_fit_mv(sim_mv@dep, sim_mv@indep, S = coeff$S, k = 2, optimizer = "EM-BFGS")
  expect_true(is.finite(fit_mv_em@LL))
  expect_true(is.finite(fit_mv_hyb@LL))
  expect_true(length(fit_mv_hyb@Coeff_Std) > 0)
  expect_true(any(grepl("Regression Coefficients", capture.output(print(fit_mv_hyb)))))
})

test_that("Time-Varying Transition Probabilities (TVTP) fit, print, and forecast work", {
  set.seed(123)
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 120
  df <- data.frame(
    y = dep[1:nr],
    x1 = indep[1:nr, 2],
    x2 = indep[1:nr, 3],
    z1 = rnorm(nr)
  )

  fit_tvtp <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, tvtp = ~ z1, k = 2)
  expect_true(S7::S7_inherits(fit_tvtp, MS_Model))
  expect_true(isTRUE(fit_tvtp@sizeModel$has_tvtp))
  expect_equal(dim(fit_tvtp@Coeff$P_t), c(2, 2, nr))
  expect_named(fit_tvtp@Coeff$tvtp, c("From R1", "From R2"))
  expect_equal(rowSums(fit_tvtp@smoothProb), rep(1, nr), tolerance = 1e-6)
  expect_true(any(grepl("TVTP Logit Coefficients", capture.output(print(fit_tvtp)))))

  new_df <- data.frame(x1 = c(0.1, -0.2), x2 = c(0.3, 0.1), z1 = c(0.5, -0.5))
  fc <- predict(fit_tvtp, newdata = new_df, n_ahead = 2L)
  expect_equal(dim(fc$condMean), c(2, 1))
  expect_equal(rowSums(fc$stateProb), c(1, 1), tolerance = 1e-10)
})

test_that("ms_order_regimes() and sort_regimes consistently permute regimes", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  fit <- ms_fit_matrix(dep[1:120], indep[1:120, ], S = c(1, 0, 0), k = 2, sort_regimes = "sigma")
  expect_lte(fit@Coeff$sigma[1, 1], fit@Coeff$sigma[1, 2])

  fit_desc <- ms_order_regimes(fit, by = "sigma", decreasing = TRUE)
  expect_gte(fit_desc@Coeff$sigma[1, 1], fit_desc@Coeff$sigma[1, 2])
  expect_equal(fit_desc@smoothProb[, 1], fit@smoothProb[, 2], tolerance = 1e-10)
  expect_equal(fit_desc@Coeff$P[1, 1], fit@Coeff$P[2, 2], tolerance = 1e-10)
})

test_that("ms_var_fit switching options and dynamic forecasting (analytic & simulate) work", {
  data(gnp_hamilton, package = "fMarkovSwitching")
  g <- 100 * diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]

  fit_msi <- ms_var_fit(g, n_lag = 2L, k = 2L, switching = "intercept", switching_sigma = FALSE)
  expect_equal(fit_msi@sizeModel$S, c(1, 0, 0))
  expect_equal(fit_msi@Coeff$sigma[1, 1], fit_msi@Coeff$sigma[1, 2])

  fc_ana <- predict(fit_msi, n_ahead = 4L, method = "analytic")
  expect_equal(dim(fc_ana$condMean), c(4, 1))
  expect_equal(dim(fc_ana$condStd), c(4, 1))
  expect_equal(rowSums(fc_ana$stateProb), rep(1, 4), tolerance = 1e-10)

  set.seed(5)
  fc_sim <- predict(fit_msi, n_ahead = 4L, method = "simulate", n_sim = 100L)
  expect_named(fc_sim, c("condMean", "condStd", "stateProb", "lower", "upper"))
  expect_true(all(fc_sim$lower <= fc_sim$upper))

  # Multivariate MS-VAR dynamic forecast
  set.seed(77)
  Y <- cbind(y1 = rnorm(100), y2 = rnorm(100))
  fit_var <- ms_var_fit(Y, n_lag = 1L, k = 2L, switching = "intercept", diag_cov = TRUE)
  expect_equal(fit_var@sizeModel$S[[1]], c(1, 0, 0))

  fc_var_ana <- predict(fit_var, n_ahead = 3L, method = "analytic")
  expect_equal(dim(fc_var_ana$condMean), c(3, 2))
  expect_length(fc_var_ana$condCov, 3)

  fc_var_sim <- predict(fit_var, n_ahead = 3L, method = "simulate", n_sim = 80L)
  expect_equal(dim(fc_var_sim$lower), c(3, 2))
  expect_true(all(fc_var_sim$lower <= fc_var_sim$upper))
})

test_that("Diagnostics ms_rcm() and ms_lr_test() work", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  fit <- ms_fit_matrix(dep[1:100], indep[1:100, ], S = c(1, 0, 0), k = 2)
  rcm <- ms_rcm(fit)
  expect_true(is.numeric(rcm) && rcm >= 0 && rcm <= 100)

  lr <- ms_lr_test(fit, n_boot = 5L, seed = 42)
  expect_s3_class(lr, "ms_lr_test")
  expect_true(lr$statistic >= 0)
  expect_true(lr$p_value > 0 && lr$p_value <= 1)
  expect_true(any(grepl("Bootstrap LR Test", capture.output(print(lr)))))
})

test_that("generics::tidy(), glance(), and augment() work on MS_Model and MS_MV_Model", {
  skip_if_not_installed("generics")
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  fit <- ms_fit_matrix(dep[1:100], indep[1:100, ], S = c(1, 0, 0), k = 2)
  td <- generics::tidy(fit)
  gl <- generics::glance(fit)
  ag <- generics::augment(fit)

  expect_s3_class(td, "data.frame")
  expect_true(all(c("term", "regime", "estimate", "std.error", "statistic", "p.value") %in% names(td)))
  expect_equal(nrow(gl), 1)
  expect_true(all(c("logLik", "AIC", "BIC", "rcm") %in% names(gl)))
  expect_equal(nrow(ag), 100)
  expect_true(all(c(".fitted", ".fitted_pred", ".std_resid", ".state", ".prob_smooth_1") %in% names(ag)))

  set.seed(11)
  Y <- cbind(y1 = rnorm(80), y2 = rnorm(80))
  fit_var <- ms_var_fit(Y, n_lag = 1L, k = 2L, diag_cov = TRUE)
  expect_s3_class(generics::tidy(fit_var), "data.frame")
  expect_equal(nrow(generics::glance(fit_var)), 1)
  expect_equal(nrow(generics::augment(fit_var)), 79)
})
