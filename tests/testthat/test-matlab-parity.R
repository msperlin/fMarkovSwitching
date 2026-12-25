test_that("GED log-likelihood with K = 0.5 matches Normal log-likelihood exactly", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  d <- as.matrix(dep[1:80])
  x_s <- as.matrix(indep[1:80, 1, drop = FALSE])
  x_ns <- as.matrix(indep[1:80, 2:3, drop = FALSE])
  S <- c(1, 0, 0)

  param_norm <- c(0.03, 0.015, 0.4, 0.1, 0.001, -0.001, 0.9, 0.1)
  param_ged <- c(0.03, 0.015, 0.4, 0.1, 0.001, -0.001, 0.5, 0.5, 0.9, 0.1)

  ll_norm <- ms_loglik(param_norm, d, x_s, x_ns, k = 2, S = S, dist = "Normal", type = "optim")
  ll_ged <- ms_loglik(param_ged, d, x_s, x_ns, k = 2, S = S, dist = "GED", type = "optim")

  expect_equal(ll_ged, ll_norm, tolerance = 1e-10)
})

test_that("GED simulation, fitting, switching_dist = FALSE, and printing work", {
  set.seed(123)
  P <- matrix(c(0.88, 0.12, 0.12, 0.88), 2, 2)
  coeff <- list(
    P = P, S = c(1, 0),
    nS_param = matrix(0.5, 1, 1),
    S_param = matrix(c(0.3, -0.3), 1, 2),
    sigma = matrix(c(0.04, 0.01), 1, 2),
    K = matrix(c(0.6, 0.4), 1, 2)
  )
  sim <- ms_simulate(nr = 150, coeff = coeff, k = 2, dist = "GED")
  expect_true(S7::S7_inherits(sim, MS_Simul))
  expect_equal(sim@distrib, "GED")
  expect_true(all(is.finite(sim@dep)))
  expect_true(any(grepl("GED shape", capture.output(print(sim)))))

  fit_ged <- ms_fit_matrix(sim@dep, sim@indep, S = c(1, 0), k = 2, dist = "GED")
  expect_true(S7::S7_inherits(fit_ged, MS_Model))
  expect_equal(fit_ged@distrib, "GED")
  expect_equal(fit_ged@nParameter, 9)
  expect_true("K" %in% names(fit_ged@Coeff))
  expect_true(all(fit_ged@Coeff$K > 0))
  expect_true(any(grepl("GED shape", capture.output(print(summary(fit_ged))))))

  # Non-switching GED shape parameter reduces nParameter by 1
  fit_ged_shared <- ms_fit_matrix(sim@dep, sim@indep, S = c(1, 0), k = 2,
                                  dist = "GED", switching_dist = FALSE)
  expect_equal(fit_ged_shared@nParameter, 8)
  expect_equal(fit_ged_shared@Coeff$K[1, 1], fit_ged_shared@Coeff$K[1, 2])
})

test_that("Homoskedastic regimes (switching_sigma = FALSE), OPG SEs, and Hamilton GNP work", {
  e <- new.env()
  data("gnp_hamilton", package = "markovswitch", envir = e)
  expect_length(e$gnp_hamilton, 136)

  gnp_growth <- 100 * diff(e$gnp_hamilton) / e$gnp_hamilton[-length(e$gnp_hamilton)]
  df <- data.frame(g = gnp_growth)

  fit_ham <- ms_fit(
    g ~ 1, data = df, switching = ~ 1, k = 2,
    dist = "Normal", switching_sigma = FALSE, std_method = "opg"
  )
  expect_true(S7::S7_inherits(fit_ham, MS_Model))
  expect_equal(fit_ham@std_method, "opg")
  expect_equal(fit_ham@nParameter, 5) # 1 sigma + 2 means + 2 free P
  expect_equal(fit_ham@Coeff$sigma[1, 1], fit_ham@Coeff$sigma[1, 2])
  expect_true(is.matrix(fit_ham@Coeff_Std$P))
  expect_equal(dim(fit_ham@Coeff_Std$P), c(2, 2))
  expect_true(all(is.finite(fit_ham@Coeff_Std$P) & fit_ham@Coeff_Std$P > 0))
  # For 2-regime column-stochastic P, SE(p_{2j}) == SE(p_{1j}) by Delta method
  expect_equal(fit_ham@Coeff_Std$P[1, ], fit_ham@Coeff_Std$P[2, ], tolerance = 1e-6)
})

test_that("Constrained estimation (const_coeff) holds fixed parameters exact", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  const <- list(
    indep_S = matrix(c(0, NA), nrow = 1, ncol = 2),
    sigma = c(0.03, NA),
    P = matrix(c(0.95, 0.05, NA, NA), nrow = 2, ncol = 2)
  )

  fit <- ms_fit_matrix(dep[1:120], indep[1:120, ], S = c(1, 0, 0), k = 2, const_coeff = const)
  expect_true(S7::S7_inherits(fit, MS_Model))
  expect_equal(fit@nParameter, 5) # 8 - 3 fixed
  expect_equal(fit@Coeff$indep_S[1, 1], 0)
  expect_equal(fit@Coeff$sigma[1, 1], 0.03)
  expect_equal(fit@Coeff$P[, 1], c(0.95, 0.05))
  expect_equal(fit@Coeff_Std$sigma[1, 1], 0)
  expect_equal(fit@Coeff_Std$P[, 1], c(0, 0))
})

test_that("Selectable optimizers (BFGS, Nelder-Mead, nlminb) all converge", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  d <- dep[1:100]
  x <- indep[1:100, ]

  f_bfgs <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "BFGS")
  f_nm <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "Nelder-Mead",
                        control = list(maxit = 5000L))
  f_nlminb <- ms_fit_matrix(d, x, S = c(1, 0, 0), k = 2, optimizer = "nlminb")

  expect_equal(f_bfgs@optimizer, "BFGS")
  expect_equal(f_nm@optimizer, "Nelder-Mead")
  expect_equal(f_nlminb@optimizer, "nlminb")
  expect_true(is.finite(f_bfgs@LL))
  expect_true(is.finite(f_nm@LL))
  expect_true(is.finite(f_nlminb@LL))
  expect_equal(f_nlminb@LL, f_bfgs@LL, tolerance = 1e-2)
})

test_that("Multivariate MS simulation, fitting (diag & full cov), forecasting, and methods work", {
  set.seed(42)
  P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)
  coeff <- list(
    P = P,
    S = list(c(1, 0), c(1)),
    nS_param = list(matrix(0.5, 1, 1), matrix(numeric(0), 0, 1)),
    S_param = list(matrix(c(0.5, -0.5), 1, 2), matrix(c(-0.4, 0.4), 1, 2)),
    covMat = list(
      matrix(c(0.04, 0.01, 0.01, 0.04), 2, 2),
      matrix(c(0.25, 0.05, 0.05, 0.25), 2, 2)
    )
  )

  sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
  expect_true(S7::S7_inherits(sim, MS_MV_Simul))
  expect_equal(dim(sim), c(nr = 150, nEq = 2, k = 2))
  expect_equal(dim(sim@dep), c(150, 2))
  expect_true(any(grepl("Simulated Multivariate", capture.output(print(sim)))))

  fit_diag <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
  fit_full <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = FALSE, std_method = "opg")

  expect_true(S7::S7_inherits(fit_diag, MS_MV_Model))
  expect_true(S7::S7_inherits(fit_full, MS_MV_Model))
  expect_equal(fit_full@nParameter, fit_diag@nParameter + 2) # 1 off-diag cov per regime
  expect_equal(dim(fit_full), c(nr = 150, nEq = 2, nParameter = fit_full@nParameter, k = 2))

  # Generics on MS_MV_Model
  expect_s3_class(logLik(fit_full), "logLik")
  expect_true(is.finite(AIC(fit_full)))
  expect_true(is.finite(BIC(fit_full)))
  expect_true(is.numeric(coef(fit_full)) && !is.null(names(coef(fit_full))))
  expect_identical(coef(fit_full, as_list = TRUE), fit_full@Coeff)
  expect_equal(dim(fitted(fit_full)), c(150, 2))
  expect_equal(fitted(fit_full) + residuals(fit_full), sim@dep, tolerance = 1e-10)
  expect_true(S7::S7_inherits(summary(fit_full), MS_Model_Summary))
  expect_true(any(grepl("Multivariate Markov Switching", capture.output(print(fit_full)))))

  # Multi-step multivariate forecast
  new_x <- list(matrix(c(1, 0.5), nrow = 1), matrix(1, nrow = 1))
  fc <- predict(fit_full, newdata = new_x, n_ahead = 3L)
  expect_named(fc, c("condMean", "condStd", "condCov", "stateProb"))
  expect_equal(dim(fc$condMean), c(3, 2))
  expect_equal(dim(fc$condStd), c(3, 2))
  expect_length(fc$condCov, 3)
  expect_equal(rowSums(fc$stateProb), rep(1, 3), tolerance = 1e-10)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(sim))
  expect_no_error(plot(fit_full))

  skip_if_not_installed("ggplot2")
  expect_s3_class(ggplot2::autoplot(fit_full), "ggplot")
})

test_that("ms_var_fit supports both univariate MS-AR and multivariate MS-VAR", {
  data(gnp_hamilton, package = "markovswitch")
  gnp_growth <- 100 * diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]

  fit_ar <- ms_var_fit(gnp_growth, n_lag = 1L, k = 2L, intercept = TRUE)
  expect_true(S7::S7_inherits(fit_ar, MS_Model))
  expect_true(isTRUE(fit_ar@sizeModel$is_var))
  expect_equal(fit_ar@sizeModel$n_lag, 1L)
  expect_equal(fit_ar@sizeModel$nr, length(gnp_growth) - 1L)

  set.seed(77)
  Y <- cbind(y1 = rnorm(120), y2 = rnorm(120))
  fit_var <- ms_var_fit(Y, n_lag = 1L, k = 2L, intercept = TRUE, diag_cov = TRUE)
  expect_true(S7::S7_inherits(fit_var, MS_MV_Model))
  expect_true(isTRUE(fit_var@sizeModel$is_var))
  expect_equal(fit_var@sizeModel$n_lag, 1L)
  expect_true(any(grepl("VAR\\(1\\)", capture.output(print(fit_var)))))
})
