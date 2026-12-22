test_that("Missing-value (NA) handling works in Hamilton filter, ms_fit, and EM", {
  data(dep)
  data(indep)
  y <- dep[1:150]
  X <- indep[1:150, ]
  y_na <- y
  y_na[c(20, 50, 51, 100)] <- NA_real_

  fit_bfgs <- ms_fit_matrix(y_na, X, S = c(1, 0, 0), k = 2, optimizer = "BFGS")
  expect_true(S7::S7_inherits(fit_bfgs, MS_Model))
  expect_true(is.finite(fit_bfgs@LL))
  expect_equal(stats::nobs(fit_bfgs), 146L)
  expect_true(all(is.finite(fit_bfgs@filtProb)))
  expect_true(all(is.finite(fit_bfgs@smoothProb)))
  # At missing observations, filtered probabilities equal predicted probabilities
  expect_equal(fit_bfgs@filtProb[20, ], fit_bfgs@predProb[20, ], tolerance = 1e-10)
  expect_equal(fit_bfgs@filtProb[50, ], fit_bfgs@predProb[50, ], tolerance = 1e-10)

  fit_em <- ms_fit_matrix(y_na, X, S = c(1, 0, 0), k = 2, optimizer = "EM")
  expect_true(is.finite(fit_em@LL))
  expect_equal(fit_em@filtProb[100, ], fit_em@predProb[100, ], tolerance = 1e-10)

  # Formula interface also preserves NAs in dep
  df_na <- data.frame(y = y_na, x1 = X[, 2], x2 = X[, 3])
  fit_f <- ms_fit(y ~ x1 + x2, data = df_na, switching = ~ 1, k = 2)
  expect_equal(stats::nobs(fit_f), 146L)
  expect_equal(nrow(fit_f@filtProb), 150L)
})

test_that("Sandwich (QML) standard errors, confint(), and nobs() work on univariate and MV models", {
  data(dep)
  data(indep)
  fit_sand <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2,
                            std_method = "sandwich")
  expect_equal(fit_sand@std_method, "sandwich")
  expect_true(all(is.finite(fit_sand@Coeff_Std$sigma)))
  expect_true(all(fit_sand@Coeff_Std$sigma > 0))
  expect_equal(stats::nobs(fit_sand), 150L)

  ci <- stats::confint(fit_sand, level = 0.95)
  expect_true(is.matrix(ci))
  expect_equal(ncol(ci), 2L)
  expect_equal(colnames(ci), c("2.5 %", "97.5 %"))
  expect_true(all(ci[, 1] <= ci[, 2], na.rm = TRUE))

  ci_sub <- stats::confint(fit_sand, parm = c("sigma [R1]", "sigma [R2]"), level = 0.90)
  expect_equal(nrow(ci_sub), 2L)
  expect_equal(colnames(ci_sub), c("5.0 %", "95.0 %"))

  # Multivariate sandwich + confint + nobs
  set.seed(123)
  P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)
  coeff <- list(
    P = P, S = list(c(1), c(1)),
    nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
    S_param = list(matrix(c(0.5, -0.5), 1, 2), matrix(c(-0.3, 0.4), 1, 2)),
    covMat = list(diag(c(0.04, 0.04)), diag(c(0.25, 0.25)))
  )
  sim_mv <- ms_simulate_mv(nr = 120, coeff = coeff, k = 2)
  fit_mv <- ms_fit_mv(sim_mv@dep, sim_mv@indep, S = coeff$S, k = 2,
                      diag_cov = TRUE, std_method = "sandwich")
  expect_equal(fit_mv@std_method, "sandwich")
  expect_equal(stats::nobs(fit_mv), 120L)
  ci_mv <- stats::confint(fit_mv)
  expect_true(is.matrix(ci_mv) && ncol(ci_mv) == 2L)
})

test_that("ms_viterbi() decodes valid state paths for univariate, TVTP, MV, and ms_filter", {
  data(dep)
  data(indep)
  fit <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2)
  v <- ms_viterbi(fit)
  expect_type(v, "integer")
  expect_length(v, 150L)
  expect_true(all(v %in% 1:2))
  # Should agree strongly with marginal smoothed argmax
  smooth_arg <- apply(fit@smoothProb, 1L, which.max)
  expect_gt(mean(v == smooth_arg), 0.85)

  # Out-of-sample filtering
  oos <- ms_filter(fit, newdata = indep[151:200, ], dep = dep[151:200])
  expect_s3_class(oos, "ms_filter")
  expect_equal(nrow(oos$filtProb), 50L)
  expect_equal(nrow(oos$smoothProb), 50L)
  expect_true(is.finite(oos$LL))
  expect_length(ms_viterbi(oos), 50L)
  expect_output(print(oos), "Out-of-Sample")
})

test_that("ms_filter() works with formula-fitted models and preserves time_index", {
  data(sp500_monthly)
  df <- sp500_monthly[1:150, ]
  fit <- ms_fit(ret ~ 1, data = df, switching = ~ 1, k = 2, sort_regimes = "sigma")
  expect_s3_class(fit@time_index, "Date")
  expect_length(fit@time_index, 150L)

  oos <- ms_filter(fit, newdata = sp500_monthly[151:180, ])
  expect_s3_class(oos$time_index, "Date")
  expect_length(oos$time_index, 30L)
  expect_true(is.finite(oos$LL))

  # autoplot with type = "regimes"
  skip_if_not_installed("ggplot2")
  p <- ggplot2::autoplot(fit, type = "regimes", regime = 2)
  expect_s3_class(p, "ggplot")
})

test_that("ms_select() ranks k = 1:2 and distributions by BIC/ICL/AIC/HQIC", {
  data(dep)
  data(indep)
  df <- data.frame(y = dep[1:150], x1 = indep[1:150, 2], x2 = indep[1:150, 3])
  sel <- ms_select(y ~ x1 + x2, data = df, switching = ~ 1,
                   k = 1:2, dist = c("Normal", "t"), criterion = "ICL")
  expect_s3_class(sel, "ms_select")
  expect_equal(nrow(sel$table), 4L)
  expect_true(all(c("model", "k", "dist", "AIC", "BIC", "HQIC", "ICL", "RCM") %in% names(sel$table)))
  expect_true(all(diff(sel$table$ICL) >= -1e-8))
  expect_true(all(sel$table$ICL >= sel$table$BIC - 1e-8))
  expect_output(print(sel), "Model Selection")
})

test_that("ms_pit() and ms_spec_tests() work for Normal, t, and GED models", {
  data(dep)
  data(indep)
  fit_n <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2, dist = "Normal")
  pit_n <- ms_pit(fit_n)
  expect_s3_class(pit_n, "ms_pit")
  expect_length(pit_n$pit, 150L)
  expect_true(all(pit_n$pit > 0 & pit_n$pit < 1))
  expect_true(is.finite(pit_n$ks_test$p.value))
  expect_output(print(pit_n), "PIT Diagnostics")

  spec <- ms_spec_tests(fit_n, lags = 4L)
  expect_s3_class(spec, "ms_spec_tests")
  expect_equal(nrow(spec$table), 5L)
  expect_true(all(is.finite(spec$table$statistic)))
  expect_true(all(spec$table$p_value >= 0 & spec$table$p_value <= 1))
  expect_output(print(spec), "Specification Tests")

  fit_ged <- ms_fit_matrix(dep[1:120], indep[1:120, ], S = c(1, 0, 0), k = 2,
                           dist = "GED", switching_dist = FALSE)
  pit_ged <- ms_pit(fit_ged)
  expect_true(all(pit_ged$pit > 0 & pit_ged$pit < 1))
})

test_that("ms_forecast() computes mixture quantiles, VaR, ES, and ms_score() evaluates OOS", {
  data(dep)
  data(indep)
  fit <- ms_fit_matrix(dep[1:180], indep[1:180, ], S = c(1, 0, 0), k = 2, dist = "Normal")
  fc <- ms_forecast(fit, newdata = indep[181:185, ], n_ahead = 5L,
                    quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
  expect_true(!is.null(fc$quantiles))
  expect_equal(dim(fc$quantiles), c(5L, 3L))
  expect_true(all(fc$quantiles[, 1] < fc$quantiles[, 2] & fc$quantiles[, 2] < fc$quantiles[, 3]))
  expect_true(!is.null(fc$VaR) && !is.null(fc$ES))
  # Expected Shortfall in left tail must be <= VaR
  expect_true(all(fc$ES <= fc$VaR + 1e-8))
  expect_equal(as.numeric(fc$VaR), as.numeric(fc$quantiles[, 1]), tolerance = 1e-6)

  sc <- ms_score(fit, newdata = indep[181:220, ], dep = dep[181:220])
  expect_s3_class(sc, "ms_score")
  expect_equal(sc$n_obs, 40L)
  expect_true(is.finite(sc$log_score))
  expect_true(is.finite(sc$crps) && sc$crps >= 0)
  expect_true(is.finite(sc$rmse) && sc$rmse >= 0)
  expect_output(print(sc), "Out-of-Sample Predictive Score")
})
