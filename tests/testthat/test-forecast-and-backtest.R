# Tests for dynamic MS-AR/MS-VAR/MSM-AR forecasting, ms_forecast S3 class, and ms_backtest

test_that("dynamic MS-AR and MS-VAR analytic multi-step variance matches Monte Carlo simulation", {
  data(gnp_hamilton)
  g <- 100 * diff(log(gnp_hamilton))
  fit_ar <- ms_var_fit(g, n_lag = 2L, k = 2L, switching = "intercept", switching_sigma = TRUE)

  fc_ana <- ms_forecast(fit_ar, n_ahead = 4L, method = "analytic")
  expect_s3_class(fc_ana, "ms_forecast")
  set.seed(123)
  fc_mc <- ms_forecast(fit_ar, n_ahead = 4L, method = "simulate", n_sim = 2500L)
  expect_s3_class(fc_mc, "ms_forecast")

  expect_equal(as.numeric(fc_ana$condMean), as.numeric(fc_mc$condMean), tolerance = 0.08)
  expect_equal(as.numeric(fc_ana$condStd), as.numeric(fc_mc$condStd), tolerance = 0.08)

  # Multivariate MS-VAR analytic vs MC parity
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_var <- ms_var_fit(Y[1:110, ], n_lag = 1L, k = 2L, switching = "intercept", diag_cov = FALSE)

  fc_var_ana <- ms_forecast(fit_var, n_ahead = 3L, method = "analytic")
  expect_s3_class(fc_var_ana, "ms_forecast")
  set.seed(456)
  fc_var_mc <- ms_forecast(fit_var, n_ahead = 3L, method = "simulate", n_sim = 2000L)
  expect_equal(fc_var_ana$condMean, fc_var_mc$condMean, tolerance = 0.12)
  expect_equal(fc_var_ana$condStd, fc_var_mc$condStd, tolerance = 0.12)
})

test_that("exact MSM-AR forecasting works (analytic & simulate) and auto-newdata works for intercept-only", {
  data(gnp_hamilton)
  g <- 100 * diff(log(gnp_hamilton))
  set.seed(42)
  fit_msm <- ms_var_fit(g, n_lag = 2L, k = 2L, type = "MSM", switching_sigma = FALSE)

  fc_msm_ana <- ms_forecast(fit_msm, n_ahead = 4L, method = "analytic")
  expect_s3_class(fc_msm_ana, "ms_forecast")
  expect_equal(dim(fc_msm_ana$condMean), c(4L, 1L))
  expect_true(all(is.finite(fc_msm_ana$condMean)))
  expect_true(all(is.finite(fc_msm_ana$condStd) & fc_msm_ana$condStd > 0))
  expect_equal(rowSums(fc_msm_ana$stateProb), rep(1, 4L), tolerance = 1e-10)

  set.seed(7)
  fc_msm_sim <- ms_forecast(fit_msm, n_ahead = 4L, method = "simulate", n_sim = 1500L)
  expect_equal(as.numeric(fc_msm_ana$condMean), as.numeric(fc_msm_sim$condMean), tolerance = 0.12)
  expect_equal(as.numeric(fc_msm_ana$condStd), as.numeric(fc_msm_sim$condStd), tolerance = 0.12)

  # Auto-newdata for intercept-only model
  data(sp500_monthly)
  fit_int <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2L)
  fc_auto <- ms_forecast(fit_int, n_ahead = 3L, var_level = 0.05)
  expect_s3_class(fc_auto, "ms_forecast")
  expect_equal(dim(fc_auto$condMean), c(3L, 1L))
  expect_output(print(fc_auto), "Forecast")
})

test_that("ms_backtest supports rolling & expanding windows, warm-start, HAC/HLN DM, and ES backtests", {
  data(sp500_monthly)
  df <- sp500_monthly[1:130, ]

  bt_roll <- ms_backtest(
    ret ~ 1, data = df, k = 2L, dist = "Normal",
    window_type = "rolling", init_window = 100L, refit_every = 15L,
    var_level = 0.05, benchmark = TRUE
  )
  expect_s3_class(bt_roll, "ms_backtest")
  expect_identical(bt_roll$window_type, "rolling")
  expect_equal(nrow(bt_roll$forecasts), 30L)
  expect_true(is.list(bt_roll$es_tests))
  expect_true(all(c("mcneil_frey_p", "acerbi_szekely_z2") %in% names(bt_roll$es_tests)))
  expect_true(is.finite(bt_roll$comparison$dm_p))
  expect_true(is.finite(bt_roll$comparison$ag_p))
  expect_output(print(bt_roll), "Backtest")

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(bt_roll))

  # Expanding window with benchmark = FALSE
  bt_exp <- ms_backtest(
    ret ~ 1, data = df, k = 2L, dist = "Normal",
    window_type = "expanding", init_window = 105L, refit_every = 25L,
    var_level = 0.05, benchmark = FALSE
  )
  expect_s3_class(bt_exp, "ms_backtest")
  expect_null(bt_exp$comparison)
  expect_equal(nrow(bt_exp$forecasts), 25L)
})
