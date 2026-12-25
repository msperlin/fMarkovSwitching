# Comprehensive tests for Fernandez-Steel skewed distributions (sNormal, st, sGED)

test_that("centered Fernandez-Steel innovations have empirical mean ~0 across sNormal, st, sGED", {
  set.seed(123)
  n_draw <- 8000L
  for (spec in list(
    list(dist = "sNormal", dp = NULL, skew = 1.6),
    list(dist = "st", dp = 6, skew = 0.65),
    list(dist = "sGED", dp = 0.65, skew = 1.5)
  )) {
    z <- ms_draw_univariate_innov(n_draw, dist = spec$dist, sigma_val = 1.0,
                                  dparam_val = spec$dp, skew_val = spec$skew)
    expect_true(all(is.finite(z)))
    expect_lt(abs(mean(z)), 0.08)
  }
})

test_that("sNormal, st, and sGED simulate, fit, forecast, select, print, summary, and tidy cleanly", {
  data(sp500_monthly)
  df <- sp500_monthly[1:140, ]
  P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)

  for (dist in c("sNormal", "st", "sGED")) {
    coeff <- list(
      P = P,
      S = c(1),
      nS_param = matrix(numeric(0), 0, 1),
      S_param = matrix(c(-0.5, 0.8), 1, 2),
      sigma = matrix(c(0.5, 1.5), 1, 2),
      skew = matrix(c(0.8, 1.3), 1, 2)
    )
    if (dist == "st") coeff$v <- matrix(c(5, 9), 1, 2)
    if (dist == "sGED") coeff$K <- matrix(c(0.45, 0.65), 1, 2)

    set.seed(42)
    sim <- ms_simulate(nr = 120, coeff = coeff, k = 2, dist = dist)
    expect_true(S7::S7_inherits(sim, MS_Simul))
    expect_identical(sim@distrib, dist)
    expect_true(all(is.finite(sim@dep)))

    fit <- ms_fit(ret ~ 1, data = df, k = 2, dist = dist, sort_regimes = "sigma",
                  control = list(maxit = 300L))
    expect_true(S7::S7_inherits(fit, MS_Model))
    expect_identical(fit@distrib, dist)
    expect_false(is.null(fit@Coeff$skew))
    expect_true(all(fit@Coeff$skew > 0))

    # Print, summary, and tidy include skewness
    out_p <- capture.output(print(fit))
    expect_true(any(grepl(dist, out_p, fixed = TRUE)))
    out_s <- capture.output(print(summary(fit)))
    expect_true(any(grepl("skew", out_s, ignore.case = TRUE)))

    if (requireNamespace("generics", quietly = TRUE)) {
      td <- generics::tidy(fit)
      expect_true(any(grepl("skew", td$term, ignore.case = TRUE)))
    }

    # Analytic forecast with quantiles, VaR, ES
    fc <- ms_forecast(fit, n_ahead = 2L, quantiles = c(0.05, 0.95), var_level = 0.05)
    expect_s3_class(fc, "ms_forecast")
    expect_true(all(is.finite(fc$condMean)))
    expect_true(all(is.finite(fc$VaR)))
    expect_true(all(fc$ES <= fc$VaR + 1e-6))

    # PIT works for all skewed distributions
    pit <- ms_pit(fit)
    expect_true(all(is.finite(pit$pit)))
    expect_true(all(pit$pit > 0 & pit$pit < 1))
  }

  # Dynamic MS-AR simulation forecast with skewed innovations
  fit_ar_st <- ms_var_fit(df$ret, n_lag = 1L, k = 2L, dist = "st",
                          control = list(maxit = 300L))
  set.seed(7)
  fc_sim <- ms_forecast(fit_ar_st, n_ahead = 3L, method = "simulate", n_sim = 60L)
  expect_s3_class(fc_sim, "ms_forecast")
  expect_true(all(is.finite(fc_sim$condMean)))
  expect_true(all(fc_sim$lower <= fc_sim$upper))

  # ms_select supports skewed distributions (including k = 1 single-regime baseline)
  sel <- ms_select(ret ~ 1, data = df, k = 1:2, dist = c("sNormal", "st", "sGED"),
                   control = list(maxit = 200L))
  expect_s3_class(sel, "ms_select")
  expect_equal(nrow(sel$table), 6L)
  expect_true(all(is.finite(sel$table$logLik)))
})
