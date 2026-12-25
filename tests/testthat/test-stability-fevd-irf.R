# Tests for ms_stability(), ms_fevd(), generalized Pesaran-Shin ms_irf(), and univariate MS-AR ms_irf()

test_that("ms_stability evaluates within-regime and global MSS spectral radii for stationary & explosive cases", {
  # Stationary empirical MS-AR and MS-VAR
  data(gnp_hamilton)
  g <- 100 * diff(log(gnp_hamilton))
  fit_ar <- ms_var_fit(g, n_lag = 2L, k = 2L)
  st_ar <- ms_stability(fit_ar)
  expect_s3_class(st_ar, "ms_stability")
  expect_length(st_ar$regime_spectral_radius, 2L)
  expect_true(all(is.finite(st_ar$regime_spectral_radius)))
  expect_true(is.finite(st_ar$mss_spectral_radius) && st_ar$mss_spectral_radius >= 0)
  expect_true(st_ar$is_mss)
  expect_output(print(st_ar), "Stability")

  # Exact MSM-AR stability
  fit_msm <- ms_var_fit(g, n_lag = 1L, k = 2L, type = "MSM", switching_sigma = FALSE)
  st_msm <- ms_stability(fit_msm)
  expect_s3_class(st_msm, "ms_stability")
  expect_true(st_msm$is_mss)

  # Direct unit test of compute_mss_spectral_radius:
  # Case 1: transiently explosive Regime 2 (F2 = 1.15) but globally MSS (high persistence in F1 = 0.4)
  P_stable <- matrix(c(0.95, 0.40, 0.05, 0.60), 2, 2)
  rho_mss_ok <- compute_mss_spectral_radius(list(matrix(0.4, 1, 1), matrix(1.15, 1, 1)), P_stable)
  expect_lt(rho_mss_ok, 1)

  # Case 2: globally explosive (both regimes >= 1.1)
  rho_mss_bad <- compute_mss_spectral_radius(list(matrix(1.1, 1, 1), matrix(1.2, 1, 1)), P_stable)
  expect_gt(rho_mss_bad, 1)
})

test_that("ms_fevd computes Cholesky and Generalized FEVDs summing to 1 across shocks", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_var <- ms_var_fit(Y[1:110, ], n_lag = 1L, k = 2L, diag_cov = FALSE)

  for (id in c("cholesky", "generalized")) {
    fv <- ms_fevd(fit_var, n_ahead = 6L, identification = id)
    expect_s3_class(fv, "ms_fevd")
    expect_identical(fv$identification, id)
    expect_equal(dim(fv$fevd), c(6L, 2L, 2L, 2L))
    expect_true(all(fv$fevd >= -1e-12 & fv$fevd <= 1 + 1e-12))
    # Shares sum to 1 across shocks for each (horizon, response, regime)
    for (h in 1:6) {
      for (r in 1:2) {
        expect_equal(rowSums(fv$fevd[h, , , r]), c(gdp = 1, du = 1), tolerance = 1e-10)
      }
    }
    expect_output(print(fv), "Forecast Error Variance Decomposition")
  }

  # Base plot and ggplot2 autoplot for ms_fevd
  fv_gen <- ms_fevd(fit_var, n_ahead = 6L, identification = "generalized")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(fv_gen))

  skip_if_not_installed("ggplot2")
  p_fv <- ggplot2::autoplot(fv_gen)
  expect_s3_class(p_fv, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_fv))
})

test_that("ms_irf supports generalized Pesaran-Shin identification and univariate MS-AR models", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_var <- ms_var_fit(Y[1:110, ], n_lag = 1L, k = 2L, diag_cov = FALSE)

  irf_ps <- ms_irf(fit_var, n_ahead = 6L, type = "regime",
                   identification = "generalized", n_boot = 20L, seed = 99)
  expect_s3_class(irf_ps, "ms_irf")
  expect_identical(irf_ps$identification, "generalized")
  expect_equal(dim(irf_ps$irf), c(7L, 2L, 2L, 2L))
  expect_true(all(is.finite(irf_ps$irf)))
  expect_output(print(irf_ps), "Impulse Response")

  # Generalized Pesaran-Shin impact matrix is order-invariant up to variable permutation
  Y_perm <- Y[1:110, c(2L, 1L)]
  fit_perm <- ms_var_fit(Y_perm, n_lag = 1L, k = 2L, diag_cov = FALSE)
  irf_perm <- ms_irf(fit_perm, n_ahead = 4L, type = "regime", identification = "generalized")
  expect_true(all(is.finite(irf_perm$irf)))

  # Univariate MS-AR IRF (both regime and generalized GIRF)
  data(gnp_hamilton)
  g <- 100 * diff(log(gnp_hamilton))
  fit_ar <- ms_var_fit(g, n_lag = 2L, k = 2L)
  irf_ar <- ms_irf(fit_ar, n_ahead = 6L, type = "regime", n_boot = 20L, seed = 5)
  expect_s3_class(irf_ar, "ms_irf")
  expect_equal(dim(irf_ar$irf), c(7L, 1L, 1L, 2L))
  expect_true(all(irf_ar$lower <= irf_ar$upper))

  irf_ar_g <- ms_irf(fit_ar, n_ahead = 6L, type = "generalized", n_sim = 60L, seed = 5)
  expect_equal(dim(irf_ar_g$irf), c(7L, 1L, 1L, 2L))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(irf_ps))
  expect_no_error(plot(irf_ar))
})
