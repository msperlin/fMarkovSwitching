test_that("standard R modeling generics work on MS_Model and MS_MV_Model", {
  data(sp500_monthly)
  df <- sp500_monthly[1:140, ]
  fit2 <- ms_fit(ret ~ 1, data = df, k = 2, dist = "Normal", sort_regimes = "sigma")
  fit2_t <- update(fit2, dist = "t")

  expect_equal(length(sigma(fit2)), 2L)
  expect_true(all(sigma(fit2) > 0))
  expect_identical(formula(fit2), ret ~ 1)
  expect_s3_class(terms(fit2), "terms")
  expect_identical(fit2_t@distrib, "t")

  sim_df <- simulate(fit2, nsim = 2, seed = 123)
  expect_s3_class(sim_df, "data.frame")
  expect_equal(dim(sim_df), c(nrow(df), 2L))

  an <- anova(fit2, fit2_t)
  expect_s3_class(an, "anova")
  expect_equal(nrow(an), 2L)
  expect_true(all(is.finite(an$logLik)))

  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_mv <- ms_var_fit(Y[1:100, ], n_lag = 1, k = 2, diag_cov = TRUE)
  sig_mv <- sigma(fit_mv)
  expect_true(is.matrix(sig_mv))
  expect_equal(dim(sig_mv), c(2L, 2L))
  sim_mv <- simulate(fit_mv, nsim = 2, seed = 42)
  expect_equal(length(sim_mv), 2L)
  expect_equal(dim(sim_mv[[1L]]), c(99L, 2L))
})

test_that("analytical gradients match central finite differences across model specs", {
  data(dep)
  data(indep)
  y <- dep[1:100]
  X <- indep[1:100, ]

  check_grad <- function(dist, S, k, sw_sig = TRUE, sw_dist = TRUE,
                         init_prob = "ergodic", tvtp = NULL, na_idx = NULL) {
    y_use <- y
    if (!is.null(na_idx)) y_use[na_idx] <- NA
    n_S <- sum(S == 1)
    n_nS <- sum(S == 0)
    indep_S <- X[, which(S == 1), drop = FALSE]
    indep_nS <- X[, which(S == 0), drop = FALSE]
    n_z <- if (is.null(tvtp)) 0L else ncol(tvtp)
    spec <- build_param_spec(k, n_S, n_nS, dist, switching_sigma = sw_sig,
                             switching_dist = sw_dist, n_z = n_z)
    set.seed(7)
    th <- rnorm(spec$n_free, 0, 0.25)
    ll_fn <- function(t) {
      rp <- unpack_free_unconstrained(t, spec)
      ms_loglik(rp, dep = y_use, indep_S = indep_S, indep_nS = indep_nS,
                k = k, S = S, dist = dist, type = "optim",
                init_prob = init_prob, tvtp_indep = tvtp)
    }
    g_an <- univariate_grad_unc(th, y_use, indep_S, indep_nS, spec,
                                init_prob = init_prob, tvtp_indep = tvtp)
    eps <- 1e-6
    g_num <- vapply(seq_along(th), function(j) {
      tp <- th; tm <- th; tp[j] <- tp[j] + eps; tm[j] <- tm[j] - eps
      (ll_fn(tp) - ll_fn(tm)) / (2 * eps)
    }, numeric(1))
    expect_lt(max(abs(g_an - g_num)), 1e-4)
  }

  check_grad("Normal", c(1, 0, 0), 2)
  check_grad("Normal", c(1, 1, 0), 3)
  check_grad("Normal", c(1, 0, 0), 2, sw_sig = FALSE)
  check_grad("Normal", c(1, 0, 0), 2, na_idx = c(10, 40))
  check_grad("t", c(1, 0, 0), 2)
  check_grad("GED", c(1, 0, 0), 2)
  Z <- cbind(1, scale(X[, 2]))
  check_grad("Normal", c(1, 0, 0), 2, tvtp = Z)
})

test_that("skewed univariate distributions fit, simulate, forecast, and diagnose", {
  set.seed(42)
  coeff <- list(
    P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
    S = c(1),
    nS_param = matrix(numeric(0), 0, 1),
    S_param = matrix(c(-0.5, 0.5), 1, 2),
    sigma = matrix(c(0.5, 1.5), 1, 2),
    skew = matrix(c(0.8, 1.2), 1, 2)
  )
  sim <- ms_simulate(nr = 150, coeff = coeff, k = 2, dist = "sNormal")
  expect_true(S7::S7_inherits(sim, MS_Simul))
  expect_identical(sim@distrib, "sNormal")

  data(sp500_monthly)
  df <- sp500_monthly[1:160, ]
  fit_sn <- ms_fit(ret ~ 1, data = df, k = 2, dist = "sNormal", sort_regimes = "sigma")
  expect_true(S7::S7_inherits(fit_sn, MS_Model))
  expect_false(is.null(fit_sn@Coeff$skew))
  expect_true(all(fit_sn@Coeff$skew > 0))

  fc <- ms_forecast(fit_sn, newdata = matrix(1, 2, 1), n_ahead = 2,
                    quantiles = c(0.05, 0.95), var_level = 0.05)
  expect_true(all(is.finite(fc$VaR)))
  expect_true(all(fc$ES <= fc$VaR))

  pit <- ms_pit(fit_sn)
  expect_true(all(is.finite(pit$pit)))
})

test_that("multivariate Student-t and TVTP work in ms_fit_mv and ms_var_fit", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  Y_sub <- Y[1:100, ]

  fit_mvt <- ms_var_fit(Y_sub, n_lag = 1, k = 2, dist = "t", diag_cov = TRUE)
  expect_true(S7::S7_inherits(fit_mvt, MS_MV_Model))
  expect_identical(fit_mvt@distrib, "t")
  expect_false(is.null(fit_mvt@Coeff$v))
  expect_true(all(fit_mvt@Coeff$v > 2))

  Z <- cbind(1, scale(seq_len(nrow(Y_sub))))
  fit_tvtp <- ms_var_fit(Y_sub, n_lag = 1, k = 2, dist = "Normal", diag_cov = TRUE, tvtp_indep = Z)
  expect_true(isTRUE(fit_tvtp@sizeModel$has_tvtp))
  expect_false(is.null(fit_tvtp@Coeff$P_t))
  expect_equal(dim(fit_tvtp@Coeff$P_t), c(2L, 2L, nrow(Y_sub) - 1L))
})

test_that("exact Hamilton (1989) MSM(2)-AR(4) reproduces published estimates", {
  data(gnp_hamilton)
  y <- 100 * diff(log(gnp_hamilton))
  set.seed(42)
  fit_msm <- ms_var_fit(
    y, n_lag = 4, k = 2, type = "MSM",
    switching_sigma = FALSE, n_starts = 3, sort_regimes = "indep_S"
  )
  expect_true(S7::S7_inherits(fit_msm, MS_Model))
  expect_identical(fit_msm@sizeModel$ar_type, "MSM")
  expect_equal(as.numeric(logLik(fit_msm)), -181.2634, tolerance = 0.25)
  expect_equal(as.numeric(fit_msm@Coeff$indep_S), c(-0.3588, 1.1635), tolerance = 0.05)
  expect_equal(as.numeric(fit_msm@Coeff$sigma[1L, 1L]), 0.7690, tolerance = 0.03)
})

test_that("ms_irf computes regime-dependent and generalized IRFs with bands", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_var <- ms_var_fit(Y[1:110, ], n_lag = 1, k = 2, diag_cov = FALSE)

  irf_reg <- ms_irf(fit_var, n_ahead = 6, type = "regime", n_boot = 20, seed = 10)
  expect_s3_class(irf_reg, "ms_irf")
  expect_equal(dim(irf_reg$irf), c(7L, 2L, 2L, 2L))
  expect_false(is.null(irf_reg$lower))
  expect_true(all(irf_reg$lower <= irf_reg$upper))

  irf_girf <- ms_irf(fit_var, n_ahead = 6, type = "generalized", n_sim = 80, seed = 10)
  expect_equal(dim(irf_girf$irf), c(7L, 2L, 2L, 2L))
  expect_true(all(is.finite(irf_girf$irf)))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- ggplot2::autoplot(irf_reg)
    expect_s3_class(p, "ggplot")
  }
})

test_that("ms_backtest runs expanding and rolling backtests with VaR & DM/AG tests", {
  data(sp500_monthly)
  df <- sp500_monthly[1:130, ]
  bt <- ms_backtest(
    ret ~ 1, data = df, k = 2,
    window_type = "expanding", init_window = 100, refit_every = 15,
    var_level = 0.05, benchmark = TRUE
  )
  expect_s3_class(bt, "ms_backtest")
  expect_equal(nrow(bt$forecasts), 30L)
  expect_equal(bt$var_tests$n_oos, 30L)
  expect_true(is.finite(bt$var_tests$kupiec_p))
  expect_true(is.finite(bt$comparison$dm_p))
  expect_true(is.finite(bt$comparison$ag_p))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- ggplot2::autoplot(bt)
    expect_s3_class(p, "ggplot")
  }
})

test_that("unified ms_simulate() and ms_forecast() handle multivariate models", {
  set.seed(42)
  coeff_mv <- list(
    P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
    S = list(c(1, 0), c(1, 0)),
    nS_param = list(matrix(0.5, 1, 1), matrix(-0.3, 1, 1)),
    S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
    covMat = list(diag(c(0.25, 0.25)), diag(c(1.0, 1.0)))
  )
  sim <- ms_simulate(nr = 120, coeff = coeff_mv, k = 2)
  expect_true(S7::S7_inherits(sim, MS_MV_Simul))
  fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff_mv$S, k = 2, diag_cov = TRUE)
  newdata <- list(matrix(c(1, 0), 1, 2), matrix(c(1, 0), 1, 2))
  fc <- ms_forecast(fit, newdata = newdata, n_ahead = 2)
  expect_equal(dim(fc$condMean), c(2L, 2L))
  expect_equal(dim(fc$stateProb), c(2L, 2L))
  expect_equal(length(fc$condCov), 2L)
})
