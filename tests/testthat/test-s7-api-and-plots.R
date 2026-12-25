# Tests for S7 class hierarchy, coef/vcov/confint parity, accessors, tidy/augment, autoplot/plot, warnings, and k=3

test_that("coef/vcov/confint share exact names and SEs; accessors and MS_BaseModel work", {
  data(sp500_monthly)
  df <- sp500_monthly[1:140, ]
  fit <- ms_fit(ret ~ 1, data = df, k = 2L, dist = "Normal", sort_regimes = "sigma")

  # S7 parent class inheritance
  expect_true(S7::S7_inherits(fit, MS_BaseModel))
  expect_true(S7::S7_inherits(fit, MS_Model))

  # coef / vcov / confint exact contract
  cf <- coef(fit)
  V_con <- vcov(fit)
  V_unc <- vcov(fit, space = "unconstrained")
  ci <- confint(fit)

  expect_true(is.numeric(cf) && !is.null(names(cf)))
  expect_identical(rownames(V_con), names(cf))
  expect_identical(colnames(V_con), names(cf))
  expect_identical(rownames(ci), names(cf))
  expect_identical(V_unc, fit@vcov)
  expect_equal(unname(sqrt(diag(V_con))), as.numeric(ci[, 2L] - cf) / qnorm(0.975), tolerance = 1e-6)

  # Clean exported accessors
  expect_identical(ms_params(fit), fit@Coeff)
  expect_equal(unname(ms_probs(fit, "smooth")), unname(fit@smoothProb))
  expect_equal(colnames(ms_probs(fit, "smooth")), c("Regime 1", "Regime 2"))
  expect_equal(unname(ms_probs(fit, "filtered")), unname(fit@filtProb))
  expect_equal(unname(ms_probs(fit, "predicted")), unname(fit@predProb))
  expect_equal(unname(ms_transition(fit)), unname(fit@Coeff$P))
  expect_equal(rownames(ms_transition(fit)), c("To R1", "To R2"))
  expect_equal(unname(ms_durations(fit)), unname(fit@stateDur))
  expect_equal(names(ms_durations(fit)), c("Regime 1", "Regime 2"))

  # tidy with conf.int, include_P, include_tvtp
  if (requireNamespace("generics", quietly = TRUE)) {
    td <- generics::tidy(fit, conf.int = TRUE, include_P = TRUE)
    expect_true(all(c("conf.low", "conf.high") %in% names(td)))
    expect_true(any(grepl("^P\\[", td$term)))
  }

  # TVTP accessor & tidy(include_tvtp = TRUE)
  set.seed(12)
  df$z1 <- rnorm(nrow(df))
  fit_tvtp <- ms_fit(ret ~ 1, data = df, tvtp = ~ z1, k = 2L)
  expect_equal(dim(ms_transition(fit_tvtp)), c(2L, 2L))
  expect_equal(unname(ms_transition(fit_tvtp, time = 5L)), unname(fit_tvtp@Coeff$P_t[, , 5L]))
  if (requireNamespace("generics", quietly = TRUE)) {
    td_tv <- generics::tidy(fit_tvtp, include_tvtp = TRUE)
    expect_true(any(grepl("tvtp", td_tv$term, ignore.case = TRUE)))
  }
})

test_that("MS_MV_Model supports MS_BaseModel, coef/vcov/confint, fitted/residuals types, update, anova, and augment", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  Y_sub <- Y[1:100, ]
  fit1 <- ms_var_fit(Y_sub, n_lag = 1L, k = 2L, diag_cov = TRUE)
  fit2 <- update(fit1, diag_cov = FALSE)

  expect_true(S7::S7_inherits(fit1, MS_BaseModel))
  expect_true(S7::S7_inherits(fit2, MS_MV_Model))
  expect_gt(fit2@nParameter, fit1@nParameter)

  # coef / vcov / confint parity on MV
  cf_mv <- coef(fit1)
  V_mv <- vcov(fit1)
  ci_mv <- confint(fit1)
  expect_identical(rownames(V_mv), names(cf_mv))
  expect_identical(rownames(ci_mv), names(cf_mv))
  expect_identical(vcov(fit1, space = "unconstrained"), fit1@vcov)

  # anova on MS_MV_Model
  an_mv <- anova(fit1, fit2)
  expect_s3_class(an_mv, "anova")
  expect_equal(nrow(an_mv), 2L)

  # All fitted() and residuals() types on MS_MV_Model
  expect_equal(dim(fitted(fit1, type = "predicted")), c(99L, 2L))
  expect_equal(dim(fitted(fit1, type = "smoothed")), c(99L, 2L))
  expect_equal(dim(residuals(fit1, type = "predicted")), c(99L, 2L))
  expect_equal(dim(residuals(fit1, type = "standardized")), c(99L, 2L))

  # augment & glance on MS_MV_Model
  if (requireNamespace("generics", quietly = TRUE)) {
    ag <- generics::augment(fit1)
    expect_true(all(c(".dep_gdp", ".fitted_gdp", ".resid_gdp") %in% names(ag)))
    gl <- generics::glance(fit1)
    expect_true("distrib" %in% names(gl))
  }
})

test_that("all new autoplot() methods, plot(which=...), and k >= 5 palette build cleanly", {
  data(sp500_monthly)
  df <- sp500_monthly[1:130, ]
  fit <- ms_fit(ret ~ 1, data = df, k = 2L, sort_regimes = "sigma")
  fc <- ms_forecast(fit, n_ahead = 4L, quantiles = c(0.1, 0.9), var_level = 0.05)
  pit <- ms_pit(fit)
  oos <- ms_filter(fit, newdata = sp500_monthly[131:150, ])
  sel <- ms_select(ret ~ 1, data = df, k = 1:2, dist = "Normal")

  # Base plot with which selector
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(fit, which = c(1L, 3L)))

  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_mv <- ms_var_fit(Y[1:90, ], n_lag = 1L, k = 2L, diag_cov = TRUE)
  expect_no_error(plot(fit_mv, which = 1L))

  # k >= 5 palette (uses hcl.colors)
  cols5 <- ms_state_colors(5L)
  expect_length(cols5, 5L)
  expect_true(all(grepl("^#", cols5)))

  skip_if_not_installed("ggplot2")
  plots <- list(
    ggplot2::autoplot(fc, type = "forecast"),
    ggplot2::autoplot(fc, type = "probs"),
    ggplot2::autoplot(pit),
    ggplot2::autoplot(oos),
    ggplot2::autoplot(sel),
    ggplot2::autoplot(fit_mv, type = "regimes", regime = 2L)
  )
  for (p in plots) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }

  # MS_MV_Simul autoplot
  set.seed(1)
  coeff_mv <- list(
    P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
    S = list(1, 1),
    nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
    S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
    covMat = list(diag(2) * 0.2, diag(2) * 0.8)
  )
  sim_mv <- ms_simulate(nr = 60L, coeff = coeff_mv, k = 2L)
  p_sim <- ggplot2::autoplot(sim_mv)
  expect_s3_class(p_sim, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_sim))
})

test_that("warnings fire for non-convergence, EM fallback, and NA predictor rows; k = 3 works across EM/TVTP/MV/VAR", {
  data(dep)
  data(indep)
  df <- data.frame(y = dep[1:120], x1 = indep[1:120, 2], x2 = indep[1:120, 3])

  # Non-convergence warning when maxit = 1 with Nelder-Mead
  expect_warning(
    ms_fit(y ~ x1, data = df, k = 2L, optimizer = "Nelder-Mead", control = list(maxit = 1L)),
    "convergence"
  )

  # EM fallback warning on non-Normal distribution
  expect_warning(
    ms_fit(y ~ x1, data = df, k = 2L, dist = "t", optimizer = "EM"),
    "falling back"
  )

  # NA predictor row drop warning
  df_na_x <- df
  df_na_x$x1[5L] <- NA_real_
  expect_warning(
    fit_drop <- ms_fit(y ~ x1, data = df_na_x, k = 2L),
    "Dropped"
  )
  expect_equal(nrow(fit_drop@filtProb), 119L)

  # k = 3 across EM, TVTP, MV, and MS-VAR
  fit3_em <- ms_fit(y ~ x1, data = df, switching = ~ 1, k = 3L, optimizer = "EM")
  expect_equal(fit3_em@k, 3L)
  expect_equal(dim(fit3_em@Coeff$P), c(3L, 3L))

  set.seed(9)
  df$z1 <- rnorm(nrow(df))
  fit3_tvtp <- ms_fit(y ~ 1, data = df, tvtp = ~ z1, k = 3L, control = list(maxit = 200L))
  expect_equal(dim(fit3_tvtp@Coeff$P_t), c(3L, 3L, nrow(df)))

  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit3_var <- ms_var_fit(Y[1:100, ], n_lag = 1L, k = 3L, diag_cov = TRUE,
                         control = list(maxit = 200L))
  expect_equal(fit3_var@k, 3L)
  expect_equal(dim(fit3_var@Coeff$P), c(3L, 3L))
})
