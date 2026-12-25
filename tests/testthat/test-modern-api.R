test_that("ms_fit formula interface works with switching formula and NULL", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  df <- data.frame(
    y = dep[1:150],
    x1 = indep[1:150, 2],
    x2 = indep[1:150, 3]
  )

  fit_int <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2, dist = "Normal")
  expect_true(S7::S7_inherits(fit_int, MS_Model))
  expect_equal(fit_int@sizeModel$S, c(1, 0, 0))
  expect_equal(fit_int@formula, y ~ x1 + x2)
  expect_equal(fit_int@switching_formula, ~ 1)

  # All predictors switch when switching = NULL
  fit_all <- ms_fit(y ~ x1, data = df, switching = NULL, k = 2, dist = "Normal")
  expect_equal(fit_all@sizeModel$S, c(1, 1))
  expect_equal(fit_all@sizeModel$n_nS, 0)

  # Multi-start optimization
  set.seed(99)
  fit_ms <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2, n_starts = 3L)
  expect_true(S7::S7_inherits(fit_ms, MS_Model))
  expect_gte(fit_ms@LL, fit_int@LL - 1e-4)

  # Validation errors
  expect_error(ms_fit("not a formula", data = df), "formula")
  expect_error(ms_fit(y ~ x1, data = list(y = 1:5, x1 = 1:5)), "data.frame")
})

test_that("Standard S7 modeling generics work on MS_Model", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  df <- data.frame(
    y = dep[1:120],
    x1 = indep[1:120, 2],
    x2 = indep[1:120, 3]
  )
  fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)

  # logLik, AIC, BIC
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), fit@LL)
  expect_equal(attr(ll, "df"), fit@nParameter)
  expect_equal(attr(ll, "nobs"), 120)
  expect_equal(AIC(fit), -2 * fit@LL + 2 * fit@nParameter, tolerance = 1e-8)
  expect_equal(BIC(fit), -2 * fit@LL + log(120) * fit@nParameter, tolerance = 1e-8)

  # coef, vcov, fitted, residuals, summary
  expect_true(is.numeric(coef(fit)) && !is.null(names(coef(fit))))
  expect_identical(coef(fit, as_list = TRUE), fit@Coeff)
  expect_true(is.null(vcov(fit)) || is.matrix(vcov(fit)))
  expect_length(fitted(fit), 120)
  expect_length(residuals(fit), 120)
  expect_equal(fitted(fit) + residuals(fit), df$y, tolerance = 1e-10)

  s <- summary(fit)
  expect_true(S7::S7_inherits(s, MS_Model_Summary))
  out_s <- capture.output(print(s))
  expect_true(any(grepl("Markov Switching Regression Summary", out_s)))
  expect_true(any(grepl("AIC:", out_s)))

  # Multi-step predict() with data.frame newdata
  new_df <- data.frame(x1 = indep[121:125, 2], x2 = indep[121:125, 3])
  fc <- predict(fit, newdata = new_df, n_ahead = 5L)
  expect_named(fc, c("condMean", "condStd", "stateProb"))
  expect_equal(dim(fc$condMean), c(5, 1))
  expect_equal(dim(fc$condStd), c(5, 1))
  expect_equal(dim(fc$stateProb), c(5, 2))
  expect_equal(rowSums(fc$stateProb), rep(1, 5), tolerance = 1e-10)

  # Verify 2-step stateProb equals P^2 %*% filtProb[nr, ]
  p1 <- as.numeric(fit@Coeff$P %*% fit@filtProb[120, ])
  p2 <- as.numeric(fit@Coeff$P %*% p1)
  expect_equal(fc$stateProb[1, ], p1, tolerance = 1e-10)
  expect_equal(fc$stateProb[2, ], p2, tolerance = 1e-10)
})

test_that("plot() restores par() and ggplot2::autoplot() works on MS_Model and MS_Simul", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  fit <- ms_fit_matrix(dep[1:80], indep[1:80, ], S = c(1, 0, 0), k = 2)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 1))
  plot(fit)
  expect_equal(par("mfrow"), c(1, 1))

  skip_if_not_installed("ggplot2")
  p_smooth <- ggplot2::autoplot(fit, type = "smooth")
  p_filt <- ggplot2::autoplot(fit, type = "filtered")
  expect_s3_class(p_smooth, "ggplot")
  expect_s3_class(p_filt, "ggplot")

  set.seed(1)
  P <- matrix(c(0.85, 0.15, 0.10, 0.90), 2, 2)
  coeff <- list(
    P = P, S = c(1, 0),
    nS_param = matrix(0.5, 1, 1),
    S_param = matrix(c(0.2, -0.2), 1, 2),
    sigma = matrix(c(0.1, 0.2), 1, 2)
  )
  sim <- ms_simulate(60, coeff, k = 2)
  p_sim <- ggplot2::autoplot(sim)
  expect_s3_class(p_sim, "ggplot")
  expect_equal(dim(sim), c(nr = 60, nIndep = 2, k = 2))
})

test_that("S7 validators reject invalid MS_Model and MS_Simul construction", {
  expect_error(
    MS_Model(
      filtProb = matrix(0.5, 10, 2),
      smoothProb = matrix(0.5, 10, 2),
      Coeff = list(), condMean = matrix(0, 10, 1), condStd = matrix(1, 10, 1),
      Coeff_Std = list(), LL = 0, k = 1, paramVec = numeric(0),
      stateDur = numeric(0), nParameter = 0, sizeModel = list(), distrib = "Normal"
    ),
    "integer >= 2"
  )

  expect_error(
    MS_Simul(
      nr = 10, dep = matrix(0, 10, 1), indep = matrix(0, 10, 1),
      Coeff = list(), S = 1, trueStates = matrix(0, 10, 3), k = 2, distrib = "Normal"
    ),
    "`k` columns"
  )
})
