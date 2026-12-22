test_that("MS_Regress_Fit fits a 2-state Normal model on package data", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 200
  m <- MS_Regress_Fit(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, distIn = "Normal")

  expect_true(S7::S7_inherits(m, MS_Model))
  expect_equal(m@k, 2)
  expect_equal(m@distrib, "Normal")
  expect_equal(m@nParameter, 8)
  expect_length(m@paramVec, 8)
  expect_true(is.finite(m@LL))

  expect_equal(dim(m@filtProb), c(nr, 2))
  expect_equal(dim(m@smoothProb), c(nr, 2))
  expect_true(all(m@filtProb >= 0 & m@filtProb <= 1))
  expect_true(all(m@smoothProb >= -1e-10 & m@smoothProb <= 1 + 1e-10))
  expect_equal(rowSums(m@filtProb), rep(1, nr), tolerance = 1e-6)
  expect_equal(rowSums(m@smoothProb), rep(1, nr), tolerance = 1e-6)
  expect_equal(m@smoothProb[nr, ], m@filtProb[nr, ], tolerance = 1e-10)

  expect_equal(dim(m@condMean), c(nr, 1))
  expect_equal(dim(m@condStd), c(nr, 1))
  expect_true(all(m@condStd > 0))

  expect_equal(dim(m@Coeff$P), c(2, 2))
  expect_true(all(m@Coeff$P >= 0 & m@Coeff$P <= 1))
  expect_equal(colSums(m@Coeff$P), c(1, 1), tolerance = 1e-6)
  expect_equal(m@stateDur, 1 / (1 - diag(m@Coeff$P)), tolerance = 1e-10)
  expect_true(all(m@stateDur > 1))

  expect_named(m@Coeff_Std, c("sigma", "indep_nS", "indep_S", "P"))
  expect_equal(dim(m@Coeff_Std$sigma), c(1, 2))
  expect_equal(dim(m@Coeff_Std$indep_nS), c(2, 1))
  expect_equal(dim(m@Coeff_Std$indep_S), c(1, 2))

  ols_fit <- lm(dep[1:nr] ~ indep[1:nr, ] - 1)
  ols_ll <- as.numeric(logLik(ols_fit))
  expect_gt(m@LL, ols_ll)
})

test_that("MS_Regress_Fit recovers parameters from simulated 2-state Normal data", {
  set.seed(2025)
  k <- 2
  S <- c(1, 0)
  P <- matrix(c(0.92, 0.08, 0.08, 0.92), nrow = 2, ncol = 2)
  coeff <- list(
    P = P,
    S = S,
    nS_param = matrix(0.8, nrow = 1, ncol = 1),
    S_param = matrix(c(1.5, -1.5), nrow = 1, ncol = 2),
    sigma = matrix(c(0.15, 0.60), nrow = 1, ncol = 2)
  )
  sim <- MS_Regress_Simul(nr = 350, Coeff = coeff, k = k, distrib = "Normal")
  fit <- MS_Regress_Fit(sim@dep, sim@indep, S = S, k = k, distIn = "Normal")

  expect_true(S7::S7_inherits(fit, MS_Model))
  expect_equal(as.numeric(fit@Coeff$indep_nS), 0.8, tolerance = 0.15)
  expect_equal(sort(as.numeric(fit@Coeff$sigma)), c(0.15, 0.60), tolerance = 0.15)
  expect_equal(sort(as.numeric(fit@Coeff$indep_S)), c(-1.5, 1.5), tolerance = 0.25)
})

test_that("MS_Regress_Fit supports Student-t distribution", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 150
  m_t <- MS_Regress_Fit(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, distIn = "t")

  expect_true(S7::S7_inherits(m_t, MS_Model))
  expect_equal(m_t@distrib, "t")
  expect_equal(m_t@nParameter, 10)
  expect_true(is.finite(m_t@LL))
  expect_true("v" %in% names(m_t@Coeff))
  expect_true("v" %in% names(m_t@Coeff_Std))
  expect_equal(dim(m_t@Coeff$v), c(1, 2))
  expect_true(all(m_t@Coeff$v >= 1))
})

test_that("MS_Regress_Fit supports 3-state models and all-switching models", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 120
  m3 <- MS_Regress_Fit(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 3, distIn = "Normal")
  expect_true(S7::S7_inherits(m3, MS_Model))
  expect_equal(m3@k, 3)
  expect_equal(dim(m3@Coeff$P), c(3, 3))
  expect_equal(colSums(m3@Coeff$P), c(1, 1, 1), tolerance = 1e-5)
  expect_equal(dim(m3@filtProb), c(nr, 3))
  expect_equal(rowSums(m3@filtProb), rep(1, nr), tolerance = 1e-6)

  m_only_s <- MS_Regress_Fit(dep[1:nr], indep[1:nr, 1:2], S = c(1, 1), k = 2, distIn = "Normal")
  expect_true(S7::S7_inherits(m_only_s, MS_Model))
  expect_equal(m_only_s@sizeModel$n_nS, 0)
  expect_equal(m_only_s@sizeModel$n_S, 2)
  expect_equal(nrow(m_only_s@Coeff$indep_nS), 0)
  expect_true(is.finite(m_only_s@LL))

  m_only_s_t <- MS_Regress_Fit(dep[1:nr], indep[1:nr, 1:2], S = c(1, 1), k = 2, distIn = "t")
  expect_true(S7::S7_inherits(m_only_s_t, MS_Model))
  expect_equal(m_only_s_t@distrib, "t")
  expect_equal(m_only_s_t@sizeModel$n_nS, 0)
  expect_true(is.finite(m_only_s_t@LL))
})

test_that("MS_Regress_Fit validates arguments and rejects invalid inputs", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  d <- dep[1:50]
  x <- indep[1:50, ]

  expect_error(MS_Regress_Fit(d, x, S = c(1, 0, 0), k = 2, distIn = "Cauchy"), "Normal")
  expect_error(MS_Regress_Fit(cbind(d, d), x, S = c(1, 0, 0), k = 2), "single-column")
  expect_error(MS_Regress_Fit(d[1:40], x, S = c(1, 0, 0), k = 2), "number of rows")
  expect_error(MS_Regress_Fit(d, x, S = c(1, 0, 0), k = 1), "integer >= 2")
  expect_error(MS_Regress_Fit(d, x, S = c(0, 0, 0), k = 2), "at least one")
  expect_error(MS_Regress_Fit(d, x, S = c(1, 0), k = 2), "number of columns")
  expect_error(MS_Regress_Fit(d, x, S = c(1, 2, 0), k = 2), "only `0` and `1`")
})
