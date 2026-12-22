test_that("MS_Regress_For computes 1-step-ahead conditional mean and std accurately", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 150
  m <- MS_Regress_Fit(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, distIn = "Normal")
  new_x <- matrix(indep[nr + 1, ], nrow = 1)

  fc <- MS_Regress_For(m, new_x)
  expect_type(fc, "list")
  expect_named(fc, c("condMean", "condStd"))
  expect_equal(dim(fc$condMean), c(1, 1))
  expect_equal(dim(fc$condStd), c(1, 1))
  expect_true(is.finite(fc$condMean))
  expect_true(is.finite(fc$condStd) && fc$condStd > 0)

  # Verify exact forecast equations (including Law of Total Variance)
  expected_prob <- as.numeric(m@Coeff$P %*% m@filtProb[nr, ])
  state_means <- numeric(m@k)
  for (j in seq_len(m@k)) {
    state_means[j] <- new_x[, 2:3, drop = FALSE] %*% m@Coeff$indep_nS +
      new_x[, 1, drop = FALSE] %*% m@Coeff$indep_S[, j]
  }
  expected_mean <- matrix(sum(state_means * expected_prob), nrow = 1, ncol = 1)
  within_var <- sum((as.numeric(m@Coeff$sigma)^2) * expected_prob)
  between_var <- sum(expected_prob * (state_means - expected_mean[1, 1])^2)
  expected_std <- matrix(sqrt(within_var + between_var), nrow = 1, ncol = 1)

  expect_equal(fc$condStd, expected_std, tolerance = 1e-12)
  expect_equal(fc$condMean, expected_mean, tolerance = 1e-12)
})

test_that("MS_Regress_For works for all-switching and 3-state models", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 100
  m_all_s <- MS_Regress_Fit(dep[1:nr], indep[1:nr, 1:2], S = c(1, 1), k = 2, distIn = "Normal")
  fc_all_s <- MS_Regress_For(m_all_s, matrix(indep[nr + 1, 1:2], nrow = 1))
  expect_true(is.finite(fc_all_s$condMean))
  expect_true(is.finite(fc_all_s$condStd) && fc_all_s$condStd > 0)

  m3 <- MS_Regress_Fit(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 3, distIn = "Normal")
  fc3 <- MS_Regress_For(m3, matrix(indep[nr + 1, ], nrow = 1))
  expect_true(is.finite(fc3$condMean))
  expect_true(is.finite(fc3$condStd) && fc3$condStd > 0)
})

test_that("MS_Regress_For validates input model and newIndep dimensions", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  m <- MS_Regress_Fit(dep[1:80], indep[1:80, ], S = c(1, 0, 0), k = 2, distIn = "Normal")

  expect_error(MS_Regress_For(list(a = 1), matrix(c(1, 0, 0), nrow = 1)), "MS_Model")
  expect_error(MS_Regress_For(m, matrix(c(1, 0), nrow = 1)), "number of columns")
})
