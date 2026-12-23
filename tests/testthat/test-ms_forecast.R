test_that("ms_forecast computes 1-step-ahead conditional mean and std accurately", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 150
  m <- ms_fit_matrix(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, dist = "Normal")
  new_x <- matrix(indep[nr + 1, ], nrow = 1)

  fc <- ms_forecast(m, newdata = new_x, n_ahead = 1L)
  expect_type(fc, "list")
  expect_true(all(c("condMean", "condStd", "stateProb") %in% names(fc)))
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

test_that("ms_forecast works for all-switching and 3-state models", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  nr <- 100
  m_all_s <- ms_fit_matrix(dep[1:nr], indep[1:nr, 1:2], S = c(1, 1), k = 2, dist = "Normal")
  fc_all_s <- ms_forecast(m_all_s, newdata = matrix(indep[nr + 1, 1:2], nrow = 1), n_ahead = 1L)
  expect_true(is.finite(fc_all_s$condMean))
  expect_true(is.finite(fc_all_s$condStd) && fc_all_s$condStd > 0)

  m3 <- ms_fit_matrix(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 3, dist = "Normal")
  fc3 <- ms_forecast(m3, newdata = matrix(indep[nr + 1, ], nrow = 1), n_ahead = 1L)
  expect_true(is.finite(fc3$condMean))
  expect_true(is.finite(fc3$condStd) && fc3$condStd > 0)
})

test_that("ms_forecast validates input model and newdata dimensions", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  m <- ms_fit_matrix(dep[1:80], indep[1:80, ], S = c(1, 0, 0), k = 2, dist = "Normal")

  expect_error(ms_forecast(list(a = 1), newdata = matrix(c(1, 0, 0), nrow = 1)), "MS_Model")
  expect_error(ms_forecast(m, newdata = matrix(c(1, 0), nrow = 1)), "number of columns")
})
