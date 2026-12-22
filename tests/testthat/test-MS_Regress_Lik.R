test_that("MS_Regress_Lik computes log-likelihood and filtered series for Normal k=2", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  dep_m <- as.matrix(dep[1:100])
  indep_m <- as.matrix(indep[1:100, ])
  S <- c(1, 0, 0)
  k <- 2
  indep_S <- indep_m[, 1, drop = FALSE]
  indep_nS <- indep_m[, 2:3, drop = FALSE]

  # param: sigma(2), indep_nS(2), indep_S(2), P_free(2)
  param <- c(0.03, 0.015, 0.45, 0.15, 0.001, -0.001, 0.9, 0.1)

  ll <- MS_Regress_Lik(param, dep_m, indep_S, indep_nS, k, S, "Normal", "optim")
  expect_type(ll, "double")
  expect_length(ll, 1)
  expect_true(is.finite(ll))

  filt <- MS_Regress_Lik(param, dep_m, indep_S, indep_nS, k, S, "Normal", "filtering")
  expect_type(filt, "list")
  expect_named(filt, c("LL", "filtProb", "condMean", "Coeff", "condStd"))
  expect_equal(filt$LL, ll)
  expect_equal(dim(filt$filtProb), c(100, 2))
  expect_true(all(filt$filtProb >= 0 & filt$filtProb <= 1))
  expect_equal(rowSums(filt$filtProb), rep(1, 100), tolerance = 1e-10)
  expect_equal(dim(filt$condMean), c(100, 1))
  expect_equal(dim(filt$condStd), c(100, 1))
  expect_true(all(filt$condStd > 0))
  expect_equal(colSums(filt$Coeff$P), c(1, 1), tolerance = 1e-10)
})

test_that("MS_Regress_Lik handles Student-t distribution for k=2 and k=3", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  dep_m <- as.matrix(dep[1:80])
  indep_m <- as.matrix(indep[1:80, ])
  S <- c(1, 0, 0)
  indep_S <- indep_m[, 1, drop = FALSE]
  indep_nS <- indep_m[, 2:3, drop = FALSE]

  # k = 2: sigma(2), indep_nS(2), indep_S(2), v(2), P_free(2)
  param_t2 <- c(0.03, 0.015, 0.4, 0.1, 0.001, -0.001, 5, 10, 0.9, 0.1)
  filt_t2 <- MS_Regress_Lik(param_t2, dep_m, indep_S, indep_nS, 2, S, "t", "filtering")
  expect_true(is.finite(filt_t2$LL))
  expect_equal(as.numeric(filt_t2$Coeff$v), c(5, 10))
  expect_equal(colSums(filt_t2$Coeff$P), c(1, 1), tolerance = 1e-10)

  # k = 3: sigma(3), indep_nS(2), indep_S(3), v(3), P_free(6)
  param_t3 <- c(0.03, 0.02, 0.01, 0.4, 0.1, 0.002, 0, -0.002, 4, 8, 12,
                0.8, 0.1, 0.1, 0.8, 0.1, 0.1)
  filt_t3 <- MS_Regress_Lik(param_t3, dep_m, indep_S, indep_nS, 3, S, "t", "filtering")
  expect_true(is.finite(filt_t3$LL))
  expect_equal(as.numeric(filt_t3$Coeff$v), c(4, 8, 12))
  expect_equal(dim(filt_t3$Coeff$P), c(3, 3))
  expect_equal(colSums(filt_t3$Coeff$P), c(1, 1, 1), tolerance = 1e-10)
  expect_equal(rowSums(filt_t3$filtProb), rep(1, 80), tolerance = 1e-10)
})

test_that("MS_Regress_Lik handles all-switching models (n_nS = 0)", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  dep_m <- as.matrix(dep[1:80])
  indep_S <- as.matrix(indep[1:80, 1:2])
  indep_nS <- matrix(0, nrow = 80, ncol = 0)
  S <- c(1, 1)
  k <- 2

  # param: sigma(2), indep_S(4), P_free(2)
  param <- c(0.03, 0.015, 0.001, 0.4, -0.001, 0.2, 0.9, 0.1)
  filt <- MS_Regress_Lik(param, dep_m, indep_S, indep_nS, k, S, "Normal", "filtering")

  expect_true(is.finite(filt$LL))
  expect_equal(nrow(filt$Coeff$indep_nS), 0)
  expect_equal(dim(filt$Coeff$indep_S), c(2, 2))
  expect_equal(rowSums(filt$filtProb), rep(1, 80), tolerance = 1e-10)
})

test_that("MS_Regress_Lik penalizes invalid parameters in optim mode", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  dep_m <- as.matrix(dep[1:50])
  indep_S <- as.matrix(indep[1:50, 1, drop = FALSE])
  indep_nS <- as.matrix(indep[1:50, 2:3, drop = FALSE])
  S <- c(1, 0, 0)
  k <- 2

  # Negative sigma
  bad_sigma <- c(-0.03, 0.015, 0.45, 0.15, 0.001, -0.001, 0.9, 0.1)
  expect_equal(MS_Regress_Lik(bad_sigma, dep_m, indep_S, indep_nS, k, S, "Normal", "optim"), -50 * 100)

  # Out-of-range transition probability
  bad_P <- c(0.03, 0.015, 0.45, 0.15, 0.001, -0.001, 1.5, 0.1)
  expect_equal(MS_Regress_Lik(bad_P, dep_m, indep_S, indep_nS, k, S, "Normal", "optim"), -50 * 100)
})

test_that("MS_Regress_Lik supports legacy .GlobalEnv fallback", {
  data(dep, package = "fMarkovSwitching")
  data(indep, package = "fMarkovSwitching")

  dep_m <- as.matrix(dep[1:60])
  indep_S <- as.matrix(indep[1:60, 1, drop = FALSE])
  indep_nS <- as.matrix(indep[1:60, 2:3, drop = FALSE])
  S <- c(1, 0, 0)
  k <- 2
  param <- c(0.03, 0.015, 0.45, 0.15, 0.001, -0.001, 0.9, 0.1)

  direct_ll <- MS_Regress_Lik(param, dep_m, indep_S, indep_nS, k, S, "Normal", "optim")

  vars <- c("dep", "indep_S", "indep_nS", "k", "S", "distIn", "typeCall")
  existed <- vapply(vars, exists, logical(1), envir = .GlobalEnv, inherits = FALSE)
  old_vals <- lapply(vars[existed], get, envir = .GlobalEnv, inherits = FALSE)
  names(old_vals) <- vars[existed]
  on.exit({
    for (v in vars) {
      if (v %in% names(old_vals)) {
        assign(v, old_vals[[v]], envir = .GlobalEnv)
      } else if (exists(v, envir = .GlobalEnv, inherits = FALSE)) {
        rm(list = v, envir = .GlobalEnv)
      }
    }
  }, add = TRUE)

  assign("dep", dep_m, envir = .GlobalEnv)
  assign("indep_S", indep_S, envir = .GlobalEnv)
  assign("indep_nS", indep_nS, envir = .GlobalEnv)
  assign("k", k, envir = .GlobalEnv)
  assign("S", S, envir = .GlobalEnv)
  assign("distIn", "Normal", envir = .GlobalEnv)
  assign("typeCall", "optim", envir = .GlobalEnv)

  legacy_ll <- MS_Regress_Lik(param)
  expect_equal(legacy_ll, direct_ll)
})
