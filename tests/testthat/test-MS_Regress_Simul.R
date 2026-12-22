make_simul_coeff <- function(k = 2, S = c(1, 0, 0), distrib = "Normal") {
  if (k == 2) {
    P <- matrix(c(0.85, 0.15, 0.10, 0.90), nrow = 2, ncol = 2)
    sigma <- matrix(c(0.05, 0.01), nrow = 1, ncol = 2)
    v <- matrix(c(5, 10), nrow = 1, ncol = 2)
  } else if (k == 3) {
    P <- rbind(
      c(0.70, 0.05, 0.15),
      c(0.15, 0.90, 0.05),
      c(0.15, 0.05, 0.80)
    )
    sigma <- matrix(c(0.05, 0.01, 0.02), nrow = 1, ncol = 3)
    v <- matrix(c(5, 8, 12), nrow = 1, ncol = 3)
  } else {
    P <- matrix(0.1 / (k - 1), nrow = k, ncol = k)
    diag(P) <- 0.9
    sigma <- matrix(seq(0.01, 0.05, length.out = k), nrow = 1, ncol = k)
    v <- matrix(seq(5, 15, length.out = k), nrow = 1, ncol = k)
  }

  n_S <- sum(S == 1)
  n_nS <- sum(S == 0)
  nS_param <- if (n_nS > 0) matrix(seq(0.5, -0.2, length.out = n_nS), nrow = n_nS, ncol = 1) else matrix(numeric(0), nrow = 0, ncol = 1)
  S_param <- matrix(seq(0.2, -0.3, length.out = n_S * k), nrow = n_S, ncol = k)

  coeff <- list(
    P = P,
    S = S,
    nS_param = nS_param,
    S_param = S_param,
    sigma = sigma
  )
  if (distrib == "t") {
    coeff$v <- v
  }
  coeff
}

test_that("MS_Regress_Simul / ms_simulate simulates 2-state Normal MS process accurately", {
  set.seed(123)
  coeff <- make_simul_coeff(k = 2, S = c(1, 0, 0), distrib = "Normal")
  sim <- MS_Regress_Simul(nr = 200, Coeff = coeff, k = 2, distrib = "Normal")

  expect_true(S7::S7_inherits(sim, MS_Simul))
  expect_equal(sim@nr, 200)
  expect_equal(sim@k, 2)
  expect_equal(sim@distrib, "Normal")
  expect_equal(sim@S, c(1, 0, 0))
  expect_equal(dim(sim@dep), c(200, 1))
  expect_equal(dim(sim@indep), c(200, 3))
  expect_equal(dim(sim@trueStates), c(200, 2))
  expect_true(all(is.finite(sim@dep)))

  expect_equal(sim@trueStates[1, ], c(1, 0))
  expect_true(all(sim@trueStates %in% c(0, 1)))
  expect_equal(rowSums(sim@trueStates), rep(1, 200))
})

test_that("ms_simulate is reproducible with set.seed", {
  coeff <- make_simul_coeff(k = 2)
  set.seed(42)
  sim1 <- ms_simulate(nr = 100, coeff = coeff, k = 2, dist = "Normal")
  set.seed(42)
  sim2 <- ms_simulate(nr = 100, coeff = coeff, k = 2, dist = "Normal")

  expect_equal(sim1@dep, sim2@dep)
  expect_equal(sim1@indep, sim2@indep)
  expect_equal(sim1@trueStates, sim2@trueStates)
})

test_that("ms_simulate supports 3 states, t distribution, and all-switching models", {
  set.seed(101)
  coeff3 <- make_simul_coeff(k = 3, S = c(1, 0, 0), distrib = "Normal")
  sim3 <- ms_simulate(nr = 300, coeff = coeff3, k = 3, dist = "Normal")
  expect_true(S7::S7_inherits(sim3, MS_Simul))
  expect_equal(dim(sim3@trueStates), c(300, 3))
  expect_equal(rowSums(sim3@trueStates), rep(1, 300))
  expect_true(all(colSums(sim3@trueStates) > 0))

  set.seed(202)
  coeff_t <- make_simul_coeff(k = 2, S = c(1, 0, 0), distrib = "t")
  sim_t <- ms_simulate(nr = 150, coeff = coeff_t, k = 2, dist = "t")
  expect_true(S7::S7_inherits(sim_t, MS_Simul))
  expect_equal(sim_t@distrib, "t")
  expect_true(all(is.finite(sim_t@dep)))

  set.seed(303)
  coeff_all_s <- make_simul_coeff(k = 2, S = c(1, 1), distrib = "Normal")
  sim_all_s <- ms_simulate(nr = 100, coeff = coeff_all_s, k = 2, dist = "Normal")
  expect_true(S7::S7_inherits(sim_all_s, MS_Simul))
  expect_equal(dim(sim_all_s@indep), c(100, 2))
  expect_true(all(is.finite(sim_all_s@dep)))
})

test_that("MS_Regress_Simul validates arguments and throws informative errors", {
  base_coeff <- make_simul_coeff(k = 2)

  expect_error(MS_Regress_Simul(100, base_coeff, 2, distrib = "Gamma"), "Normal")
  expect_error(MS_Regress_Simul(-10, base_coeff, 2), "positive integer")

  bad_P_rect <- base_coeff
  bad_P_rect$P <- matrix(c(0.5, 0.5, 0.5, 0.5, 0.5, 0.5), nrow = 2, ncol = 3)
  expect_error(MS_Regress_Simul(100, bad_P_rect, 2), "square matrix")

  expect_error(MS_Regress_Simul(100, base_coeff, k = 3), "dimensions")

  bad_P_sum <- base_coeff
  bad_P_sum$P <- matrix(c(0.5, 0.2, 0.5, 0.5), nrow = 2, ncol = 2)
  expect_error(MS_Regress_Simul(100, bad_P_sum, 2), "sum to 1")

  bad_P_range <- base_coeff
  bad_P_range$P <- matrix(c(1.2, -0.2, 0.5, 0.5), nrow = 2, ncol = 2)
  expect_error(MS_Regress_Simul(100, bad_P_range, 2), "\\[0, 1\\]")

  bad_sigma <- base_coeff
  bad_sigma$sigma <- matrix(c(-0.05, 0.01), nrow = 1, ncol = 2)
  expect_error(MS_Regress_Simul(100, bad_sigma, 2), "non-negative")

  bad_S <- base_coeff
  bad_S$S <- c(1, 2, 0)
  expect_error(MS_Regress_Simul(100, bad_S, 2), "only `0` and `1`")

  bad_nS <- base_coeff
  bad_nS$nS_param <- matrix(0.5, nrow = 1, ncol = 1)
  expect_error(MS_Regress_Simul(100, bad_nS, 2), "nS_param")

  bad_S_rows <- base_coeff
  bad_S_rows$S_param <- matrix(c(0.1, 0.2, 0.3, 0.4), nrow = 2, ncol = 2)
  expect_error(MS_Regress_Simul(100, bad_S_rows, 2), "S_param")

  bad_S_cols <- base_coeff
  bad_S_cols$S_param <- matrix(c(0.1, 0.2, 0.3), nrow = 1, ncol = 3)
  expect_error(MS_Regress_Simul(100, bad_S_cols, 2), "equal `k`")
})
