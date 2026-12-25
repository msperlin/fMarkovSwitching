test_that("Package datasets dep and indep load with expected structure", {
  e <- new.env()
  data("dep", package = "markovswitch", envir = e)
  data("indep", package = "markovswitch", envir = e)

  expect_true(exists("dep", envir = e))
  expect_true(exists("indep", envir = e))
  expect_type(e$dep, "double")
  expect_length(e$dep, 1000)
  expect_false(anyNA(e$dep))

  expect_true(is.matrix(e$indep))
  expect_equal(dim(e$indep), c(1000, 3))
  expect_false(anyNA(e$indep))
})

test_that("print, dim, and plot methods work for MS_Model objects", {
  data(dep, package = "markovswitch")
  data(indep, package = "markovswitch")

  nr <- 100
  m_norm <- ms_fit_matrix(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, dist = "Normal")
  m_t <- ms_fit_matrix(dep[1:nr], indep[1:nr, ], S = c(1, 0, 0), k = 2, dist = "t")
  m_only_s <- ms_fit_matrix(dep[1:nr], indep[1:nr, 1:2], S = c(1, 1), k = 2, dist = "Normal")

  out_norm <- capture.output(print(m_norm))
  expect_true(any(grepl("Markov Switching Regression Model", out_norm)))
  expect_true(any(grepl("Distribution:.*Normal", out_norm)))
  out_norm_sum <- capture.output(print(summary(m_norm)))
  expect_true(any(grepl("Transition Probabilities Matrix", out_norm_sum)))
  expect_true(any(grepl("Expected Regime Durations", out_norm_sum)))

  out_t <- capture.output(print(m_t))
  expect_true(any(grepl("Distribution:.*t", out_t)))
  out_t_sum <- capture.output(print(summary(m_t)))
  expect_true(any(grepl("Degrees of freedom", out_t_sum)))

  out_only_s_sum <- capture.output(print(summary(m_only_s)))
  expect_true(any(grepl("No non-switching parameters", out_only_s_sum)))

  d_norm <- dim(m_norm)
  expect_equal(d_norm, c(nr = 100, nParameter = m_norm@nParameter, k = 2))
  expect_length(capture.output(invisible(dim(m_norm))), 0)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(m_norm))
})

test_that("print and plot methods work for MS_Simul objects including k > 4", {
  set.seed(7)
  P2 <- matrix(c(0.85, 0.15, 0.10, 0.90), nrow = 2, ncol = 2)
  coeff2 <- list(
    P = P2,
    S = c(1, 0),
    nS_param = matrix(0.5, nrow = 1, ncol = 1),
    S_param = matrix(c(0.2, -0.3), nrow = 1, ncol = 2),
    sigma = matrix(c(0.05, 0.01), nrow = 1, ncol = 2),
    v = matrix(c(6, 10), nrow = 1, ncol = 2)
  )
  sim_t <- ms_simulate(nr = 80, coeff = coeff2, k = 2, dist = "t")

  out_sim <- capture.output(print(sim_t))
  expect_true(any(grepl("Simulated Markov Switching Process", out_sim)))
  expect_true(any(grepl("Degrees of freedom", out_sim)))
  expect_true(any(grepl("Transition Probabilities Matrix", out_sim)))

  coeff_ns0 <- list(
    P = P2,
    S = c(1),
    nS_param = matrix(numeric(0), nrow = 0, ncol = 1),
    S_param = matrix(c(0.2, -0.3), nrow = 1, ncol = 2),
    sigma = matrix(c(0.05, 0.01), nrow = 1, ncol = 2)
  )
  sim_ns0 <- ms_simulate(nr = 50, coeff = coeff_ns0, k = 2, dist = "Normal")
  out_ns0 <- capture.output(print(sim_ns0))
  expect_true(any(grepl("No non-switching parameters", out_ns0)))

  k5 <- 5
  P5 <- matrix(0.1 / (k5 - 1), nrow = k5, ncol = k5)
  diag(P5) <- 0.9
  coeff5 <- list(
    P = P5,
    S = c(1, 0),
    nS_param = matrix(0.3, nrow = 1, ncol = 1),
    S_param = matrix(seq(-0.4, 0.4, length.out = k5), nrow = 1, ncol = k5),
    sigma = matrix(rep(0.05, k5), nrow = 1, ncol = k5)
  )
  sim5 <- ms_simulate(nr = 80, coeff = coeff5, k = k5, dist = "Normal")

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(sim_t))
  expect_no_error(plot(sim5))
})
