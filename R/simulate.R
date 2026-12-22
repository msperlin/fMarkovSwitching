#' Simulate a Markov Switching Regression Process
#'
#' Simulates a univariate Markov switching regression time series with `k`
#' regimes and Normal, Student-t, or GED innovations.
#'
#' @param nr Positive integer number of observations to simulate.
#' @param coeff Named list of true model parameters containing:
#'   - `P`: `k x k` column-stochastic transition probability matrix
#'   - `S`: indicator vector (`1` = switching, `0` = non-switching)
#'   - `nS_param`: `n_nS x 1` matrix of non-switching coefficients
#'   - `S_param`: `n_S x k` matrix of switching coefficients
#'   - `sigma`: `1 x k` matrix of regime scale/standard deviation parameters
#'   - `v`: `1 x k` matrix of degrees of freedom (required when `dist = "t"`)
#'   - `K`: `1 x k` matrix of GED shape parameters (required when `dist = "GED"`)
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"`, `"t"`, or `"GED"`.
#' @param init_prob Initial state distribution: `"ergodic"` (default, stationary
#'   distribution of `P`), `"uniform"`, `"first"` (always start in regime 1), or
#'   a numeric probability vector of length `k`.
#'
#' @return An S7 object of class [MS_Simul].
#' @export
#' @examples
#' set.seed(123)
#' P <- matrix(c(0.85, 0.15, 0.10, 0.90), nrow = 2, ncol = 2)
#' coeff <- list(
#'   P = P,
#'   S = c(1, 0, 0),
#'   nS_param = matrix(c(0.5, -0.2), nrow = 2, ncol = 1),
#'   S_param = matrix(c(0.2, -0.3), nrow = 1, ncol = 2),
#'   sigma = matrix(c(0.05, 0.01), nrow = 1, ncol = 2)
#' )
#' sim <- ms_simulate(nr = 200, coeff = coeff, k = 2, dist = "Normal")
#' print(sim)
ms_simulate <- function(nr, coeff, k = 2L, dist = "Normal", init_prob = "ergodic") {
  if (!is.character(dist) || length(dist) != 1L || !(dist %in% c("Normal", "t", "GED"))) {
    cli::cli_abort("`dist` must be {.val Normal}, {.val t}, or {.val GED}.")
  }
  if (!is.numeric(nr) || length(nr) != 1L || nr <= 0) {
    cli::cli_abort("`nr` must be a positive integer.")
  }
  if (!is.matrix(coeff$P) || ncol(coeff$P) != nrow(coeff$P)) {
    cli::cli_abort("`coeff$P` must be a square matrix.")
  }
  if (ncol(coeff$P) != k || nrow(coeff$P) != k) {
    cli::cli_abort("`coeff$P` must have dimensions {k} x {k}.")
  }
  col_sums <- colSums(coeff$P)
  if (any(col_sums > 1.0001) || any(col_sums < 0.999)) {
    cli::cli_abort("Each column of `coeff$P` must sum to 1.")
  }
  if (any(coeff$P < 0) || any(coeff$P > 1)) {
    cli::cli_abort("All entries of `coeff$P` must lie in [0, 1].")
  }
  if (any(coeff$sigma < 0)) {
    cli::cli_abort("All values in `coeff$sigma` must be non-negative.")
  }
  if (!all(coeff$S %in% c(0, 1))) {
    cli::cli_abort("`coeff$S` must contain only `0` and `1` values.")
  }
  if (nrow(coeff$nS_param) != sum(coeff$S == 0)) {
    cli::cli_abort("`nrow(coeff$nS_param)` ({nrow(coeff$nS_param)}) must equal the number of zeros in `coeff$S` ({sum(coeff$S == 0)}).")
  }
  if (nrow(coeff$S_param) != sum(coeff$S == 1)) {
    cli::cli_abort("`nrow(coeff$S_param)` ({nrow(coeff$S_param)}) must equal the number of ones in `coeff$S` ({sum(coeff$S == 1)}).")
  }
  if (ncol(coeff$S_param) != k) {
    cli::cli_abort("`ncol(coeff$S_param)` ({ncol(coeff$S_param)}) must equal `k` ({k}).")
  }
  if (dist == "t" && (is.null(coeff$v) || ncol(coeff$v) != k || any(coeff$v <= 0))) {
    cli::cli_abort("For `dist = 't'`, `coeff$v` must be a 1 x {k} matrix of positive degrees of freedom.")
  }
  if (dist == "GED" && (is.null(coeff$K) || ncol(coeff$K) != k || any(coeff$K <= 0))) {
    cli::cli_abort("For `dist = 'GED'`, `coeff$K` must be a 1 x {k} matrix of positive GED shape parameters.")
  }

  nr <- as.integer(nr)
  k <- as.integer(k)

  u <- stats::runif(nr)
  States <- simulate_states_cpp(nr, coeff$P, u, init_prob = init_prob)

  nIndep <- length(coeff$S)
  S_S <- which(coeff$S == 1)
  S_nS <- which(coeff$S == 0)

  indep <- matrix(stats::rnorm(nr * nIndep), nrow = nr, ncol = nIndep)
  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]

  rndError <- matrix(0, nrow = nr, ncol = k)
  for (i in seq_len(k)) {
    if (dist == "Normal") {
      rndError[, i] <- coeff$sigma[1L, i] * stats::rnorm(nr)
    } else if (dist == "t") {
      rndError[, i] <- coeff$sigma[1L, i] * stats::rt(nr, df = coeff$v[1L, i])
    } else {
      K_i <- coeff$K[1L, i]
      signs <- ifelse(stats::runif(nr) < 0.5, -1, 1)
      rndError[, i] <- coeff$sigma[1L, i] * signs * (stats::rgamma(nr, shape = K_i, rate = 0.5)^K_i)
    }
  }

  onesVec <- matrix(1, nrow = k, ncol = 1L)
  nS_contrib <- if (length(S_nS) > 0L) indep_nS %*% coeff$nS_param else matrix(0, nrow = nr, ncol = 1L)
  Sim_x <- nS_contrib + (States * (indep_S %*% coeff$S_param)) %*% onesVec + (States * rndError) %*% onesVec

  MS_Simul(
    nr = nr,
    dep = Sim_x,
    Coeff = coeff,
    trueStates = States,
    indep = indep,
    k = k,
    S = as.numeric(coeff$S),
    distrib = dist
  )
}

#' Simulate a Markov Switching Regression Process (Legacy Interface)
#'
#' Backward-compatible wrapper around [ms_simulate()].
#'
#' @param nr Positive integer number of observations.
#' @param Coeff List of true parameters (see [ms_simulate()]).
#' @param k Integer number of regimes (`>= 2`).
#' @param distrib Error distribution: `"Normal"`, `"t"`, or `"GED"`.
#'
#' @return An S7 object of class [MS_Simul].
#' @export
MS_Regress_Simul <- function(nr, Coeff, k, distrib = "Normal") {
  ms_simulate(nr = nr, coeff = Coeff, k = k, dist = distrib, init_prob = "first")
}
