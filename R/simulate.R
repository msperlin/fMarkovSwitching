#' Simulate a Markov Switching Regression Process
#'
#' Simulates a univariate or multivariate Markov switching regression time
#' series with `k` regimes. Multivariate simulation is automatically selected
#' when `coeff$S` is a list of per-equation switching vectors or `coeff$covMat`
#' is supplied.
#'
#' @param nr Positive integer number of observations to simulate.
#' @param coeff Named list of true model parameters. For univariate models:
#'   - `P`: `k x k` column-stochastic transition probability matrix
#'   - `S`: indicator vector (`1` = switching, `0` = non-switching)
#'   - `nS_param`: `n_nS x 1` matrix of non-switching coefficients
#'   - `S_param`: `n_S x k` matrix of switching coefficients
#'   - `sigma`: `1 x k` matrix of regime scale/standard deviation parameters
#'   - `v`: `1 x k` matrix of degrees of freedom (required when `dist = "t"` or `"st"`)
#'   - `K`: `1 x k` matrix of GED shape parameters (required when `dist = "GED"` or `"sGED"`)
#'   - `skew`: `1 x k` matrix of skewness parameters (required for skewed distributions)
#'
#'   For multivariate models (`nEq >= 2` equations):
#'   - `P`: `k x k` column-stochastic transition probability matrix
#'   - `S`: list of `nEq` indicator vectors
#'   - `nS_param`: list of `nEq` non-switching coefficient matrices
#'   - `S_param`: list of `nEq` switching coefficient matrices (`n_S_eq x k`)
#'   - `covMat`: list of `k` positive-definite `nEq x nEq` covariance matrices
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution for univariate simulation: `"Normal"`, `"t"`,
#'   `"GED"`, `"sNormal"`, `"st"`, or `"sGED"`.
#' @param init_prob Initial state distribution: `"ergodic"` (default, stationary
#'   distribution of `P`), `"uniform"`, `"first"` (always start in regime 1), or
#'   a numeric probability vector of length `k`.
#'
#' @return An S7 object of class `MS_Simul` (univariate) or `MS_MV_Simul`
#'   (multivariate).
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
  if (is.list(coeff$S) || !is.null(coeff$covMat)) {
    return(ms_simulate_mv(nr = nr, coeff = coeff, k = k, init_prob = init_prob))
  }
  valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
  if (!is.character(dist) || length(dist) != 1L || !(dist %in% valid_dists)) {
    cli::cli_abort("`dist` must be one of {.val {valid_dists}}.")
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
  bdist <- base_sym_dist(dist)
  if (bdist == "t" && (is.null(coeff$v) || ncol(coeff$v) != k || any(coeff$v <= 0))) {
    cli::cli_abort("For `dist = '{dist}'`, `coeff$v` must be a 1 x {k} matrix of positive degrees of freedom.")
  }
  if (bdist == "GED" && (is.null(coeff$K) || ncol(coeff$K) != k || any(coeff$K <= 0))) {
    cli::cli_abort("For `dist = '{dist}'`, `coeff$K` must be a 1 x {k} matrix of positive GED shape parameters.")
  }
  if (is_skew_dist(dist) && (is.null(coeff$skew) || ncol(coeff$skew) != k || any(coeff$skew <= 0))) {
    cli::cli_abort("For `dist = '{dist}'`, `coeff$skew` must be a 1 x {k} matrix of positive skewness parameters.")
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
    dp_i <- if (bdist == "t") coeff$v[1L, i] else if (bdist == "GED") coeff$K[1L, i] else NULL
    sk_i <- if (is_skew_dist(dist)) coeff$skew[1L, i] else 1
    rndError[, i] <- ms_draw_univariate_innov(nr, dist, coeff$sigma[1L, i], dp_i, sk_i)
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
