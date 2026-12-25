# First absolute moment E[|Z_sym|] for Fernandez-Steel mean-0 centering
fs_first_abs_moment <- function(base_dist, dparam_val = NULL) {
  if (base_dist == "Normal") {
    return(sqrt(2 / pi))
  }
  if (base_dist == "t") {
    v <- as.numeric(dparam_val)
    if (is.finite(v) && v > 1.05) {
      return(sqrt(v / pi) * exp(lgamma(0.5 * (v - 1)) - lgamma(0.5 * v)))
    }
    return(sqrt(2 / pi))
  }
  K <- as.numeric(dparam_val)
  (2^K) * exp(lgamma(2 * K) - lgamma(K))
}

# Draw univariate innovations for Normal, Student-t, GED, and mean-0 centered
# Fernandez-Steel skewed variants (sNormal, st, sGED)
ms_draw_univariate_innov <- function(n, dist, sigma_val, dparam_val = NULL, skew_val = 1) {
  base_dist <- sub("^s", "", dist)
  is_skew <- startsWith(dist, "s")
  if (!is_skew) {
    if (base_dist == "Normal") {
      return(stats::rnorm(n, mean = 0, sd = sigma_val))
    } else if (base_dist == "t") {
      return(stats::rt(n, df = dparam_val) * sigma_val)
    } else {
      u <- stats::rgamma(n, shape = dparam_val, rate = 0.5)
      sgn <- ifelse(stats::runif(n) < 0.5, -1, 1)
      return(sgn * (u^dparam_val) * sigma_val)
    }
  }
  # Mean-0 centered Fernandez-Steel skewed draw with skewness xi = skew_val > 0
  xi <- skew_val
  p_pos <- xi^2 / (1 + xi^2)
  u_side <- stats::runif(n)
  z_abs <- if (base_dist == "Normal") {
    abs(stats::rnorm(n))
  } else if (base_dist == "t") {
    abs(stats::rt(n, df = dparam_val))
  } else {
    (stats::rgamma(n, shape = dparam_val, rate = 0.5))^dparam_val
  }
  z <- ifelse(u_side < p_pos, xi * z_abs, -z_abs / xi)
  ez <- fs_first_abs_moment(base_dist, dparam_val) * (xi - 1 / xi)
  (z - ez) * sigma_val
}

# Normalize user-supplied coeff list (auto-coercing plain vectors and accepting
# fit@Coeff aliases indep_S / indep_nS)
normalize_sim_coeff_uni <- function(coeff, k, dist) {
  if (is.null(coeff$S_param) && !is.null(coeff$indep_S)) {
    coeff$S_param <- coeff$indep_S
  }
  if (is.null(coeff$nS_param) && !is.null(coeff$indep_nS)) {
    coeff$nS_param <- coeff$indep_nS
  }
  if (!is.null(coeff$sigma) && !is.matrix(coeff$sigma)) {
    sig_v <- as.numeric(coeff$sigma)
    if (length(sig_v) == 1L) sig_v <- rep(sig_v, k)
    coeff$sigma <- matrix(sig_v, nrow = 1L, ncol = length(sig_v))
  }
  n_S <- if (!is.null(coeff$S)) sum(coeff$S == 1) else NA_integer_
  n_nS <- if (!is.null(coeff$S)) sum(coeff$S == 0) else NA_integer_

  if (is.null(coeff$nS_param) && identical(n_nS, 0L)) {
    coeff$nS_param <- matrix(numeric(0), nrow = 0L, ncol = 1L)
  } else if (!is.null(coeff$nS_param) && !is.matrix(coeff$nS_param)) {
    coeff$nS_param <- matrix(as.numeric(coeff$nS_param), ncol = 1L)
  }
  if (!is.null(coeff$S_param) && !is.matrix(coeff$S_param)) {
    sp_v <- as.numeric(coeff$S_param)
    if (!is.na(n_S) && n_S > 0L && length(sp_v) == n_S * k) {
      coeff$S_param <- matrix(sp_v, nrow = n_S, ncol = k)
    } else if (length(sp_v) == k) {
      coeff$S_param <- matrix(sp_v, nrow = 1L, ncol = k)
    }
  }
  for (nm in c("v", "K", "skew")) {
    if (!is.null(coeff[[nm]]) && !is.matrix(coeff[[nm]])) {
      val <- as.numeric(coeff[[nm]])
      if (length(val) == 1L) val <- rep(val, k)
      coeff[[nm]] <- matrix(val, nrow = 1L, ncol = length(val))
    }
  }
  coeff
}

#' Simulate a Markov Switching Regression Process
#'
#' Simulates a univariate or multivariate Markov switching regression time
#' series with `k` regimes. Accepts either a parameter list (plain numeric
#' vectors are automatically coerced to matrices) or a fitted [MS_Model] /
#' [MS_MV_Model] object. Multivariate simulation is automatically selected
#' when `coeff$S` is a list of per-equation switching vectors, `coeff$covMat`
#' is supplied, or `coeff` is an [MS_MV_Model].
#'
#' @param nr Positive integer number of observations to simulate.
#' @param coeff Either a fitted [MS_Model] / [MS_MV_Model] object, or a named
#'   list of true model parameters. For univariate models:
#'   - `P`: `k x k` column-stochastic transition probability matrix
#'   - `S`: indicator vector (`1` = switching, `0` = non-switching)
#'   - `nS_param` (or `indep_nS`): `n_nS x 1` matrix or length-`n_nS` vector
#'     of non-switching coefficients (optional when all variables switch)
#'   - `S_param` (or `indep_S`): `n_S x k` matrix (or length-`k` vector when
#'     `n_S == 1`) of switching coefficients
#'   - `sigma`: `1 x k` matrix or length-`k` vector of regime scale parameters
#'   - `v`: `1 x k` matrix or vector of degrees of freedom (`dist = "t"` / `"st"`)
#'   - `K`: `1 x k` matrix or vector of GED shape parameters (`dist = "GED"` / `"sGED"`)
#'   - `skew`: `1 x k` matrix or vector of skewness parameters (skewed distributions)
#'
#'   For multivariate models (`nEq >= 2` equations):
#'   - `P`: `k x k` column-stochastic transition probability matrix
#'   - `S`: list of `nEq` indicator vectors
#'   - `nS_param` (or `indep_nS`): list of `nEq` non-switching coefficient matrices
#'   - `S_param` (or `indep_S`): list of `nEq` switching coefficient matrices (`n_S_eq x k`)
#'   - `covMat`: list of `k` positive-definite `nEq x nEq` covariance matrices
#' @param k Integer number of regimes (`>= 2`). Automatically inferred when
#'   `coeff` is a fitted model object.
#' @param dist Error distribution for univariate simulation: `"Normal"`, `"t"`,
#'   `"GED"`, `"sNormal"`, `"st"`, or `"sGED"`. Automatically inferred when
#'   `coeff` is a fitted [MS_Model].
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
#'   nS_param = c(0.5, -0.2),
#'   S_param = c(0.2, -0.3),
#'   sigma = c(0.05, 0.01)
#' )
#' sim <- ms_simulate(nr = 200, coeff = coeff, k = 2, dist = "Normal")
#' print(sim)
ms_simulate <- function(nr, coeff, k = 2L, dist = "Normal", init_prob = "ergodic") {
  if (S7::S7_inherits(coeff, MS_Model)) {
    k <- as.integer(coeff@k)
    dist <- coeff@distrib
    c_in <- coeff@Coeff
    c_in$S <- coeff@sizeModel$S
    c_in$S_param <- c_in$indep_S
    c_in$nS_param <- c_in$indep_nS
    coeff <- c_in
  } else if (S7::S7_inherits(coeff, MS_MV_Model)) {
    k <- as.integer(coeff@k)
    c_in <- coeff@Coeff
    c_in$S <- coeff@sizeModel$S
    c_in$S_param <- c_in$indep_S
    c_in$nS_param <- c_in$indep_nS
    return(ms_simulate_mv(nr = nr, coeff = c_in, k = k, init_prob = init_prob))
  }
  if (is.list(coeff$S) || !is.null(coeff$covMat)) {
    if (is.null(coeff$S_param) && !is.null(coeff$indep_S)) coeff$S_param <- coeff$indep_S
    if (is.null(coeff$nS_param) && !is.null(coeff$indep_nS)) coeff$nS_param <- coeff$indep_nS
    return(ms_simulate_mv(nr = nr, coeff = coeff, k = k, init_prob = init_prob))
  }
  valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
  if (!is.character(dist) || length(dist) != 1L || !(dist %in% valid_dists)) {
    cli::cli_abort("`dist` must be one of {.val {valid_dists}}.")
  }
  if (!is.numeric(nr) || length(nr) != 1L || nr <= 0) {
    cli::cli_abort("`nr` must be a positive integer.")
  }
  coeff <- normalize_sim_coeff_uni(coeff, k = as.integer(k), dist = dist)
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
