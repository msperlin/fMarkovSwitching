# Internal C wrappers and ergodic probability utilities

ergodic_probs <- function(P) {
  k <- nrow(P)
  if (!is.matrix(P) || k < 1L || any(!is.finite(P))) {
    return(rep(1 / max(k, 1L), max(k, 1L)))
  }
  A <- rbind(diag(k) - P, rep(1, k))
  b <- c(rep(0, k), 1)
  pi_vec <- tryCatch(
    as.numeric(qr.solve(A, b)),
    error = function(e) rep(1 / k, k)
  )
  if (length(pi_vec) != k || any(!is.finite(pi_vec)) || any(pi_vec < -1e-6)) {
    return(rep(1 / k, k))
  }
  pi_vec <- pmax(pi_vec, 1e-12)
  pi_vec / sum(pi_vec)
}

resolve_init_prob <- function(init_prob, P) {
  k <- nrow(P)
  if (is.null(init_prob) || identical(init_prob, "ergodic")) {
    return(ergodic_probs(P))
  }
  if (identical(init_prob, "uniform")) {
    return(rep(1 / k, k))
  }
  if (identical(init_prob, "first")) {
    v <- rep(0, k)
    v[1L] <- 1
    return(v)
  }
  if (is.numeric(init_prob) && length(init_prob) == k &&
      all(is.finite(init_prob)) && all(init_prob >= 0) && sum(init_prob) > 0) {
    return(as.numeric(init_prob) / sum(init_prob))
  }
  cli::cli_abort("`init_prob` must be {.val ergodic}, {.val uniform}, {.val first}, or a non-negative numeric vector of length {k}.")
}

hamilton_filter_cpp <- function(log_lik, P, init_prob = NULL) {
  ip <- resolve_init_prob(init_prob, P)
  .Call(`_fMarkovSwitching_hamilton_filter_c`, log_lik, P, ip)
}

hamilton_filter_tvtp_cpp <- function(log_lik, P_arr, init_prob = NULL) {
  k <- ncol(log_lik)
  P0 <- P_arr[, , 1L]
  ip <- resolve_init_prob(init_prob, P0)
  .Call(`_fMarkovSwitching_hamilton_filter_tvtp_c`, log_lik, P_arr, ip)
}

kim_smoother_cpp <- function(filt_prob, pred_prob, P) {
  .Call(`_fMarkovSwitching_kim_smoother_c`, filt_prob, pred_prob, P)
}

kim_smoother_tvtp_cpp <- function(filt_prob, pred_prob, P_arr) {
  .Call(`_fMarkovSwitching_kim_smoother_tvtp_c`, filt_prob, pred_prob, P_arr)
}

kim_joint_sum_cpp <- function(filt_prob, pred_prob, smooth_prob, P) {
  .Call(`_fMarkovSwitching_kim_joint_sum_c`, filt_prob, pred_prob, smooth_prob, P)
}

simulate_states_cpp <- function(nr, P, u, init_prob = "ergodic") {
  ip <- resolve_init_prob(init_prob, P)
  .Call(`_fMarkovSwitching_simulate_states_c`, as.integer(nr), P, u, ip)
}

mvn_log_density_cpp <- function(E, R_chol) {
  .Call(`_fMarkovSwitching_mvn_log_density_c`, E, R_chol)
}

mvt_log_density_cpp <- function(E, R_chol, df) {
  .Call(`_fMarkovSwitching_mvt_log_density_c`, E, R_chol, as.double(df))
}

viterbi_cpp <- function(log_lik, P, init_prob = NULL) {
  ip <- resolve_init_prob(init_prob, P)
  .Call(`_fMarkovSwitching_viterbi_c`, log_lik, P, ip)
}

viterbi_tvtp_cpp <- function(log_lik, P_arr, init_prob = NULL) {
  P0 <- P_arr[, , 1L]
  ip <- resolve_init_prob(init_prob, P0)
  .Call(`_fMarkovSwitching_viterbi_tvtp_c`, log_lik, P_arr, ip)
}

univariate_log_densities_cpp <- function(dep, cond_mean, sigma, dist_param, dist,
                                         skew = NULL) {
  base_dist <- sub("^s", "", dist)
  dcode <- switch(base_dist, Normal = 0L, t = 1L, GED = 2L, 0L)
  if (is.null(skew)) {
    skew <- rep(1, length(sigma))
  }
  .Call(
    `_fMarkovSwitching_univariate_log_densities_c`,
    as.double(dep),
    cond_mean,
    as.double(sigma),
    as.double(dist_param),
    dcode,
    as.double(skew)
  )
}
