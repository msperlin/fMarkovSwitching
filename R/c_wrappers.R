# Internal C wrappers and ergodic probability utilities

as_double_mat <- function(x) {
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

as_double_arr <- function(x) {
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

as_int_mat <- function(x) {
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.integer(x)) storage.mode(x) <- "integer"
  x
}

ergodic_probs <- function(P) {
  if (!is.matrix(P)) {
    return(1)
  }
  k <- nrow(P)
  if (k < 1L || any(!is.finite(P))) {
    return(rep(1 / max(k, 1L), max(k, 1L)))
  }
  if (k == 1L) {
    return(1)
  }
  if (k == 2L) {
    p12 <- P[1L, 2L]
    p21 <- P[2L, 1L]
    denom <- p12 + p21
    if (!is.finite(denom) || denom <= 1e-15) {
      return(c(0.5, 0.5))
    }
    pi1 <- min(max(p12 / denom, 1e-12), 1 - 1e-12)
    return(c(pi1, 1 - pi1))
  }
  M <- diag(k) - P
  M[k, ] <- 1
  rhs <- numeric(k)
  rhs[k] <- 1
  pi_vec <- tryCatch(
    as.numeric(solve(M, rhs)),
    error = function(e) {
      A <- rbind(diag(k) - P, rep(1, k))
      b <- c(rep(0, k), 1)
      tryCatch(as.numeric(qr.solve(A, b)), error = function(e2) rep(1 / k, k))
    }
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
    return(as.double(init_prob) / sum(init_prob))
  }
  cli::cli_abort("`init_prob` must be {.val ergodic}, {.val uniform}, {.val first}, or a non-negative numeric vector of length {k}.")
}

hamilton_filter_cpp <- function(log_lik, P, init_prob = NULL) {
  log_lik <- as_double_mat(log_lik)
  P <- as_double_mat(P)
  ip <- as.double(resolve_init_prob(init_prob, P))
  .Call(`_markovswitch_hamilton_filter_c`, log_lik, P, ip)
}

hamilton_filter_tvtp_cpp <- function(log_lik, P_arr, init_prob = NULL) {
  log_lik <- as_double_mat(log_lik)
  P_arr <- as_double_arr(P_arr)
  k <- ncol(log_lik)
  P0 <- matrix(P_arr[, , 1L, drop = FALSE], nrow = k, ncol = k)
  ip <- as.double(resolve_init_prob(init_prob, P0))
  .Call(`_markovswitch_hamilton_filter_tvtp_c`, log_lik, P_arr, ip)
}

hamilton_filter_sparse_cpp <- function(log_dens, P, from_map, s_cur, s_prev,
                                       init_prob = NULL) {
  log_dens <- as_double_mat(log_dens)
  P <- as_double_mat(P)
  from_map <- as_int_mat(from_map)
  s_cur <- as.integer(s_cur)
  s_prev <- as.integer(s_prev)
  M <- ncol(log_dens)
  if (is.null(init_prob)) {
    ip <- rep(1 / M, M)
  } else {
    ip <- as.double(init_prob)
    if (length(ip) != M || any(!is.finite(ip)) || any(ip < 0) || sum(ip) <= 0) {
      cli::cli_abort("`init_prob` must be a non-negative finite numeric vector of length {M}.")
    }
    ip <- ip / sum(ip)
  }
  .Call(
    `_markovswitch_hamilton_filter_sparse_c`,
    log_dens, P, from_map, s_cur, s_prev, ip
  )
}

kim_smoother_cpp <- function(filt_prob, pred_prob, P) {
  .Call(
    `_markovswitch_kim_smoother_c`,
    as_double_mat(filt_prob),
    as_double_mat(pred_prob),
    as_double_mat(P)
  )
}

kim_smoother_tvtp_cpp <- function(filt_prob, pred_prob, P_arr) {
  .Call(
    `_markovswitch_kim_smoother_tvtp_c`,
    as_double_mat(filt_prob),
    as_double_mat(pred_prob),
    as_double_arr(P_arr)
  )
}

kim_joint_sum_cpp <- function(filt_prob, pred_prob, smooth_prob, P) {
  .Call(
    `_markovswitch_kim_joint_sum_c`,
    as_double_mat(filt_prob),
    as_double_mat(pred_prob),
    as_double_mat(smooth_prob),
    as_double_mat(P)
  )
}

simulate_states_cpp <- function(nr, P, u, init_prob = "ergodic") {
  P <- as_double_mat(P)
  ip <- as.double(resolve_init_prob(init_prob, P))
  .Call(`_markovswitch_simulate_states_c`, as.integer(nr), P, as.double(u), ip)
}

mvn_log_density_cpp <- function(E, R_chol) {
  .Call(`_markovswitch_mvn_log_density_c`, as_double_mat(E), as_double_mat(R_chol))
}

mvt_log_density_cpp <- function(E, R_chol, df) {
  .Call(
    `_markovswitch_mvt_log_density_c`,
    as_double_mat(E),
    as_double_mat(R_chol),
    as.double(df)
  )
}

viterbi_cpp <- function(log_lik, P, init_prob = NULL) {
  log_lik <- as_double_mat(log_lik)
  P <- as_double_mat(P)
  ip <- as.double(resolve_init_prob(init_prob, P))
  .Call(`_markovswitch_viterbi_c`, log_lik, P, ip)
}

viterbi_tvtp_cpp <- function(log_lik, P_arr, init_prob = NULL) {
  log_lik <- as_double_mat(log_lik)
  P_arr <- as_double_arr(P_arr)
  k <- ncol(log_lik)
  P0 <- matrix(P_arr[, , 1L, drop = FALSE], nrow = k, ncol = k)
  ip <- as.double(resolve_init_prob(init_prob, P0))
  .Call(`_markovswitch_viterbi_tvtp_c`, log_lik, P_arr, ip)
}

univariate_log_densities_cpp <- function(dep, cond_mean, sigma, dist_param, dist,
                                         skew = NULL) {
  base_dist <- sub("^s", "", dist)
  dcode <- switch(base_dist, Normal = 0L, t = 1L, GED = 2L, 0L)
  if (is.null(skew)) {
    skew <- rep(1, length(sigma))
  }
  .Call(
    `_markovswitch_univariate_log_densities_c`,
    as.double(dep),
    as_double_mat(cond_mean),
    as.double(sigma),
    as.double(dist_param),
    dcode,
    as.double(skew)
  )
}
