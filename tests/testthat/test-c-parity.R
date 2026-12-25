# Direct C-vs-R numerical parity tests for all C entry points in src/hamilton_filter.c

hamilton_filter_r_ref <- function(log_lik, P, init_prob) {
  nr <- nrow(log_lik)
  k <- ncol(log_lik)
  filt <- matrix(0, nr, k)
  pred <- matrix(0, nr, k)
  log_ft <- numeric(nr)
  ll <- 0
  for (t in seq_len(nr)) {
    p_pred <- if (t == 1L) init_prob else as.numeric(P %*% filt[t - 1L, ])
    p_pred <- pmax(p_pred, 0)
    s <- sum(p_pred)
    p_pred <- if (s > 0) p_pred / s else rep(1 / k, k)
    pred[t, ] <- p_pred
    if (any(is.na(log_lik[t, ]))) {
      log_ft[t] <- 0
      filt[t, ] <- p_pred
    } else {
      lw <- log(pmax(p_pred, 1e-300)) + log_lik[t, ]
      m <- max(lw)
      lse <- m + log(sum(exp(lw - m)))
      log_ft[t] <- lse
      ll <- ll + lse
      filt[t, ] <- exp(lw - lse)
    }
  }
  list(LL = ll, filtProb = filt, predProb = pred, log_ft = log_ft)
}

kim_smoother_r_ref <- function(filt, pred, P) {
  nr <- nrow(filt)
  k <- ncol(filt)
  sm <- filt
  if (nr < 2L) return(sm)
  for (t in seq.int(nr - 1L, 1L, by = -1L)) {
    ratio <- sm[t + 1L, ] / pmax(pred[t + 1L, ], 1e-300)
    w <- as.numeric(t(P) %*% ratio)
    s <- filt[t, ] * w
    sm[t, ] <- s / sum(s)
  }
  sm
}

viterbi_r_ref <- function(log_lik, P, init_prob) {
  nr <- nrow(log_lik)
  k <- ncol(log_lik)
  logP <- log(pmax(P, 1e-300))
  delta <- matrix(-Inf, nr, k)
  psi <- matrix(1L, nr, k)
  ll1 <- ifelse(is.na(log_lik[1L, ]), 0, log_lik[1L, ])
  delta[1L, ] <- log(pmax(init_prob, 1e-300)) + ll1
  if (nr >= 2L) {
    for (t in 2:nr) {
      llt <- ifelse(is.na(log_lik[t, ]), 0, log_lik[t, ])
      for (i in seq_len(k)) {
        scores <- delta[t - 1L, ] + logP[i, ]
        best_j <- which.max(scores)
        psi[t, i] <- best_j
        delta[t, i] <- scores[best_j] + llt[i]
      }
    }
  }
  path <- integer(nr)
  path[nr] <- which.max(delta[nr, ])
  if (nr >= 2L) {
    for (t in seq.int(nr - 1L, 1L, by = -1L)) {
      path[t] <- psi[t + 1L, path[t + 1L]]
    }
  }
  path
}

test_that("hamilton_filter_cpp, kim_smoother_cpp, kim_joint_sum_cpp, and viterbi_cpp match pure R", {
  set.seed(101)
  nr <- 60L
  k <- 3L
  ll_mat <- matrix(rnorm(nr * k, -1, 0.8), nrow = nr, ncol = k)
  ll_mat[c(5L, 25L, 26L), ] <- NA_real_
  P <- rbind(
    c(0.85, 0.10, 0.05),
    c(0.10, 0.80, 0.15),
    c(0.05, 0.10, 0.80)
  )
  ip <- c(0.5, 0.3, 0.2)

  hf_c <- hamilton_filter_cpp(ll_mat, P, init_prob = ip)
  hf_r <- hamilton_filter_r_ref(ll_mat, P, init_prob = ip)
  expect_equal(hf_c$ll, hf_r$LL, tolerance = 1e-11)
  expect_equal(hf_c$filt_prob, hf_r$filtProb, tolerance = 1e-11)
  expect_equal(hf_c$pred_prob, hf_r$predProb, tolerance = 1e-11)
  expect_equal(hf_c$log_ft, hf_r$log_ft, tolerance = 1e-11)

  sm_c <- kim_smoother_cpp(hf_c$filt_prob, hf_c$pred_prob, P)
  sm_r <- kim_smoother_r_ref(hf_r$filtProb, hf_r$predProb, P)
  expect_equal(sm_c, sm_r, tolerance = 1e-11)

  # Joint sum parity: sum_{t=2}^T P(S_t = i, S_{t-1} = j | Y_{1:T})
  js_c <- kim_joint_sum_cpp(hf_c$filt_prob, hf_c$pred_prob, sm_c, P)
  js_r <- matrix(0, k, k)
  for (t in 2:nr) {
    ratio <- sm_r[t, ] / pmax(hf_r$predProb[t, ], 1e-300)
    for (i in seq_len(k)) {
      for (j in seq_len(k)) {
        js_r[i, j] <- js_r[i, j] + P[i, j] * hf_r$filtProb[t - 1L, j] * ratio[i]
      }
    }
  }
  expect_equal(js_c, js_r, tolerance = 1e-11)

  vit_c <- viterbi_cpp(ll_mat, P, init_prob = ip)
  vit_r <- viterbi_r_ref(ll_mat, P, init_prob = ip)
  expect_identical(vit_c, vit_r)
})

test_that("TVTP C entry points (filter, smoother, viterbi) match pure R and constant-P", {
  set.seed(202)
  nr <- 50L
  k <- 3L
  ll_mat <- matrix(rnorm(nr * k, -1, 0.7), nrow = nr, ncol = k)
  ll_mat[12L, ] <- NA_real_

  P_arr <- array(0, dim = c(k, k, nr))
  for (t in seq_len(nr)) {
    raw <- matrix(runif(k * k, 0.1, 1.0), k, k)
    diag(raw) <- diag(raw) + 2.0
    P_arr[, , t] <- sweep(raw, 2L, colSums(raw), "/")
  }
  ip <- c(0.4, 0.4, 0.2)

  hf_c <- hamilton_filter_tvtp_cpp(ll_mat, P_arr, init_prob = ip)
  # Pure-R TVTP reference
  filt <- matrix(0, nr, k)
  pred <- matrix(0, nr, k)
  ll <- 0
  for (t in seq_len(nr)) {
    p_pred <- if (t == 1L) ip else as.numeric(P_arr[, , t] %*% filt[t - 1L, ])
    pred[t, ] <- p_pred / sum(p_pred)
    if (any(is.na(ll_mat[t, ]))) {
      filt[t, ] <- pred[t, ]
    } else {
      lw <- log(pmax(pred[t, ], 1e-300)) + ll_mat[t, ]
      m <- max(lw)
      lse <- m + log(sum(exp(lw - m)))
      ll <- ll + lse
      filt[t, ] <- exp(lw - lse)
    }
  }
  expect_equal(hf_c$ll, ll, tolerance = 1e-11)
  expect_equal(hf_c$filt_prob, filt, tolerance = 1e-11)
  expect_equal(hf_c$pred_prob, pred, tolerance = 1e-11)

  sm_c <- kim_smoother_tvtp_cpp(hf_c$filt_prob, hf_c$pred_prob, P_arr)
  sm_r <- filt
  for (t in seq.int(nr - 1L, 1L, by = -1L)) {
    ratio <- sm_r[t + 1L, ] / pmax(pred[t + 1L, ], 1e-300)
    s <- filt[t, ] * as.numeric(t(P_arr[, , t + 1L]) %*% ratio)
    sm_r[t, ] <- s / sum(s)
  }
  expect_equal(sm_c, sm_r, tolerance = 1e-11)

  # Constant P_arr must match time-homogeneous viterbi_cpp
  P0 <- P_arr[, , 1L]
  P_const <- array(rep(P0, nr), dim = c(k, k, nr))
  expect_identical(
    viterbi_tvtp_cpp(ll_mat, P_const, init_prob = ip),
    viterbi_cpp(ll_mat, P0, init_prob = ip)
  )
})

test_that("hamilton_filter_sparse_cpp matches dense expanded-state hamilton_filter_cpp", {
  set.seed(303)
  k <- 2L
  p <- 2L
  st_tbl <- msm_build_state_table(k, p)
  M <- nrow(st_tbl$grid)
  nr <- 40L
  log_dens <- matrix(rnorm(nr * M, -1, 0.5), nrow = nr, ncol = M)
  log_dens[10L, ] <- NA_real_
  P <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2)
  P_exp <- msm_expand_P(P, st_tbl, k)
  ip_exp <- msm_expand_init_prob(P, st_tbl, "ergodic", p)

  hf_dense <- hamilton_filter_cpp(log_dens, P_exp, init_prob = ip_exp)
  hf_sparse <- hamilton_filter_sparse_cpp(
    log_dens = log_dens,
    P = P,
    from_map = st_tbl$from_map,
    s_cur = as.integer(st_tbl$grid[, 1L]),
    s_prev = as.integer(st_tbl$grid[, 2L]),
    init_prob = ip_exp
  )
  expect_equal(hf_sparse$ll, hf_dense$ll, tolerance = 1e-11)
  expect_equal(hf_sparse$filt_prob, hf_dense$filt_prob, tolerance = 1e-11)
  expect_equal(hf_sparse$pred_prob, hf_dense$pred_prob, tolerance = 1e-11)
})

test_that("mvn_log_density_cpp, mvt_log_density_cpp, univariate_log_densities_cpp, and simulate_states_cpp match R", {
  set.seed(404)
  nr <- 40L
  d <- 3L
  A <- matrix(rnorm(d * d), d, d)
  Sigma <- crossprod(A) + diag(0.5, d)
  R_chol <- chol(Sigma)
  E <- matrix(rnorm(nr * d), nr, d)
  E[7L, 2L] <- NA_real_

  # MVN parity
  mvn_c <- mvn_log_density_cpp(E, R_chol)
  Sigma_inv <- solve(Sigma)
  log_det <- as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
  mvn_r <- vapply(seq_len(nr), function(t) {
    if (any(is.na(E[t, ]))) return(NA_real_)
    -0.5 * (d * log(2 * pi) + log_det + as.numeric(E[t, ] %*% Sigma_inv %*% E[t, ]))
  }, numeric(1))
  expect_equal(mvn_c, mvn_r, tolerance = 1e-11)

  # MVT parity
  df <- 6.5
  mvt_c <- mvt_log_density_cpp(E, R_chol, df)
  mvt_r <- vapply(seq_len(nr), function(t) {
    if (any(is.na(E[t, ]))) return(NA_real_)
    q <- as.numeric(E[t, ] %*% Sigma_inv %*% E[t, ])
    lgamma((df + d) / 2) - lgamma(df / 2) - 0.5 * d * log(df * pi) -
      0.5 * log_det - 0.5 * (df + d) * log1p(q / df)
  }, numeric(1))
  expect_equal(mvt_c, mvt_r, tolerance = 1e-11)

  # Univariate Normal, t, GED parity with R
  y <- rnorm(nr)
  y[15L] <- NA_real_
  mu <- cbind(rep(0.2, nr), rep(-0.3, nr))
  sig <- c(0.5, 1.2)
  ll_norm_c <- univariate_log_densities_cpp(y, mu, sig, c(0, 0), "Normal")
  ll_norm_r <- cbind(dnorm(y, mu[, 1L], sig[1L], log = TRUE),
                     dnorm(y, mu[, 2L], sig[2L], log = TRUE))
  expect_equal(ll_norm_c, ll_norm_r, tolerance = 1e-11)

  v <- c(5, 10)
  ll_t_c <- univariate_log_densities_cpp(y, mu, sig, v, "t")
  ll_t_r <- cbind(dt((y - mu[, 1L]) / sig[1L], df = v[1L], log = TRUE) - log(sig[1L]),
                  dt((y - mu[, 2L]) / sig[2L], df = v[2L], log = TRUE) - log(sig[2L]))
  expect_equal(ll_t_c, ll_t_r, tolerance = 1e-11)

  # GED with K = 0.5 equals Normal
  ll_ged_c <- univariate_log_densities_cpp(y, mu, sig, c(0.5, 0.5), "GED")
  expect_equal(ll_ged_c, ll_norm_r, tolerance = 1e-11)

  # simulate_states_cpp deterministic parity given u
  P <- matrix(c(0.85, 0.15, 0.25, 0.75), 2, 2)
  u <- runif(30L)
  st_c <- simulate_states_cpp(30L, P, u, init_prob = c(0.4, 0.6))
  st_r <- matrix(0, 30L, 2L)
  cur <- if (u[1L] <= 0.4) 1L else 2L
  st_r[1L, cur] <- 1
  for (t in 2:30L) {
    cur <- if (u[t] <= P[1L, cur]) 1L else 2L
    st_r[t, cur] <- 1
  }
  expect_equal(st_c, st_r)
})

test_that("C entry points handle edge cases (NaN, nr == 0, k == 1) safely", {
  # k == 1
  ll1 <- matrix(rnorm(10L), nrow = 10L, ncol = 1L)
  P1 <- matrix(1, 1L, 1L)
  hf1 <- hamilton_filter_cpp(ll1, P1, init_prob = 1)
  expect_equal(hf1$ll, sum(ll1), tolerance = 1e-12)
  expect_equal(hf1$filt_prob, matrix(1, 10L, 1L))
  expect_equal(kim_smoother_cpp(hf1$filt_prob, hf1$pred_prob, P1), matrix(1, 10L, 1L))
  expect_identical(viterbi_cpp(ll1, P1, init_prob = 1), rep(1L, 10L))

  # nr == 0 is safely rejected by C bounds validation (no segfault / OOB read)
  ll0 <- matrix(numeric(0), nrow = 0L, ncol = 2L)
  P2 <- matrix(c(0.9, 0.1, 0.1, 0.9), 2L, 2L)
  expect_error(hamilton_filter_cpp(ll0, P2, init_prob = c(0.5, 0.5)), "at least 1 row")
  expect_error(viterbi_cpp(ll0, P2, init_prob = c(0.5, 0.5)), "at least 1 row")

  # NaN in log_lik treated gracefully as missing observation
  ll_nan <- matrix(rnorm(20L), nrow = 10L, ncol = 2L)
  ll_nan[4L, 1L] <- NaN
  hf_nan <- hamilton_filter_cpp(ll_nan, P2, init_prob = c(0.5, 0.5))
  expect_true(is.finite(hf_nan$ll))
  expect_equal(hf_nan$filt_prob[4L, ], hf_nan$pred_prob[4L, ], tolerance = 1e-12)
})
