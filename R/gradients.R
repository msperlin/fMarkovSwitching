# Analytical gradients for univariate Markov switching models via Fisher's identity:
#   d/dtheta log p(y_{1:T} | theta) = E_{S | y, theta}[ d/dtheta log p(y_{1:T}, S_{1:T} | theta) ]
#
# Supports Normal, Student-t, and GED distributions, switching/non-switching sigma
# and tail parameters, fixed constraints (const_coeff), NA observations, constant
# and TVTP transition probabilities, and exact ergodic initial-state differentiation.

ergodic_grad_adj <- function(P, init_prob_vec, smooth1) {
  k <- nrow(P)
  M <- diag(k) - P
  M[k, ] <- 1
  v <- smooth1 / pmax(init_prob_vec, 1e-300)
  lam <- tryCatch(as.numeric(solve(t(M), v)), error = function(e) rep(0, k))
  if (!all(is.finite(lam))) {
    lam <- rep(0, k)
  }
  lam
}

univariate_grad_unc <- function(theta_free, dep, indep_S, indep_nS, spec,
                                init_prob = "ergodic", tvtp_indep = NULL) {
  k <- spec$k
  dist <- spec$dist
  if (!(dist %in% c("Normal", "t", "GED"))) {
    return(NULL)
  }

  raw_p <- unpack_free_unconstrained(theta_free, spec)
  Coeff <- unpack_raw_params(raw_p, k, spec$n_S, spec$n_nS, dist, n_z = spec$n_z)
  dep_vec <- as.numeric(dep)
  nr <- length(dep_vec)

  ld <- compute_log_densities(dep_vec, indep_S, indep_nS, Coeff, k, dist)
  cond_mean <- ld$condMean

  has_tvtp <- isTRUE(spec$has_tvtp)
  if (has_tvtp) {
    P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
    P0 <- P_arr[, , 1L]
    ip <- resolve_init_prob(init_prob, P0)
    hf <- hamilton_filter_tvtp_cpp(ld$log_lik, P_arr, init_prob = ip)
    smooth <- kim_smoother_tvtp_cpp(hf$filt_prob, hf$pred_prob, P_arr)
  } else {
    P <- Coeff$P
    ip <- resolve_init_prob(init_prob, P)
    hf <- hamilton_filter_cpp(ld$log_lik, P, init_prob = ip)
    smooth <- kim_smoother_cpp(hf$filt_prob, hf$pred_prob, P)
  }

  # Zero weights for missing observations in emission score
  obs_ok <- is.finite(dep_vec)
  W <- smooth
  if (!all(obs_ok)) {
    W[!obs_ok, ] <- 0
  }

  # Emission partial derivatives per observation & regime
  d_mu <- matrix(0, nrow = nr, ncol = k)
  d_log_sig <- numeric(k)
  d_eta_dp <- numeric(k)

  for (j in seq_len(k)) {
    sig_j <- Coeff$sigma[1L, j]
    w_j <- W[, j]
    e_j <- ifelse(obs_ok, dep_vec - cond_mean[, j], 0)
    z_j <- e_j / sig_j

    if (dist == "Normal") {
      d_mu[, j] <- w_j * (z_j / sig_j)
      d_log_sig[j] <- sum(w_j * (z_j^2 - 1))
    } else if (dist == "t") {
      v_j <- Coeff$v[1L, j]
      denom <- v_j + z_j^2
      d_mu[, j] <- w_j * ((v_j + 1) / denom) * (z_j / sig_j)
      d_log_sig[j] <- sum(w_j * ((v_j + 1) * z_j^2 / denom - 1))
      d_v <- 0.5 * (digamma(0.5 * (v_j + 1)) - digamma(0.5 * v_j) - 1 / v_j -
                      log1p(z_j^2 / v_j) + (v_j + 1) * z_j^2 / (v_j * denom))
      d_eta_dp[j] <- (v_j - 1) * sum(w_j * d_v)
    } else {
      # GED: log f = -(K+1)log(2) - log(sig) - lgamma(K+1) - 0.5 * |z|^(1/K)
      K_j <- Coeff$K[1L, j]
      abs_z <- abs(z_j)
      nz <- obs_ok & (abs_z > 0)
      pow_z <- numeric(nr)
      pow_z[nz] <- abs_z[nz]^(1 / K_j)

      d_mu_j <- numeric(nr)
      d_mu_j[nz] <- (0.5 / (K_j * sig_j)) * sign(z_j[nz]) * (abs_z[nz]^(1 / K_j - 1))
      d_mu[, j] <- w_j * d_mu_j

      d_log_sig[j] <- sum(w_j * (0.5 / K_j * pow_z - 1))

      d_K <- rep(-log(2) - digamma(K_j + 1), nr)
      d_K[nz] <- d_K[nz] + (0.5 / (K_j^2)) * pow_z[nz] * log(abs_z[nz])
      d_eta_dp[j] <- K_j * sum(w_j * d_K)
    }
  }

  grad <- numeric(0)

  # 1. Sigma gradient (with respect to log(sigma))
  free_sig <- is.na(spec$sig_fixed)
  if (any(free_sig)) {
    if (spec$switching_sigma) {
      grad <- c(grad, d_log_sig[free_sig])
    } else {
      grad <- c(grad, sum(d_log_sig))
    }
  }

  # 2. Non-switching mean coefficients
  if (spec$n_nS > 0L) {
    free_nS <- is.na(spec$nS_fixed)
    if (any(free_nS)) {
      g_nS <- as.numeric(crossprod(indep_nS, rowSums(d_mu)))
      grad <- c(grad, g_nS[free_nS])
    }
  }

  # 3. Switching mean coefficients (column-major: n_S x k)
  free_S <- is.na(spec$S_fixed)
  if (any(free_S)) {
    g_S <- as.numeric(crossprod(indep_S, d_mu))
    grad <- c(grad, g_S[free_S])
  }

  # 4. Distribution shape parameter gradient (eta_v or eta_K)
  if (dist %in% c("t", "GED")) {
    free_dp <- is.na(spec$dp_fixed)
    if (any(free_dp)) {
      if (spec$switching_dist) {
        grad <- c(grad, d_eta_dp[free_dp])
      } else {
        grad <- c(grad, sum(d_eta_dp))
      }
    }
  }

  # 5. Transition probabilities gradient
  is_ergodic <- is.null(init_prob) || identical(init_prob, "ergodic")
  if (!has_tvtp) {
    N_ji <- kim_joint_sum_cpp(hf$filt_prob, hf$pred_prob, smooth, P)
    N_col <- colSums(N_ji)
    lam <- if (is_ergodic) ergodic_grad_adj(P, ip, smooth[1L, ]) else rep(0, k)

    for (j in spec$free_P_cols) {
      # Transition term: N[i, j] - N_col[j] * P[i, j] for i = 1..k-1
      g_col <- N_ji[1:(k - 1L), j] - N_col[j] * P[1:(k - 1L), j]
      if (is_ergodic) {
        dot_lp <- sum(lam[1:(k - 1L)] * P[1:(k - 1L), j])
        g_col <- g_col + ip[j] * P[1:(k - 1L), j] * (lam[1:(k - 1L)] - dot_lp)
      }
      grad <- c(grad, g_col)
    }
  } else {
    # TVTP: compute per-step joint smoothed transitions for t = 2..nr
    n_z <- spec$n_z
    g_tvtp <- numeric(0)
    lam <- if (is_ergodic) ergodic_grad_adj(P0, ip, smooth[1L, ]) else rep(0, k)

    # Precompute joint smoothed xi_{t, t-1|T}(i, j) for t = 2..nr
    # xi_joint[t, i, j] = smooth[t, i] * P_arr[i, j, t] * filt[t-1, j] / pred[t, i]
    t_idx <- 2:nr
    filt_prev <- hf$filt_prob[t_idx - 1L, , drop = FALSE]
    smooth_curr <- smooth[t_idx, , drop = FALSE]
    pred_curr <- pmax(hf$pred_prob[t_idx, , drop = FALSE], 1e-300)
    ratio_curr <- smooth_curr / pred_curr
    Z_t <- tvtp_indep[t_idx, , drop = FALSE]
    z1 <- tvtp_indep[1L, ]

    for (j in seq_len(k)) {
      # Compute sum_i xi_joint[t, i, j] = smooth[t-1, j]
      s_prev_j <- smooth[t_idx - 1L, j]
      dot_lp <- if (is_ergodic) sum(lam[1:(k - 1L)] * P0[1:(k - 1L), j]) else 0
      for (i in seq_len(k - 1L)) {
        p_ijt <- P_arr[i, j, t_idx]
        xi_ij <- ratio_curr[, i] * p_ijt * filt_prev[, j]
        w_t <- xi_ij - s_prev_j * p_ijt
        g_ij <- as.numeric(crossprod(Z_t, w_t))
        if (is_ergodic) {
          g_ij <- g_ij + (ip[j] * P0[i, j] * (lam[i] - dot_lp)) * z1
        }
        g_tvtp <- c(g_tvtp, g_ij)
      }
    }
    grad <- c(grad, g_tvtp)
  }

  grad
}
