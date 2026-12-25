# Analytical gradients for univariate and multivariate Markov switching models
# via Fisher's identity:
#   d/dtheta log p(y_{1:T} | theta) = E_{S | y, theta}[ d/dtheta log p(y_{1:T}, S_{1:T} | theta) ]
#
# Supports:
# - Univariate: Normal, Student-t, GED, and mean-0 Fernandez-Steel skewed variants
#   (sNormal, st, sGED), switching/non-switching sigma and shape/skew parameters,
#   fixed constraints (const_coeff), NA observations, constant & TVTP transitions,
#   and exact ergodic initial-state differentiation.
# - Multivariate: Multivariate Normal and Multivariate Student-t, diagonal and full
#   Cholesky covariance, constant & TVTP transitions, and exact ergodic differentiation.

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

# Shared transition-parameter Fisher-identity gradient (constant P or TVTP)
transition_grad_unc <- function(hf, smooth, ip, k, init_prob,
                                P = NULL, P_arr = NULL, tvtp_indep = NULL,
                                free_P_cols = seq_len(k)) {
  is_ergodic <- is.null(init_prob) || identical(init_prob, "ergodic")
  if (is.null(P_arr)) {
    N_ji <- kim_joint_sum_cpp(hf$filt_prob, hf$pred_prob, smooth, P)
    N_col <- colSums(N_ji)
    lam <- if (is_ergodic) ergodic_grad_adj(P, ip, smooth[1L, ]) else rep(0, k)
    g_out <- numeric(0)
    for (j in free_P_cols) {
      g_col <- N_ji[1:(k - 1L), j] - N_col[j] * P[1:(k - 1L), j]
      if (is_ergodic) {
        dot_lp <- sum(lam[1:(k - 1L)] * P[1:(k - 1L), j])
        g_col <- g_col + ip[j] * P[1:(k - 1L), j] * (lam[1:(k - 1L)] - dot_lp)
      }
      g_out <- c(g_out, g_col)
    }
    return(g_out)
  }

  nr <- nrow(smooth)
  P0 <- matrix(P_arr[, , 1L, drop = FALSE], nrow = k, ncol = k)
  lam <- if (is_ergodic) ergodic_grad_adj(P0, ip, smooth[1L, ]) else rep(0, k)
  g_tvtp <- numeric(0)

  t_idx <- if (nr >= 2L) 2:nr else integer(0)
  has_steps <- length(t_idx) > 0L
  if (has_steps) {
    filt_prev <- hf$filt_prob[t_idx - 1L, , drop = FALSE]
    smooth_curr <- smooth[t_idx, , drop = FALSE]
    pred_curr <- pmax(hf$pred_prob[t_idx, , drop = FALSE], 1e-300)
    ratio_curr <- smooth_curr / pred_curr
    Z_t <- tvtp_indep[t_idx, , drop = FALSE]
  }
  z1 <- tvtp_indep[1L, ]

  for (j in seq_len(k)) {
    s_prev_j <- if (has_steps) smooth[t_idx - 1L, j] else numeric(0)
    dot_lp <- if (is_ergodic) sum(lam[1:(k - 1L)] * P0[1:(k - 1L), j]) else 0
    for (i in seq_len(k - 1L)) {
      g_ij <- if (has_steps) {
        p_ijt <- P_arr[i, j, t_idx]
        xi_ij <- ratio_curr[, i] * p_ijt * filt_prev[, j]
        w_t <- xi_ij - s_prev_j * p_ijt
        as.numeric(crossprod(Z_t, w_t))
      } else {
        numeric(ncol(tvtp_indep))
      }
      if (is_ergodic) {
        g_ij <- g_ij + (ip[j] * P0[i, j] * (lam[i] - dot_lp)) * z1
      }
      g_tvtp <- c(g_tvtp, g_ij)
    }
  }
  g_tvtp
}

univariate_grad_unc <- function(theta_free, dep, indep_S, indep_nS, spec,
                                init_prob = "ergodic", tvtp_indep = NULL) {
  k <- spec$k
  dist <- spec$dist
  if (!(dist %in% c("Normal", "t", "GED", "sNormal", "st", "sGED"))) {
    return(NULL)
  }

  bdist <- base_sym_dist(dist)
  skew_dist <- is_skew_dist(dist)

  raw_p <- unpack_free_unconstrained(theta_free, spec)
  Coeff <- unpack_raw_params(raw_p, k, spec$n_S, spec$n_nS, dist, n_z = spec$n_z)
  dep_vec <- as.numeric(dep)
  nr <- length(dep_vec)

  ld <- compute_log_densities(dep_vec, indep_S, indep_nS, Coeff, k, dist)
  cond_mean <- ld$condMean

  has_tvtp <- isTRUE(spec$has_tvtp)
  P_arr <- NULL
  P <- NULL
  if (has_tvtp) {
    P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
    P0 <- matrix(P_arr[, , 1L, drop = FALSE], nrow = k, ncol = k)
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
  has_na <- !all(obs_ok)
  W <- smooth
  if (has_na) {
    W[!obs_ok, ] <- 0
  }

  # Emission partial derivatives per observation & regime
  d_mu <- matrix(0, nrow = nr, ncol = k)
  d_log_sig <- numeric(k)
  d_eta_dp <- numeric(k)
  d_eta_skew <- numeric(k)
  sqrt_2_over_pi <- sqrt(2 / pi)

  for (j in seq_len(k)) {
    sig_j <- Coeff$sigma[1L, j]
    w_j <- W[, j]
    e_j <- dep_vec - cond_mean[, j]
    if (has_na) e_j[!obs_ok] <- 0
    z0 <- e_j / sig_j

    xi_j <- if (skew_dist) Coeff$skew[1L, j] else 1
    inv_xi <- 1 / xi_j

    # First absolute moment M1 and its derivative wrt shape parameter (for mean-0 skew shift)
    if (bdist == "Normal") {
      M1 <- sqrt_2_over_pi
      dM1_dp <- 0
    } else if (bdist == "t") {
      v_j <- Coeff$v[1L, j]
      if (v_j > 1.05) {
        M1 <- sqrt(v_j / pi) * exp(lgamma(0.5 * (v_j - 1)) - lgamma(0.5 * v_j))
        dM1_dp <- 0.5 * M1 * (1 / v_j + digamma(0.5 * (v_j - 1)) - digamma(0.5 * v_j))
      } else {
        M1 <- sqrt_2_over_pi
        dM1_dp <- 0
      }
    } else {
      K_j <- Coeff$K[1L, j]
      M1 <- (2^K_j) * exp(lgamma(2 * K_j) - lgamma(K_j))
      dM1_dp <- M1 * (log(2) + 2 * digamma(2 * K_j) - digamma(K_j))
    }

    if (skew_dist && xi_j != 1) {
      ez <- M1 * (xi_j - inv_xi)
      u <- z0 + ez
      s_vec <- rep(xi_j, nr)
      s_vec[u >= 0] <- inv_xi
      w_var <- s_vec * u
    } else {
      u <- z0
      s_vec <- rep(1, nr)
      w_var <- z0
    }

    if (bdist == "Normal") {
      psi_w <- -w_var
    } else if (bdist == "t") {
      v_j <- Coeff$v[1L, j]
      denom <- v_j + w_var^2
      psi_w <- -((v_j + 1) * w_var) / denom
      d_v <- 0.5 * (digamma(0.5 * (v_j + 1)) - digamma(0.5 * v_j) - 1 / v_j -
                      log1p(w_var^2 / v_j) + (v_j + 1) * w_var^2 / (v_j * denom))
      if (skew_dist && xi_j != 1 && dM1_dp != 0) {
        d_v <- d_v + psi_w * s_vec * (xi_j - inv_xi) * dM1_dp
      }
      d_eta_dp[j] <- (v_j - 1) * sum(w_j * d_v)
    } else {
      # GED: log g(w) = -(K+1)log(2) - lgamma(K+1) - 0.5 * |w|^(1/K)
      K_j <- Coeff$K[1L, j]
      abs_w <- abs(w_var)
      nz <- obs_ok & (abs_w > 0)
      pow_w <- numeric(nr)
      pow_w[nz] <- abs_w[nz]^(1 / K_j)

      psi_w <- numeric(nr)
      psi_w[nz] <- -(0.5 / K_j) * sign(w_var[nz]) * (abs_w[nz]^(1 / K_j - 1))

      d_K <- rep(-log(2) - digamma(K_j + 1), nr)
      d_K[nz] <- d_K[nz] + (0.5 / (K_j^2)) * pow_w[nz] * log(abs_w[nz])
      if (skew_dist && xi_j != 1) {
        d_K <- d_K + psi_w * s_vec * (xi_j - inv_xi) * dM1_dp
      }
      d_eta_dp[j] <- K_j * sum(w_j * d_K)
    }

    d_mu[, j] <- -w_j * (s_vec / sig_j) * psi_w
    d_log_sig[j] <- sum(w_j * (-1 - s_vec * z0 * psi_w))

    if (skew_dist) {
      norm_term <- -(xi_j - inv_xi) / (xi_j + inv_xi)
      dw_deta_xi <- s_vec * (M1 * (xi_j + inv_xi) - abs(u))
      d_eta_skew[j] <- sum(w_j * (norm_term + psi_w * dw_deta_xi))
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
  if (bdist %in% c("t", "GED")) {
    free_dp <- is.na(spec$dp_fixed)
    if (any(free_dp)) {
      if (spec$switching_dist) {
        grad <- c(grad, d_eta_dp[free_dp])
      } else {
        grad <- c(grad, sum(d_eta_dp))
      }
    }
  }

  # 5. Skewness parameter gradient (eta_skew = log(skew))
  if (skew_dist) {
    free_sk <- is.na(spec$skew_fixed)
    if (any(free_sk)) {
      if (spec$switching_dist) {
        grad <- c(grad, d_eta_skew[free_sk])
      } else {
        grad <- c(grad, sum(d_eta_skew))
      }
    }
  }

  # 6. Transition probabilities gradient
  g_trans <- transition_grad_unc(
    hf = hf, smooth = smooth, ip = ip, k = k, init_prob = init_prob,
    P = P, P_arr = P_arr, tvtp_indep = tvtp_indep,
    free_P_cols = spec$free_P_cols
  )
  c(grad, g_trans)
}

# Analytical Fisher-identity gradient for Multivariate Normal & Multivariate Student-t
# Matches exact parameter packing of mv_unpack_unconstrained() / mv_loglik_core()
mv_grad_unc <- function(theta, dep, indep_S_list, indep_nS_list,
                        k, nEq, n_S, n_nS, diag_cov,
                        dist = "Normal",
                        tvtp_indep = NULL,
                        init_prob = "ergodic") {
  if (!(dist %in% c("Normal", "t"))) {
    return(NULL)
  }

  nr <- nrow(dep)
  n_z <- if (is.null(tvtp_indep)) 0L else ncol(tvtp_indep)
  Coeff <- mv_unpack_unconstrained(
    theta, k, nEq, n_S, n_nS, diag_cov, dist = dist, n_z = n_z
  )

  # Extract lower-triangular Cholesky factors L_j directly from theta
  # (skip mean block of length sum(n_nS) + k * sum(n_S))
  pos_cov <- sum(n_nS) + k * sum(n_S) + 1L
  n_lower <- if (diag_cov) 0L else as.integer(nEq * (nEq - 1L) / 2L)
  L_list <- vector("list", k)
  R_list <- vector("list", k)
  for (j in seq_len(k)) {
    d_vals <- exp(pmin(pmax(theta[pos_cov:(pos_cov + nEq - 1L)], -15), 15))
    pos_cov <- pos_cov + nEq
    if (diag_cov) {
      L_j <- diag(d_vals, nrow = nEq, ncol = nEq)
      R_j <- L_j
    } else {
      L_j <- diag(d_vals, nrow = nEq, ncol = nEq)
      if (n_lower > 0L) {
        L_j[lower.tri(L_j)] <- theta[pos_cov:(pos_cov + n_lower - 1L)]
        pos_cov <- pos_cov + n_lower
      }
      R_j <- t(L_j)
    }
    L_list[[j]] <- L_j
    R_list[[j]] <- R_j
  }

  # Precompute non-switching linear predictors once per equation
  nS_parts <- vector("list", nEq)
  for (eq in seq_len(nEq)) {
    nS_parts[[eq]] <- if (n_nS[eq] > 0L) {
      as.numeric(indep_nS_list[[eq]] %*% Coeff$indep_nS[[eq]])
    } else {
      numeric(nr)
    }
  }

  E_list <- vector("list", k)
  log_lik <- matrix(0, nrow = nr, ncol = k)
  for (j in seq_len(k)) {
    mu_j <- matrix(0, nrow = nr, ncol = nEq)
    for (eq in seq_len(nEq)) {
      S_part <- if (n_S[eq] > 0L) {
        as.numeric(indep_S_list[[eq]] %*% Coeff$indep_S[[eq]][, j])
      } else {
        0
      }
      mu_j[, eq] <- nS_parts[[eq]] + S_part
    }
    E_j <- dep - mu_j
    E_list[[j]] <- E_j
    if (dist == "t") {
      log_lik[, j] <- mvt_log_density_cpp(E_j, R_list[[j]], Coeff$v[1L, j])
    } else {
      log_lik[, j] <- mvn_log_density_cpp(E_j, R_list[[j]])
    }
  }

  P_arr <- NULL
  P <- NULL
  if (n_z > 0L) {
    P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
    P0 <- matrix(P_arr[, , 1L, drop = FALSE], nrow = k, ncol = k)
    ip <- resolve_init_prob(init_prob, P0)
    hf <- hamilton_filter_tvtp_cpp(log_lik, P_arr, init_prob = ip)
    smooth <- kim_smoother_tvtp_cpp(hf$filt_prob, hf$pred_prob, P_arr)
  } else {
    P <- Coeff$P
    ip <- resolve_init_prob(init_prob, P)
    hf <- hamilton_filter_cpp(log_lik, P, init_prob = ip)
    smooth <- kim_smoother_cpp(hf$filt_prob, hf$pred_prob, P)
  }

  D_mu_list <- vector("list", k)
  g_cov_list <- vector("list", k)
  g_v <- if (dist == "t") numeric(k) else numeric(0)

  for (j in seq_len(k)) {
    E_j <- E_list[[j]]
    w_j <- smooth[, j]
    W_j <- sum(w_j)

    if (diag_cov) {
      sig_j <- diag(L_list[[j]])
      Z_mat <- sweep(E_j, 2L, sig_j, "/") # nr x nEq
      q <- rowSums(Z_mat^2)
      if (dist == "t") {
        v_j <- Coeff$v[1L, j]
        w_eff <- w_j * (v_j + nEq) / (v_j + q)
        d_v <- 0.5 * (digamma(0.5 * (v_j + nEq)) - digamma(0.5 * v_j) - nEq / v_j -
                        log1p(q / v_j) + (v_j + nEq) * q / (v_j * (v_j + q)))
        g_v[j] <- (v_j - 2) * sum(w_j * d_v)
      } else {
        w_eff <- w_j
      }
      D_mu_list[[j]] <- sweep(Z_mat * w_eff, 2L, sig_j, "/")
      g_cov_list[[j]] <- colSums((Z_mat^2) * w_eff) - W_j
    } else {
      L_j <- L_list[[j]]
      R_j <- R_list[[j]]
      z_t <- forwardsolve(L_j, t(E_j)) # nEq x nr
      q <- colSums(z_t^2)
      if (dist == "t") {
        v_j <- Coeff$v[1L, j]
        w_eff <- w_j * (v_j + nEq) / (v_j + q)
        d_v <- 0.5 * (digamma(0.5 * (v_j + nEq)) - digamma(0.5 * v_j) - nEq / v_j -
                        log1p(q / v_j) + (v_j + nEq) * q / (v_j * (v_j + q)))
        g_v[j] <- (v_j - 2) * sum(w_j * d_v)
      } else {
        w_eff <- w_j
      }
      r_t <- backsolve(R_j, z_t) # nEq x nr = Sigma_j^{-1} e_t
      D_mu_list[[j]] <- t(r_t) * w_eff # nr x nEq
      S_z <- z_t %*% (t(z_t) * w_eff) # nEq x nEq
      G_L <- backsolve(R_j, S_z - diag(W_j, nrow = nEq, ncol = nEq))
      g_diag <- diag(G_L) * diag(L_j)
      g_lower <- if (n_lower > 0L) G_L[lower.tri(G_L)] else numeric(0)
      g_cov_list[[j]] <- c(g_diag, g_lower)
    }
  }

  # Assemble gradient in exact mv_unpack_unconstrained order
  grad <- numeric(0)
  for (eq in seq_len(nEq)) {
    if (n_nS[eq] > 0L) {
      d_eq_sum <- numeric(nr)
      for (j in seq_len(k)) d_eq_sum <- d_eq_sum + D_mu_list[[j]][, eq]
      grad <- c(grad, as.numeric(crossprod(indep_nS_list[[eq]], d_eq_sum)))
    }
    if (n_S[eq] > 0L) {
      D_eq <- matrix(0, nrow = nr, ncol = k)
      for (j in seq_len(k)) D_eq[, j] <- D_mu_list[[j]][, eq]
      grad <- c(grad, as.numeric(crossprod(indep_S_list[[eq]], D_eq)))
    }
  }

  for (j in seq_len(k)) {
    grad <- c(grad, g_cov_list[[j]])
  }

  if (dist == "t") {
    grad <- c(grad, g_v)
  }

  g_trans <- transition_grad_unc(
    hf = hf, smooth = smooth, ip = ip, k = k, init_prob = init_prob,
    P = P, P_arr = P_arr, tvtp_indep = tvtp_indep
  )
  c(grad, g_trans)
}
