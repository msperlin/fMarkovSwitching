# Closed-form EM (Baum-Welch) estimation for univariate and multivariate Normal MS models

em_univariate_normal <- function(dep, indep_S, indep_nS, k, param0,
                                 switching_sigma = TRUE,
                                 init_prob = "ergodic",
                                 maxit = 500L, tol = 1e-6) {
  y <- as.numeric(dep)
  nr <- length(y)
  n_S <- ncol(indep_S)
  n_nS <- ncol(indep_nS)

  Coeff <- unpack_raw_params(param0, k = k, n_S = n_S, n_nS = n_nS, dist = "Normal")
  sigma <- as.numeric(Coeff$sigma)
  beta_nS <- if (n_nS > 0L) as.numeric(Coeff$indep_nS) else numeric(0)
  beta_S <- Coeff$indep_S # n_S x k
  P <- Coeff$P

  prev_ll <- -Inf
  converged <- 1L
  ll <- -Inf

  for (iter in seq_len(maxit)) {
    # E-step
    cur_coeff <- list(
      sigma = matrix(sigma, nrow = 1L, ncol = k),
      indep_nS = matrix(beta_nS, nrow = n_nS, ncol = 1L),
      indep_S = beta_S,
      P = P
    )
    dens <- compute_log_densities(y, indep_S, indep_nS, cur_coeff, k, "Normal")
    filt <- hamilton_filter_cpp(dens$log_lik, P, init_prob = init_prob)
    ll <- filt$ll
    if (!is.finite(ll)) break

    smooth <- kim_smoother_cpp(filt$filt_prob, filt$pred_prob, P)
    joint_sum <- kim_joint_sum_cpp(filt$filt_prob, filt$pred_prob, smooth, P)

    if (iter > 1L && abs(ll - prev_ll) < tol * (1 + abs(ll))) {
      converged <- 0L
      break
    }
    prev_ll <- ll

    # M-step: Transition matrix P (column-stochastic)
    P_new <- matrix(0, nrow = k, ncol = k)
    for (i in seq_len(k)) {
      col_vals <- pmax(joint_sum[, i], 0) + 1e-6
      P_new[, i] <- col_vals / sum(col_vals)
    }
    P <- P_new

    # M-step: Regression coefficients via exact weighted normal equations (ignoring NA rows)
    obs_ok <- is.finite(y)
    y_clean <- ifelse(obs_ok, y, 0)
    n_obs_ok <- max(sum(obs_ok), 1L)
    inv_var <- 1 / pmax(sigma^2, 1e-10)
    if (n_nS == 0L) {
      for (j in seq_len(k)) {
        w_j <- ifelse(obs_ok, smooth[, j] * inv_var[j], 0)
        Xw <- indep_S * w_j
        H_j <- crossprod(indep_S, Xw) + diag(1e-10, n_S)
        rhs_j <- crossprod(Xw, y_clean)
        b_j <- tryCatch(as.numeric(solve(H_j, rhs_j)), error = function(e) beta_S[, j])
        if (all(is.finite(b_j))) beta_S[, j] <- b_j
      }
    } else {
      n_tot <- n_nS + k * n_S
      H <- matrix(0, nrow = n_tot, ncol = n_tot)
      rhs <- numeric(n_tot)
      for (j in seq_len(k)) {
        w_j <- ifelse(obs_ok, smooth[, j] * inv_var[j], 0)
        X_nSw <- indep_nS * w_j
        X_Sw <- indep_S * w_j
        idx_s <- n_nS + ((j - 1L) * n_S + 1L):(j * n_S)

        H[1:n_nS, 1:n_nS] <- H[1:n_nS, 1:n_nS] + crossprod(indep_nS, X_nSw)
        cross_ns_s <- crossprod(indep_nS, X_Sw)
        H[1:n_nS, idx_s] <- cross_ns_s
        H[idx_s, 1:n_nS] <- t(cross_ns_s)
        H[idx_s, idx_s] <- crossprod(indep_S, X_Sw)

        rhs[1:n_nS] <- rhs[1:n_nS] + as.numeric(crossprod(X_nSw, y_clean))
        rhs[idx_s] <- as.numeric(crossprod(X_Sw, y_clean))
      }
      H <- H + diag(1e-10, n_tot)
      sol <- tryCatch(as.numeric(solve(H, rhs)), error = function(e) NULL)
      if (!is.null(sol) && all(is.finite(sol))) {
        beta_nS <- sol[1:n_nS]
        for (j in seq_len(k)) {
          idx_s <- n_nS + ((j - 1L) * n_S + 1L):(j * n_S)
          beta_S[, j] <- sol[idx_s]
        }
      }
    }

    # M-step: Regime standard deviations
    nS_part <- if (n_nS > 0L) as.numeric(indep_nS %*% beta_nS) else rep(0, nr)
    if (isTRUE(switching_sigma)) {
      for (j in seq_len(k)) {
        resid_j <- y_clean - (nS_part + as.numeric(indep_S %*% beta_S[, j]))
        w_eff <- ifelse(obs_ok, smooth[, j], 0)
        w_sum <- max(sum(w_eff), 1e-8)
        s2_j <- sum(w_eff * resid_j^2) / w_sum
        sigma[j] <- sqrt(max(s2_j, 1e-8))
      }
    } else {
      tot_ss <- 0
      for (j in seq_len(k)) {
        resid_j <- y_clean - (nS_part + as.numeric(indep_S %*% beta_S[, j]))
        w_eff <- ifelse(obs_ok, smooth[, j], 0)
        tot_ss <- tot_ss + sum(w_eff * resid_j^2)
      }
      sigma <- rep(sqrt(max(tot_ss / n_obs_ok, 1e-8)), k)
    }
  }

  raw_param <- c(sigma, beta_nS, as.numeric(beta_S), as.numeric(P[1:(k - 1L), , drop = FALSE]))
  list(param = raw_param, ll = ll, convergence = converged, iter = iter)
}

em_multivariate_normal <- function(dep, indep_S_list, indep_nS_list,
                                   k, nEq, n_S, n_nS, theta0,
                                   diag_cov = TRUE,
                                   init_prob = "ergodic",
                                   maxit = 500L, tol = 1e-6) {
  nr <- nrow(dep)
  Coeff <- mv_unpack_unconstrained(theta0, k, nEq, n_S, n_nS, diag_cov)
  indep_nS <- Coeff$indep_nS
  indep_S <- Coeff$indep_S
  covMat <- Coeff$covMat
  P <- Coeff$P

  prev_ll <- -Inf
  converged <- 1L
  ll <- -Inf

  for (iter in seq_len(maxit)) {
    # E-step
    cond_means <- vector("list", k)
    log_lik <- matrix(0, nrow = nr, ncol = k)
    for (j in seq_len(k)) {
      mu_j <- matrix(0, nrow = nr, ncol = nEq)
      for (eq in seq_len(nEq)) {
        nS_part <- if (n_nS[eq] > 0L) as.numeric(indep_nS_list[[eq]] %*% indep_nS[[eq]]) else rep(0, nr)
        S_part <- if (n_S[eq] > 0L) as.numeric(indep_S_list[[eq]] %*% indep_S[[eq]][, j]) else rep(0, nr)
        mu_j[, eq] <- nS_part + S_part
      }
      cond_means[[j]] <- mu_j
      E <- dep - mu_j
      R_chol <- tryCatch(chol(covMat[[j]]), error = function(e) NULL)
      if (is.null(R_chol)) {
        log_lik[, j] <- -1e6
      } else {
        log_lik[, j] <- mvn_log_density_cpp(E, R_chol)
      }
    }

    filt <- hamilton_filter_cpp(log_lik, P, init_prob = init_prob)
    ll <- filt$ll
    if (!is.finite(ll)) break

    smooth <- kim_smoother_cpp(filt$filt_prob, filt$pred_prob, P)
    joint_sum <- kim_joint_sum_cpp(filt$filt_prob, filt$pred_prob, smooth, P)

    if (iter > 1L && abs(ll - prev_ll) < tol * (1 + abs(ll))) {
      converged <- 0L
      break
    }
    prev_ll <- ll

    # M-step: P
    for (i in seq_len(k)) {
      col_vals <- pmax(joint_sum[, i], 0) + 1e-6
      P[, i] <- col_vals / sum(col_vals)
    }

    # M-step: equation-wise WLS for mean parameters
    for (eq in seq_len(nEq)) {
      y_eq <- dep[, eq]
      X_S <- indep_S_list[[eq]]
      X_nS <- indep_nS_list[[eq]]
      ns_e <- n_nS[eq]
      s_e <- n_S[eq]
      inv_v <- vapply(seq_len(k), function(j) 1 / max(covMat[[j]][eq, eq], 1e-10), numeric(1))

      if (ns_e == 0L && s_e > 0L) {
        for (j in seq_len(k)) {
          w_j <- smooth[, j] * inv_v[j]
          Xw <- X_S * w_j
          H_j <- crossprod(X_S, Xw) + diag(1e-10, s_e)
          b_j <- tryCatch(as.numeric(solve(H_j, crossprod(Xw, y_eq))), error = function(e) indep_S[[eq]][, j])
          if (all(is.finite(b_j))) indep_S[[eq]][, j] <- b_j
        }
      } else if (ns_e > 0L && s_e == 0L) {
        w_all <- as.numeric(smooth %*% inv_v)
        Xw <- X_nS * w_all
        H <- crossprod(X_nS, Xw) + diag(1e-10, ns_e)
        b_ns <- tryCatch(as.numeric(solve(H, crossprod(Xw, y_eq))), error = function(e) as.numeric(indep_nS[[eq]]))
        if (all(is.finite(b_ns))) indep_nS[[eq]][, 1L] <- b_ns
      } else if (ns_e > 0L && s_e > 0L) {
        n_tot <- ns_e + k * s_e
        H <- matrix(0, nrow = n_tot, ncol = n_tot)
        rhs <- numeric(n_tot)
        for (j in seq_len(k)) {
          w_j <- smooth[, j] * inv_v[j]
          X_nSw <- X_nS * w_j
          X_Sw <- X_S * w_j
          idx_s <- ns_e + ((j - 1L) * s_e + 1L):(j * s_e)
          H[1:ns_e, 1:ns_e] <- H[1:ns_e, 1:ns_e] + crossprod(X_nS, X_nSw)
          cross_ns_s <- crossprod(X_nS, X_Sw)
          H[1:ns_e, idx_s] <- cross_ns_s
          H[idx_s, 1:ns_e] <- t(cross_ns_s)
          H[idx_s, idx_s] <- crossprod(X_S, X_Sw)
          rhs[1:ns_e] <- rhs[1:ns_e] + as.numeric(crossprod(X_nSw, y_eq))
          rhs[idx_s] <- as.numeric(crossprod(X_Sw, y_eq))
        }
        H <- H + diag(1e-10, n_tot)
        sol <- tryCatch(as.numeric(solve(H, rhs)), error = function(e) NULL)
        if (!is.null(sol) && all(is.finite(sol))) {
          indep_nS[[eq]][, 1L] <- sol[1:ns_e]
          for (j in seq_len(k)) {
            idx_s <- ns_e + ((j - 1L) * s_e + 1L):(j * s_e)
            indep_S[[eq]][, j] <- sol[idx_s]
          }
        }
      }
    }

    # M-step: regime covariance matrices
    for (j in seq_len(k)) {
      mu_j <- matrix(0, nrow = nr, ncol = nEq)
      for (eq in seq_len(nEq)) {
        nS_part <- if (n_nS[eq] > 0L) as.numeric(indep_nS_list[[eq]] %*% indep_nS[[eq]]) else rep(0, nr)
        S_part <- if (n_S[eq] > 0L) as.numeric(indep_S_list[[eq]] %*% indep_S[[eq]][, j]) else rep(0, nr)
        mu_j[, eq] <- nS_part + S_part
      }
      E <- dep - mu_j
      w_sum <- max(sum(smooth[, j]), 1e-8)
      if (isTRUE(diag_cov)) {
        d_var <- colSums(E^2 * smooth[, j]) / w_sum
        covMat[[j]] <- diag(pmax(d_var, 1e-8), nrow = nEq, ncol = nEq)
      } else {
        S_j <- crossprod(E, E * smooth[, j]) / w_sum
        S_j <- 0.5 * (S_j + t(S_j)) + diag(1e-8, nEq)
        covMat[[j]] <- S_j
      }
    }
  }

  # Pack back to unconstrained theta
  theta_out <- mv_pack_unconstrained(
    list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat, P = P),
    k = k, nEq = nEq, diag_cov = diag_cov
  )
  list(par = theta_out, ll = ll, convergence = converged, iter = iter)
}
