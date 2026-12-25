# Closed-form EM (Baum-Welch) estimation for univariate and multivariate Normal MS models

em_univariate_normal <- function(dep, indep_S, indep_nS, k, param0,
                                 switching_sigma = TRUE,
                                 init_prob = "ergodic",
                                 maxit = 500L, tol = 1e-6) {
  y <- as.numeric(dep)
  nr <- length(y)
  n_S <- ncol(indep_S)
  n_nS <- ncol(indep_nS)

  obs_ok <- is.finite(y)
  has_na <- !all(obs_ok)
  y_clean <- y
  if (has_na) y_clean[!obs_ok] <- 0
  n_obs_ok <- max(sum(obs_ok), 1L)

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
    W_eff <- smooth
    if (has_na) W_eff[!obs_ok, ] <- 0
    inv_var <- 1 / pmax(sigma^2, 1e-10)
    if (n_nS == 0L) {
      for (j in seq_len(k)) {
        w_j <- W_eff[, j] * inv_var[j]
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
        w_j <- W_eff[, j] * inv_var[j]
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
    nS_part <- if (n_nS > 0L) as.numeric(indep_nS %*% beta_nS) else numeric(nr)
    if (isTRUE(switching_sigma)) {
      for (j in seq_len(k)) {
        resid_j <- y_clean - (nS_part + as.numeric(indep_S %*% beta_S[, j]))
        w_eff <- W_eff[, j]
        w_sum <- max(sum(w_eff), 1e-8)
        s2_j <- sum(w_eff * resid_j^2) / w_sum
        sigma[j] <- sqrt(max(s2_j, 1e-8))
      }
    } else {
      tot_ss <- 0
      for (j in seq_len(k)) {
        resid_j <- y_clean - (nS_part + as.numeric(indep_S %*% beta_S[, j]))
        tot_ss <- tot_ss + sum(W_eff[, j] * resid_j^2)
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

  # Precompute joint parameter index map for exact full-covariance GLS/SUR M-step
  idx_nS <- vector("list", nEq)
  idx_S <- vector("list", nEq)
  pos <- 1L
  for (eq in seq_len(nEq)) {
    if (n_nS[eq] > 0L) {
      idx_nS[[eq]] <- pos:(pos + n_nS[eq] - 1L)
      pos <- pos + n_nS[eq]
    } else {
      idx_nS[[eq]] <- integer(0)
    }
    idx_S[[eq]] <- vector("list", k)
    if (n_S[eq] > 0L) {
      for (j in seq_len(k)) {
        idx_S[[eq]][[j]] <- pos:(pos + n_S[eq] - 1L)
        pos <- pos + n_S[eq]
      }
    } else {
      for (j in seq_len(k)) idx_S[[eq]][[j]] <- integer(0)
    }
  }
  n_tot_mean <- pos - 1L

  compute_residuals <- function(cur_nS, cur_S) {
    nS_parts <- vector("list", nEq)
    for (eq in seq_len(nEq)) {
      nS_parts[[eq]] <- if (n_nS[eq] > 0L) {
        as.numeric(indep_nS_list[[eq]] %*% cur_nS[[eq]])
      } else {
        numeric(nr)
      }
    }
    E_out <- vector("list", k)
    for (j in seq_len(k)) {
      mu_j <- matrix(0, nrow = nr, ncol = nEq)
      for (eq in seq_len(nEq)) {
        S_part <- if (n_S[eq] > 0L) {
          as.numeric(indep_S_list[[eq]] %*% cur_S[[eq]][, j])
        } else {
          0
        }
        mu_j[, eq] <- nS_parts[[eq]] + S_part
      }
      E_out[[j]] <- dep - mu_j
    }
    E_out
  }

  E_list <- compute_residuals(indep_nS, indep_S)
  prev_ll <- -Inf
  converged <- 1L
  ll <- -Inf

  for (iter in seq_len(maxit)) {
    # E-step (reusing E_list from initial state or previous M-step)
    log_lik <- matrix(0, nrow = nr, ncol = k)
    R_chol_list <- vector("list", k)
    for (j in seq_len(k)) {
      R_chol <- tryCatch(chol(covMat[[j]]), error = function(e) NULL)
      R_chol_list[[j]] <- R_chol
      if (is.null(R_chol)) {
        log_lik[, j] <- -1e6
      } else {
        log_lik[, j] <- mvn_log_density_cpp(E_list[[j]], R_chol)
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

    # M-step: Mean parameters
    if (isTRUE(diag_cov)) {
      # Diagonal covariance decouples equations: exact equation-wise WLS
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
    } else if (n_tot_mean > 0L) {
      # Full covariance: exact joint GLS/SUR M-step weighted by Omega_j = Sigma_j^{-1}
      H <- matrix(0, nrow = n_tot_mean, ncol = n_tot_mean)
      rhs <- numeric(n_tot_mean)
      for (j in seq_len(k)) {
        R_j <- R_chol_list[[j]]
        Omega_j <- if (!is.null(R_j)) {
          chol2inv(R_j)
        } else {
          tryCatch(solve(covMat[[j]] + diag(1e-8, nEq)), error = function(e) diag(1, nEq))
        }
        w_j <- smooth[, j]
        Y_Om <- (dep %*% Omega_j) * w_j # nr x nEq

        for (e1 in seq_len(nEq)) {
          ns1 <- idx_nS[[e1]]
          s1 <- idx_S[[e1]][[j]]
          X_nS1 <- indep_nS_list[[e1]]
          X_S1 <- indep_S_list[[e1]]

          if (length(ns1) > 0L) {
            rhs[ns1] <- rhs[ns1] + as.numeric(crossprod(X_nS1, Y_Om[, e1]))
          }
          if (length(s1) > 0L) {
            rhs[s1] <- rhs[s1] + as.numeric(crossprod(X_S1, Y_Om[, e1]))
          }

          for (e2 in seq_len(nEq)) {
            om12 <- Omega_j[e1, e2]
            if (om12 == 0) next
            w12 <- w_j * om12
            ns2 <- idx_nS[[e2]]
            s2 <- idx_S[[e2]][[j]]
            X_nS2 <- indep_nS_list[[e2]]
            X_S2 <- indep_S_list[[e2]]

            if (length(ns1) > 0L && length(ns2) > 0L) {
              H[ns1, ns2] <- H[ns1, ns2] + crossprod(X_nS1, X_nS2 * w12)
            }
            if (length(ns1) > 0L && length(s2) > 0L) {
              H[ns1, s2] <- H[ns1, s2] + crossprod(X_nS1, X_S2 * w12)
            }
            if (length(s1) > 0L && length(ns2) > 0L) {
              H[s1, ns2] <- H[s1, ns2] + crossprod(X_S1, X_nS2 * w12)
            }
            if (length(s1) > 0L && length(s2) > 0L) {
              H[s1, s2] <- H[s1, s2] + crossprod(X_S1, X_S2 * w12)
            }
          }
        }
      }
      H <- 0.5 * (H + t(H)) + diag(1e-10, n_tot_mean)
      sol <- tryCatch(as.numeric(solve(H, rhs)), error = function(e) NULL)
      if (!is.null(sol) && all(is.finite(sol))) {
        for (eq in seq_len(nEq)) {
          if (n_nS[eq] > 0L) indep_nS[[eq]][, 1L] <- sol[idx_nS[[eq]]]
          if (n_S[eq] > 0L) {
            for (j in seq_len(k)) indep_S[[eq]][, j] <- sol[idx_S[[eq]][[j]]]
          }
        }
      }
    }

    # Recompute residuals once (cached for both covariance M-step and next E-step)
    E_list <- compute_residuals(indep_nS, indep_S)

    # M-step: regime covariance matrices
    for (j in seq_len(k)) {
      E <- E_list[[j]]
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
