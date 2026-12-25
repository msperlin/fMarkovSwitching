# Mixture quantile via uniroot on exact mixture CDF
mixture_quantile <- function(p, weights, state_means, sigma_vec, dist,
                             dist_param = NULL, skew_vec = NULL) {
  k <- length(weights)
  cdf_fn <- function(x) {
    val <- 0
    for (j in seq_len(k)) {
      dp_j <- if (is.null(dist_param)) NULL else dist_param[j]
      sk_j <- if (is.null(skew_vec)) 1 else skew_vec[j]
      val <- val + weights[j] * regime_cdf(x, state_means[j], sigma_vec[j], dist, dp_j, skew = sk_j)
    }
    val - p
  }
  spread <- max(sigma_vec) * max(1, if (is.null(skew_vec)) 1 else max(skew_vec, 1 / skew_vec))
  lo <- min(state_means) - 10 * spread
  hi <- max(state_means) + 10 * spread
  for (iter in seq_len(12L)) {
    if (cdf_fn(lo) < 0 && cdf_fn(hi) > 0) break
    lo <- lo - 20 * spread * (2^iter)
    hi <- hi + 20 * spread * (2^iter)
  }
  stats::uniroot(cdf_fn, interval = c(lo, hi), tol = 1e-8)$root
}

# Mixture Expected Shortfall E[Y | Y <= VaR_alpha]
mixture_es <- function(alpha, var_val, weights, state_means, sigma_vec, dist,
                       dist_param = NULL, skew_vec = NULL) {
  k <- length(weights)
  if (dist == "Normal") {
    acc <- 0
    for (j in seq_len(k)) {
      zj <- (var_val - state_means[j]) / sigma_vec[j]
      acc <- acc + weights[j] * (state_means[j] * stats::pnorm(zj) - sigma_vec[j] * stats::dnorm(zj))
    }
    return(acc / alpha)
  }
  if (dist == "t" && all(dist_param > 1.05)) {
    acc <- 0
    for (j in seq_len(k)) {
      vj <- dist_param[j]
      zj <- (var_val - state_means[j]) / sigma_vec[j]
      acc <- acc + weights[j] * (
        state_means[j] * stats::pt(zj, df = vj) -
          sigma_vec[j] * ((vj + zj^2) / (vj - 1)) * stats::dt(zj, df = vj)
      )
    }
    return(acc / alpha)
  }
  # Midpoint quantile quadrature for GED, skewed distributions, or very heavy-tailed t
  grid_p <- alpha * (seq_len(40L) - 0.5) / 40L
  qs <- vapply(grid_p, mixture_quantile, numeric(1),
               weights = weights, state_means = state_means,
               sigma_vec = sigma_vec, dist = dist,
               dist_param = dist_param, skew_vec = skew_vec)
  mean(qs)
}

# Exact CRPS for Normal mixtures (Grimit et al. 2006)
crps_normal_mixture <- function(y, weights, means, sigmas) {
  A_fn <- function(mu, s2) {
    s <- sqrt(max(s2, 1e-16))
    z <- mu / s
    mu * (2 * stats::pnorm(z) - 1) + 2 * s * stats::dnorm(z)
  }
  k <- length(weights)
  term1 <- 0
  for (j in seq_len(k)) {
    term1 <- term1 + weights[j] * A_fn(y - means[j], sigmas[j]^2)
  }
  term2 <- 0
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      term2 <- term2 + weights[i] * weights[j] * A_fn(means[i] - means[j], sigmas[i]^2 + sigmas[j]^2)
    }
  }
  term1 - 0.5 * term2
}

# Internal helper: build univariate AR(p) companion matrix F and intercept vector c_vec
build_ar_companion <- function(phi_vec) {
  p <- length(phi_vec)
  F_mat <- matrix(0, nrow = p, ncol = p)
  F_mat[1L, ] <- phi_vec
  if (p > 1L) {
    F_mat[cbind(2:p, seq_len(p - 1L))] <- 1
  }
  F_mat
}

# Internal helper: recover last-period expanded state filtered probs for MSM(k)-AR(p)
msm_last_expanded_prob <- function(object, init_prob_override = NULL) {
  k <- as.integer(object@k)
  p <- as.integer(object@sizeModel$n_lag)
  Coeff <- object@Coeff
  st_tbl <- msm_build_state_table(k, p)
  if (!is.null(init_prob_override)) {
    ip_exp <- msm_expand_init_prob(Coeff$P, st_tbl, init_prob_override, p)
    return(list(prob_exp = ip_exp, st_tbl = st_tbl))
  }
  s0_idx <- st_tbl$grid[, 1L]
  s_lag_idx <- st_tbl$grid[, 2:(p + 1L), drop = FALSE]
  mu_vec <- as.numeric(Coeff$indep_S[1L, ])
  phi_vec <- as.numeric(Coeff$indep_nS[, 1L])
  sig_vec <- as.numeric(Coeff$sigma[1L, ])
  dist <- object@distrib
  bdist <- base_sym_dist(dist)
  M <- st_tbl$M

  X_lags <- object@indep[, -1L, drop = FALSE]
  ar_part <- as.numeric(X_lags %*% phi_vec)
  c_m <- mu_vec[s0_idx]
  for (l in seq_len(p)) {
    c_m <- c_m - phi_vec[l] * mu_vec[s_lag_idx[, l]]
  }
  cond_mean_exp <- outer(ar_part, c_m, "+")
  sig_exp <- sig_vec[s0_idx]
  dp_exp <- if (bdist == "t") {
    as.numeric(Coeff$v[1L, s0_idx])
  } else if (bdist == "GED") {
    as.numeric(Coeff$K[1L, s0_idx])
  } else {
    rep(0, M)
  }
  sk_exp <- if (is_skew_dist(dist)) as.numeric(Coeff$skew[1L, s0_idx]) else rep(1, M)
  ll_mat <- univariate_log_densities_cpp(
    dep = as.numeric(object@dep),
    cond_mean = cond_mean_exp,
    sigma = sig_exp,
    dist_param = dp_exp,
    dist = dist,
    skew = sk_exp
  )
  P_exp <- msm_expand_P(Coeff$P, st_tbl, k)
  ip_exp <- msm_expand_init_prob(Coeff$P, st_tbl, object@init_prob, p)
  hf <- .Call(`_markovswitch_hamilton_filter_c`, ll_mat, P_exp, ip_exp)
  list(prob_exp = as.numeric(hf$filt_prob[nrow(hf$filt_prob), ]), st_tbl = st_tbl)
}

#' Forecast Conditional Mean, Volatility, Quantiles & Tail Risk
#'
#' Computes 1-step or multi-step ahead forecasts of the conditional mean,
#' conditional standard deviation (and covariance matrices for multivariate
#' models, including between-regime variance via the Law of Total Variance),
#' regime probabilities, and (for univariate models) optional predictive
#' quantiles, Value-at-Risk (`VaR`), and Expected Shortfall (`ES`) from a fitted
#' `MS_Model` or `MS_MV_Model` object. For MS-AR / MS-VAR models fitted with
#' [ms_var_fit()], omitting `newdata` performs dynamic multi-step forecasting
#' (analytic recursive or Monte Carlo simulation).
#'
#' @param object An S7 object of class `MS_Model` or `MS_MV_Model`.
#' @param newdata Optional matrix or data frame of new explanatory variables
#'   (1 row for 1-step ahead, or `n_ahead` rows for multi-step ahead), or for
#'   `MS_MV_Model`, a list of `nEq` matrices (or a single matrix shared across
#'   equations). May be omitted (`NULL`) for MS-AR / MS-VAR models fitted via
#'   [ms_var_fit()] to run dynamic multi-step forecasting.
#' @param n_ahead Positive integer number of forecast horizons (default `1L`).
#'   If `nrow(newdata) > 1` and `n_ahead == 1L`, `n_ahead` is automatically set
#'   to `nrow(newdata)`.
#' @param tvtp_newdata Optional matrix or data frame of new TVTP covariates for
#'   models fitted with time-varying transition probabilities. If omitted for a
#'   TVTP model, the last in-sample TVTP covariate row is held constant.
#' @param method Forecasting method when running dynamic MS-AR forecasts:
#'   `"analytic"` (recursive conditional expectation, default) or `"simulate"`
#'   (Monte Carlo simulation returning `lower` and `upper` predictive intervals).
#' @param n_sim Integer number of Monte Carlo paths when `method = "simulate"`
#'   (default `500L`).
#' @param level Confidence level for simulation intervals (default `0.95`).
#' @param quantiles Optional numeric vector of probabilities in `(0, 1)` (e.g.,
#'   `c(0.05, 0.5, 0.95)`) at which to compute predictive mixture quantiles.
#' @param var_level Optional tail probability in `(0, 0.5)` (e.g., `0.05` for
#'   5% tail risk) at which to compute Value-at-Risk (`VaR`) and Expected
#'   Shortfall (`ES`).
#' @param init_prob Optional numeric probability vector of length `k` giving the
#'   current-period state probabilities from which to forecast forward. Defaults
#'   to the final filtered probability row of `object@filtProb`.
#'
#' @return A named list with:
#'   - `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional means
#'   - `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional standard deviations
#'   - `stateProb`: `n_ahead x k` numeric matrix of forecasted regime probabilities
#'   - `quantiles`: optional `n_ahead x length(quantiles)` matrix of predictive quantiles
#'   - `VaR`, `ES`: optional `n_ahead x 1` matrices of Value-at-Risk and Expected Shortfall
#'   - `lower`, `upper`: `n_ahead x 1` predictive interval bounds (when `method = "simulate"`)
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
#' ms_forecast(fit, newdata = df[201:205, ], n_ahead = 5,
#'             quantiles = c(0.05, 0.5, 0.95), var_level = 0.05)
ms_forecast <- function(object, newdata = NULL, n_ahead = 1L,
                        tvtp_newdata = NULL,
                        method = c("analytic", "simulate"),
                        n_sim = 500L, level = 0.95,
                        quantiles = NULL, var_level = NULL,
                        init_prob = NULL) {
  if (S7::S7_inherits(object, MS_MV_Model)) {
    if (!is.null(quantiles) || !is.null(var_level)) {
      cli::cli_warn("`quantiles` and `var_level` are only supported for univariate {.cls MS_Model} objects and will be ignored.")
    }
    mv_args <- list(
      object = object,
      newdata = newdata,
      n_ahead = n_ahead,
      method = method,
      n_sim = n_sim,
      level = level
    )
    if ("tvtp_newdata" %in% names(formals(ms_forecast_mv))) {
      mv_args$tvtp_newdata <- tvtp_newdata
    } else if (!is.null(tvtp_newdata)) {
      cli::cli_warn("`tvtp_newdata` is not yet supported by `ms_forecast_mv()` and will be ignored.")
    }
    out_mv <- do.call(ms_forecast_mv, mv_args)
    class(out_mv) <- "ms_forecast"
    return(out_mv)
  }
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an S7 object of class {.cls MS_Model} or {.cls MS_MV_Model}.")
  }
  method <- match.arg(method)
  if (!is.numeric(n_ahead) || length(n_ahead) != 1L || n_ahead < 1) {
    cli::cli_abort("`n_ahead` must be a positive integer.")
  }

  S <- object@sizeModel$S
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  k <- object@k
  Coeff <- object@Coeff
  var_vec <- regime_innovation_var(Coeff, object@distrib)
  cur_prob_init <- if (is.null(init_prob)) {
    as.numeric(object@filtProb[object@sizeModel$nr, ])
  } else {
    as.numeric(init_prob) / sum(as.numeric(init_prob))
  }

  # Auto-generate newdata for intercept-only non-VAR models when newdata is NULL
  if (is.null(newdata) && !isTRUE(object@sizeModel$is_var)) {
    is_intercept_only <- (object@sizeModel$nIndep == 1L) &&
      !is.null(object@indep) &&
      all(object@indep[, 1L] == 1)
    if (is_intercept_only) {
      newdata <- matrix(1, nrow = as.integer(n_ahead), ncol = 1L)
    } else {
      cli::cli_abort("`newdata` is required unless `object` is intercept-only or was fitted with {.fn ms_var_fit}.")
    }
  }

  # Dynamic MS-AR forecasting when newdata is NULL
  if (is.null(newdata)) {
    n_ahead <- as.integer(n_ahead)
    n_lag <- as.integer(object@sizeModel$n_lag)
    has_int <- isTRUE(object@sizeModel$intercept)
    is_msm <- identical(object@sizeModel$ar_type, "MSM")
    y_dep <- as.numeric(object@dep)
    y_tail <- y_dep[(length(y_dep) - n_lag + 1L):length(y_dep)] # oldest -> newest
    y_lags_T <- rev(y_tail) # newest -> oldest: (y_T, y_{T-1}, ..., y_{T-p+1})

    dist <- object@distrib
    bdist_d <- base_sym_dist(dist)
    draw_innov_regime <- function(n_draws, state_j) {
      sig_j <- Coeff$sigma[1L, state_j]
      dp_j <- if (bdist_d == "t") Coeff$v[1L, state_j] else if (bdist_d == "GED") Coeff$K[1L, state_j] else NULL
      sk_j <- if (is_skew_dist(dist) && !is.null(Coeff$skew)) Coeff$skew[1L, state_j] else 1
      ms_draw_univariate_innov(n_draws, dist, sig_j, dp_j, sk_j)
    }

    # Vectorized Markov state step for n_sim paths
    step_states_vec <- function(prev_states, P_mat) {
      n_s <- length(prev_states)
      u <- stats::runif(n_s)
      next_s <- integer(n_s)
      for (st in seq_len(k)) {
        idx <- which(prev_states == st)
        if (length(idx) > 0L) {
          cdf_col <- cumsum(P_mat[, st])
          next_s[idx] <- pmin(findInterval(u[idx], cdf_col) + 1L, k)
        }
      }
      next_s
    }

    # ---- Exact MSM(k)-AR(p) dynamic forecasting ----
    if (is_msm) {
      mu_vec <- as.numeric(Coeff$indep_S[1L, ])
      phi_vec <- as.numeric(Coeff$indep_nS[, 1L])
      F_mat <- build_ar_companion(phi_vec)
      e1_e1T <- matrix(0, nrow = n_lag, ncol = n_lag)
      e1_e1T[1L, 1L] <- 1

      msm_init <- msm_last_expanded_prob(object, init_prob_override = init_prob)
      prob_exp <- msm_init$prob_exp
      st_grid <- msm_init$st_tbl$grid
      M_states <- msm_init$st_tbl$M

      if (method == "simulate") {
        n_sim <- as.integer(n_sim)
        draws <- matrix(0, nrow = n_ahead, ncol = n_sim)
        state_counts <- matrix(0, nrow = n_ahead, ncol = k)

        m_init <- sample.int(M_states, size = n_sim, replace = TRUE, prob = prob_exp)
        cur_state <- st_grid[m_init, 1L]
        # d_hist: n_sim x n_lag where col l is y_{T+1-l} - mu_{S_{T+1-l}}
        d_hist <- matrix(0, nrow = n_sim, ncol = n_lag)
        for (l in seq_len(n_lag)) {
          d_hist[, l] <- y_lags_T[l] - mu_vec[st_grid[m_init, l]]
        }

        for (h in seq_len(n_ahead)) {
          cur_state <- step_states_vec(cur_state, Coeff$P)
          state_counts[h, ] <- tabulate(cur_state, nbins = k)
          eps_h <- numeric(n_sim)
          for (st in seq_len(k)) {
            idx <- which(cur_state == st)
            if (length(idx) > 0L) {
              eps_h[idx] <- draw_innov_regime(length(idx), st)
            }
          }
          d_h <- as.numeric(d_hist %*% phi_vec) + eps_h
          y_h <- mu_vec[cur_state] + d_h
          draws[h, ] <- y_h
          if (n_lag > 1L) {
            d_hist <- cbind(d_h, d_hist[, seq_len(n_lag - 1L), drop = FALSE])
          } else {
            d_hist[, 1L] <- d_h
          }
        }

        alpha <- (1 - level) / 2
        out <- list(
          condMean = matrix(rowMeans(draws), nrow = n_ahead, ncol = 1L),
          condStd = matrix(apply(draws, 1L, stats::sd), nrow = n_ahead, ncol = 1L),
          stateProb = state_counts / n_sim,
          lower = matrix(apply(draws, 1L, stats::quantile, probs = alpha), nrow = n_ahead, ncol = 1L),
          upper = matrix(apply(draws, 1L, stats::quantile, probs = 1 - alpha), nrow = n_ahead, ncol = 1L)
        )
        class(out) <- "ms_forecast"
        return(out)
      }

      # Exact analytic MSM(k)-AR(p) first & second moment recursion
      s0_grid <- st_grid[, 1L]
      cur_prob <- numeric(k)
      m_cur <- lapply(seq_len(k), function(j) numeric(n_lag))
      M_cur <- lapply(seq_len(k), function(j) matrix(0, nrow = n_lag, ncol = n_lag))
      for (m_i in seq_len(M_states)) {
        w_m <- prob_exp[m_i]
        if (w_m <= 0) next
        j0 <- s0_grid[m_i]
        cur_prob[j0] <- cur_prob[j0] + w_m
        d_m <- y_lags_T - mu_vec[st_grid[m_i, seq_len(n_lag)]]
        m_cur[[j0]] <- m_cur[[j0]] + w_m * d_m
        M_cur[[j0]] <- M_cur[[j0]] + w_m * tcrossprod(d_m)
      }

      cond_mean_out <- matrix(0, nrow = n_ahead, ncol = 1L)
      cond_std_out <- matrix(0, nrow = n_ahead, ncol = 1L)
      state_prob_out <- matrix(0, nrow = n_ahead, ncol = k)

      for (h in seq_len(n_ahead)) {
        next_prob <- as.numeric(Coeff$P %*% cur_prob)
        state_prob_out[h, ] <- next_prob
        m_next <- vector("list", k)
        M_next <- vector("list", k)
        ey_h <- 0
        ey2_h <- 0
        for (j in seq_len(k)) {
          m_bar <- numeric(n_lag)
          M_bar <- matrix(0, nrow = n_lag, ncol = n_lag)
          for (i in seq_len(k)) {
            p_ji <- Coeff$P[j, i]
            m_bar <- m_bar + p_ji * m_cur[[i]]
            M_bar <- M_bar + p_ji * M_cur[[i]]
          }
          m_j <- as.numeric(F_mat %*% m_bar)
          M_j <- F_mat %*% M_bar %*% t(F_mat) + next_prob[j] * var_vec[j] * e1_e1T
          m_next[[j]] <- m_j
          M_next[[j]] <- M_j
          ey_h <- ey_h + next_prob[j] * mu_vec[j] + m_j[1L]
          ey2_h <- ey2_h + next_prob[j] * (mu_vec[j]^2) + 2 * mu_vec[j] * m_j[1L] + M_j[1L, 1L]
        }
        cond_mean_out[h, 1L] <- ey_h
        cond_std_out[h, 1L] <- sqrt(max(ey2_h - ey_h^2, 0))
        cur_prob <- next_prob
        m_cur <- m_next
        M_cur <- M_next
      }

      out <- list(
        condMean = cond_mean_out,
        condStd = cond_std_out,
        stateProb = state_prob_out
      )
      class(out) <- "ms_forecast"
      return(out)
    }

    # ---- MSI/MSA MS(k)-AR(p) dynamic forecasting ----
    # Extract regime-specific intercept alpha_j and AR coefficients phi_j (length n_lag)
    alpha_vec <- numeric(k)
    phi_mat <- matrix(0, nrow = n_lag, ncol = k)
    n_cols_ar <- length(S)
    for (j in seq_len(k)) {
      beta_j <- numeric(n_cols_ar)
      if (length(S_nS) > 0L) beta_j[S_nS] <- as.numeric(Coeff$indep_nS)
      if (length(S_S) > 0L) beta_j[S_S] <- as.numeric(Coeff$indep_S[, j])
      if (has_int) {
        alpha_vec[j] <- beta_j[1L]
        phi_mat[, j] <- beta_j[-1L]
      } else {
        phi_mat[, j] <- beta_j
      }
    }

    if (method == "simulate") {
      n_sim <- as.integer(n_sim)
      draws <- matrix(0, nrow = n_ahead, ncol = n_sim)
      state_counts <- matrix(0, nrow = n_ahead, ncol = k)

      cur_state <- sample.int(k, size = n_sim, replace = TRUE, prob = cur_prob_init)
      # hist_mat: n_sim x n_lag where col 1 is lag 1 (most recent)
      hist_mat <- matrix(rep(y_lags_T, each = n_sim), nrow = n_sim, ncol = n_lag)

      for (h in seq_len(n_ahead)) {
        cur_state <- step_states_vec(cur_state, Coeff$P)
        state_counts[h, ] <- tabulate(cur_state, nbins = k)
        y_h <- numeric(n_sim)
        for (st in seq_len(k)) {
          idx <- which(cur_state == st)
          if (length(idx) > 0L) {
            eps_st <- draw_innov_regime(length(idx), st)
            y_h[idx] <- alpha_vec[st] + as.numeric(hist_mat[idx, , drop = FALSE] %*% phi_mat[, st]) + eps_st
          }
        }
        draws[h, ] <- y_h
        if (n_lag > 1L) {
          hist_mat <- cbind(y_h, hist_mat[, seq_len(n_lag - 1L), drop = FALSE])
        } else {
          hist_mat[, 1L] <- y_h
        }
      }

      alpha <- (1 - level) / 2
      out <- list(
        condMean = matrix(rowMeans(draws), nrow = n_ahead, ncol = 1L),
        condStd = matrix(apply(draws, 1L, stats::sd), nrow = n_ahead, ncol = 1L),
        stateProb = state_counts / n_sim,
        lower = matrix(apply(draws, 1L, stats::quantile, probs = alpha), nrow = n_ahead, ncol = 1L),
        upper = matrix(apply(draws, 1L, stats::quantile, probs = 1 - alpha), nrow = n_ahead, ncol = 1L)
      )
      class(out) <- "ms_forecast"
      return(out)
    }

    # Exact Krolzig (1997) / Francq-Zakoian (2001) analytic multi-step moment recursion
    F_list <- lapply(seq_len(k), function(j) build_ar_companion(phi_mat[, j]))
    c_list <- lapply(seq_len(k), function(j) {
      v <- numeric(n_lag)
      v[1L] <- alpha_vec[j]
      v
    })
    e1_e1T <- matrix(0, nrow = n_lag, ncol = n_lag)
    e1_e1T[1L, 1L] <- 1

    cur_prob <- cur_prob_init
    m_cur <- lapply(seq_len(k), function(j) cur_prob[j] * y_lags_T)
    M_cur <- lapply(seq_len(k), function(j) cur_prob[j] * tcrossprod(y_lags_T))

    cond_mean_out <- matrix(0, nrow = n_ahead, ncol = 1L)
    cond_std_out <- matrix(0, nrow = n_ahead, ncol = 1L)
    state_prob_out <- matrix(0, nrow = n_ahead, ncol = k)

    for (h in seq_len(n_ahead)) {
      next_prob <- as.numeric(Coeff$P %*% cur_prob)
      state_prob_out[h, ] <- next_prob
      m_next <- vector("list", k)
      M_next <- vector("list", k)
      ey_h <- 0
      ey2_h <- 0

      for (j in seq_len(k)) {
        m_bar <- numeric(n_lag)
        M_bar <- matrix(0, nrow = n_lag, ncol = n_lag)
        for (i in seq_len(k)) {
          p_ji <- Coeff$P[j, i]
          m_bar <- m_bar + p_ji * m_cur[[i]]
          M_bar <- M_bar + p_ji * M_cur[[i]]
        }
        F_j <- F_list[[j]]
        c_j <- c_list[[j]]
        Fm_bar <- as.numeric(F_j %*% m_bar)
        m_j <- next_prob[j] * c_j + Fm_bar
        cross_term <- tcrossprod(c_j, Fm_bar)
        M_j <- next_prob[j] * tcrossprod(c_j) + cross_term + t(cross_term) +
          F_j %*% M_bar %*% t(F_j) + next_prob[j] * var_vec[j] * e1_e1T

        m_next[[j]] <- m_j
        M_next[[j]] <- M_j
        ey_h <- ey_h + m_j[1L]
        ey2_h <- ey2_h + M_j[1L, 1L]
      }

      cond_mean_out[h, 1L] <- ey_h
      cond_std_out[h, 1L] <- sqrt(max(ey2_h - ey_h^2, 0))
      cur_prob <- next_prob
      m_cur <- m_next
      M_cur <- M_next
    }

    out <- list(
      condMean = cond_mean_out,
      condStd = cond_std_out,
      stateProb = state_prob_out
    )
    class(out) <- "ms_forecast"
    return(out)
  }

  # Exogenous newdata forecast
  nIndep <- object@sizeModel$nIndep
  if (is.data.frame(newdata) && !is.null(object@formula)) {
    tt <- stats::delete.response(stats::terms(object@formula))
    X_new <- stats::model.matrix(tt, data = newdata)
  } else {
    if (is.null(dim(newdata)) && length(newdata) == nIndep) {
      X_new <- matrix(as.numeric(newdata), nrow = 1L, ncol = nIndep)
    } else {
      X_new <- as.matrix(newdata)
    }
  }

  if (ncol(X_new) != nIndep) {
    cli::cli_abort(
      "The number of columns in `newdata` ({ncol(X_new)}) must match the model ({nIndep})."
    )
  }

  n_ahead <- as.integer(n_ahead)
  if (nrow(X_new) > 1L && n_ahead == 1L) {
    n_ahead <- nrow(X_new)
  } else if (nrow(X_new) == 1L && n_ahead > 1L) {
    X_new <- X_new[rep(1L, n_ahead), , drop = FALSE]
  } else if (nrow(X_new) != n_ahead) {
    cli::cli_abort(
      "`nrow(newdata)` ({nrow(X_new)}) must be either 1 or equal to `n_ahead` ({n_ahead})."
    )
  }

  # Resolve TVTP transition matrices if applicable
  P_arr_fc <- NULL
  if (isTRUE(object@sizeModel$has_tvtp)) {
    n_z <- object@sizeModel$n_z
    if (!is.null(tvtp_newdata)) {
      if (is.data.frame(tvtp_newdata) && !is.null(object@tvtp_formula)) {
        Z_fc <- stats::model.matrix(object@tvtp_formula, data = tvtp_newdata)
      } else {
        Z_fc <- as.matrix(tvtp_newdata)
      }
    } else if (is.data.frame(newdata) && !is.null(object@tvtp_formula)) {
      Z_fc <- stats::model.matrix(object@tvtp_formula, data = newdata)
    } else {
      # Hold last observed TVTP covariate row constant
      Z_fc <- object@tvtp_indep[nrow(object@tvtp_indep), , drop = FALSE]
    }
    if (ncol(Z_fc) != n_z) {
      cli::cli_abort("`tvtp_newdata` must have {n_z} columns to match the TVTP model.")
    }
    if (nrow(Z_fc) == 1L && n_ahead > 1L) {
      Z_fc <- Z_fc[rep(1L, n_ahead), , drop = FALSE]
    }
    if (nrow(Z_fc) != n_ahead) {
      cli::cli_abort("`nrow(tvtp_newdata)` ({nrow(Z_fc)}) must be 1 or equal to `n_ahead` ({n_ahead}).")
    }
    gamma_vec <- unlist(lapply(Coeff$tvtp, as.numeric), use.names = FALSE)
    P_arr_fc <- tvtp_build_P_array(gamma_vec, Z_fc, k)
  }

  X_S <- X_new[, S_S, drop = FALSE]
  X_nS <- X_new[, S_nS, drop = FALSE]

  cond_mean_out <- matrix(0, nrow = n_ahead, ncol = 1L)
  cond_std_out <- matrix(0, nrow = n_ahead, ncol = 1L)
  state_prob_out <- matrix(0, nrow = n_ahead, ncol = k)

  q_mat <- if (!is.null(quantiles)) {
    if (!is.numeric(quantiles) || any(quantiles <= 0 | quantiles >= 1)) {
      cli::cli_abort("`quantiles` must be numeric probabilities strictly between 0 and 1.")
    }
    m <- matrix(0, nrow = n_ahead, ncol = length(quantiles))
    colnames(m) <- sprintf("q%.3g", quantiles)
    m
  } else {
    NULL
  }
  var_out <- if (!is.null(var_level)) {
    if (!is.numeric(var_level) || length(var_level) != 1L || var_level <= 0 || var_level >= 0.5) {
      cli::cli_abort("`var_level` must be a single probability in `(0, 0.5)`.")
    }
    matrix(0, nrow = n_ahead, ncol = 1L)
  } else {
    NULL
  }
  es_out <- if (!is.null(var_level)) matrix(0, nrow = n_ahead, ncol = 1L) else NULL
  sigma_vec <- as.numeric(Coeff$sigma)
  bdist_fc <- base_sym_dist(object@distrib)
  dist_param <- if (bdist_fc == "t") {
    as.numeric(Coeff$v)
  } else if (bdist_fc == "GED") {
    as.numeric(Coeff$K)
  } else {
    NULL
  }
  skew_vec <- if (!is.null(Coeff$skew)) as.numeric(Coeff$skew) else NULL

  cur_prob <- cur_prob_init

  for (h in seq_len(n_ahead)) {
    P_h <- if (!is.null(P_arr_fc)) P_arr_fc[, , h] else Coeff$P
    cur_prob <- as.numeric(P_h %*% cur_prob)
    state_prob_out[h, ] <- cur_prob

    nS_part <- if (length(S_nS) > 0L) as.numeric(X_nS[h, , drop = FALSE] %*% Coeff$indep_nS) else 0
    state_means <- numeric(k)
    for (j in seq_len(k)) {
      state_means[j] <- nS_part + as.numeric(X_S[h, , drop = FALSE] %*% Coeff$indep_S[, j])
    }

    mu_bar <- sum(state_means * cur_prob)
    within_var <- sum(var_vec * cur_prob)
    between_var <- sum(cur_prob * (state_means - mu_bar)^2)

    cond_mean_out[h, 1L] <- mu_bar
    cond_std_out[h, 1L] <- sqrt(max(within_var + between_var, 0))

    if (!is.null(q_mat)) {
      for (qi in seq_along(quantiles)) {
        q_mat[h, qi] <- mixture_quantile(
          quantiles[qi], cur_prob, state_means, sigma_vec, object@distrib, dist_param, skew_vec
        )
      }
    }
    if (!is.null(var_out)) {
      v_h <- mixture_quantile(
        var_level, cur_prob, state_means, sigma_vec, object@distrib, dist_param, skew_vec
      )
      var_out[h, 1L] <- v_h
      es_out[h, 1L] <- mixture_es(
        var_level, v_h, cur_prob, state_means, sigma_vec, object@distrib, dist_param, skew_vec
      )
    }
  }

  res <- list(
    condMean = cond_mean_out,
    condStd = cond_std_out,
    stateProb = state_prob_out
  )
  if (!is.null(q_mat)) res$quantiles <- q_mat
  if (!is.null(var_out)) {
    res$VaR <- var_out
    res$ES <- es_out
  }
  class(res) <- "ms_forecast"
  res
}

#' Out-of-Sample Predictive Density and Point Forecast Evaluation
#'
#' Filters new observations through a frozen [MS_Model] using [ms_filter()] and
#' evaluates 1-step-ahead out-of-sample predictive accuracy using both proper
#' scoring rules (Mean Log Predictive Score and Continuous Ranked Probability
#' Score, CRPS) and point forecast metrics (RMSE and MAE).
#'
#' @param object A fitted [MS_Model] object.
#' @param newdata New explanatory data (matrix or data frame matching `object`).
#' @param dep Optional vector of new dependent observations (not needed when
#'   `newdata` is a data frame containing the response for a formula-fitted model).
#' @param tvtp_newdata Optional TVTP covariates for TVTP models.
#' @param init_prob Initial state probability specification passed to
#'   [ms_filter()] (default `"last"`).
#'
#' @return An S3 list of class `"ms_score"` containing `n_obs`, `log_score`
#'   (mean log predictive density; higher is better), `crps` (mean CRPS; lower
#'   is better), `rmse`, `mae`, and per-observation vectors `log_ft` and
#'   `crps_t`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
#' sc <- ms_score(fit, newdata = df[201:250, ])
#' print(sc)
ms_score <- function(object, newdata, dep = NULL, tvtp_newdata = NULL,
                     init_prob = "last") {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model}.")
  }
  flt <- ms_filter(
    object = object, newdata = newdata, dep = dep,
    tvtp_newdata = tvtp_newdata, init_prob = init_prob
  )
  y <- as.numeric(flt$dep)
  ok <- is.finite(y)
  y_ok <- y[ok]
  pred_m <- as.numeric(flt$predMean)[ok]
  log_ft_ok <- flt$log_ft[ok]
  n_obs <- length(y_ok)

  rmse <- sqrt(mean((y_ok - pred_m)^2))
  mae <- mean(abs(y_ok - pred_m))
  log_score <- mean(log_ft_ok)

  sigma_vec <- as.numeric(object@Coeff$sigma)
  dist <- object@distrib
  bdist_sc <- base_sym_dist(dist)
  dist_param <- if (bdist_sc == "t") {
    as.numeric(object@Coeff$v)
  } else if (bdist_sc == "GED") {
    as.numeric(object@Coeff$K)
  } else {
    NULL
  }
  skew_vec <- if (!is.null(object@Coeff$skew)) as.numeric(object@Coeff$skew) else NULL

  crps_t <- numeric(n_obs)
  W_ok <- flt$predProb[ok, , drop = FALSE]
  M_ok <- flt$stateMean[ok, , drop = FALSE]

  if (dist == "Normal") {
    for (i in seq_len(n_obs)) {
      crps_t[i] <- crps_normal_mixture(y_ok[i], W_ok[i, ], M_ok[i, ], sigma_vec)
    }
  } else {
    # Quantile-based pinball loss approximation to CRPS (exact in the limit)
    tau <- (seq_len(25L) - 0.5) / 25L
    for (i in seq_len(n_obs)) {
      qs <- vapply(tau, mixture_quantile, numeric(1),
                   weights = W_ok[i, ], state_means = M_ok[i, ],
                   sigma_vec = sigma_vec, dist = dist,
                   dist_param = dist_param, skew_vec = skew_vec)
      err <- y_ok[i] - qs
      crps_t[i] <- 2 * mean(err * (tau - (err < 0)))
    }
  }

  structure(
    list(
      n_obs = n_obs,
      log_score = log_score,
      crps = mean(crps_t),
      rmse = rmse,
      mae = mae,
      log_ft = flt$log_ft,
      crps_t = crps_t,
      distrib = dist
    ),
    class = "ms_score"
  )
}

#' @export
print.ms_score <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Out-of-Sample Predictive Score Evaluation")
    cli::cli_bullets(c(
      "*" = "Evaluated Observations: {.val {x$n_obs}} | Distribution: {.val {x$distrib}}",
      "*" = "Mean Log Predictive Score: {.val {round(x$log_score, 4)}} (higher is better)",
      "*" = "Mean CRPS: {.val {round(x$crps, 4)}} (lower is better)",
      "*" = "Point Accuracy: RMSE = {.val {round(x$rmse, 4)}} | MAE = {.val {round(x$mae, 4)}}"
    ))
  })
  cli::cat_line(lines)
  invisible(x)
}
