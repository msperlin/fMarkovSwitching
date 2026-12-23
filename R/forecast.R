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
    return(ms_forecast_mv(
      object = object,
      newdata = newdata,
      n_ahead = n_ahead,
      method = method,
      n_sim = n_sim,
      level = level
    ))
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

  # Dynamic MS-AR forecasting when newdata is NULL
  if (is.null(newdata)) {
    if (!isTRUE(object@sizeModel$is_var)) {
      cli::cli_abort("`newdata` is required unless `object` was fitted with {.fn ms_var_fit}.")
    }
    n_ahead <- as.integer(n_ahead)
    n_lag <- object@sizeModel$n_lag
    has_int <- isTRUE(object@sizeModel$intercept)
    y_dep <- as.numeric(object@dep)
    y_tail <- y_dep[(length(y_dep) - n_lag + 1L):length(y_dep)] # oldest -> newest

    build_ar_x <- function(hist_vec) {
      lags <- rev(hist_vec) # lag 1 is most recent
      if (has_int) c(1, lags) else lags
    }

    draw_eps <- function(state_j) {
      sig_j <- Coeff$sigma[1L, state_j]
      if (object@distrib == "Normal") {
        return(sig_j * stats::rnorm(1L))
      }
      if (object@distrib == "t") {
        return(sig_j * stats::rt(1L, df = Coeff$v[1L, state_j]))
      }
      K_j <- Coeff$K[1L, state_j]
      sgn <- if (stats::runif(1L) < 0.5) -1 else 1
      sig_j * sgn * (stats::rgamma(1L, shape = K_j, rate = 0.5)^K_j)
    }

    if (method == "simulate") {
      n_sim <- as.integer(n_sim)
      draws <- matrix(0, nrow = n_ahead, ncol = n_sim)
      state_counts <- matrix(0, nrow = n_ahead, ncol = k)

      for (s in seq_len(n_sim)) {
        hist_s <- y_tail
        cur_state <- sample.int(k, size = 1L, prob = cur_prob_init)
        for (h in seq_len(n_ahead)) {
          cur_state <- sample.int(k, size = 1L, prob = Coeff$P[, cur_state])
          state_counts[h, cur_state] <- state_counts[h, cur_state] + 1
          x_h <- build_ar_x(hist_s)
          nS_part <- if (length(S_nS) > 0L) sum(x_h[S_nS] * as.numeric(Coeff$indep_nS)) else 0
          s_part <- sum(x_h[S_S] * as.numeric(Coeff$indep_S[, cur_state]))
          y_h <- nS_part + s_part + draw_eps(cur_state)
          draws[h, s] <- y_h
          hist_s <- if (n_lag > 1L) c(hist_s[-1L], y_h) else y_h
        }
      }

      alpha <- (1 - level) / 2
      cond_mean_out <- matrix(rowMeans(draws), nrow = n_ahead, ncol = 1L)
      cond_std_out <- matrix(apply(draws, 1L, stats::sd), nrow = n_ahead, ncol = 1L)
      lower_out <- matrix(apply(draws, 1L, stats::quantile, probs = alpha), nrow = n_ahead, ncol = 1L)
      upper_out <- matrix(apply(draws, 1L, stats::quantile, probs = 1 - alpha), nrow = n_ahead, ncol = 1L)

      return(list(
        condMean = cond_mean_out,
        condStd = cond_std_out,
        stateProb = state_counts / n_sim,
        lower = lower_out,
        upper = upper_out
      ))
    }

    # Analytic recursive MS-AR forecast
    cond_mean_out <- matrix(0, nrow = n_ahead, ncol = 1L)
    cond_std_out <- matrix(0, nrow = n_ahead, ncol = 1L)
    state_prob_out <- matrix(0, nrow = n_ahead, ncol = k)
    cur_prob <- cur_prob_init
    hist_cur <- y_tail

    for (h in seq_len(n_ahead)) {
      cur_prob <- as.numeric(Coeff$P %*% cur_prob)
      state_prob_out[h, ] <- cur_prob
      x_h <- build_ar_x(hist_cur)

      nS_part <- if (length(S_nS) > 0L) sum(x_h[S_nS] * as.numeric(Coeff$indep_nS)) else 0
      state_means <- numeric(k)
      for (j in seq_len(k)) {
        state_means[j] <- nS_part + sum(x_h[S_S] * as.numeric(Coeff$indep_S[, j]))
      }

      mu_bar <- sum(state_means * cur_prob)
      within_var <- sum(var_vec * cur_prob)
      between_var <- sum(cur_prob * (state_means - mu_bar)^2)

      cond_mean_out[h, 1L] <- mu_bar
      cond_std_out[h, 1L] <- sqrt(max(within_var + between_var, 0))
      hist_cur <- if (n_lag > 1L) c(hist_cur[-1L], mu_bar) else mu_bar
    }

    return(list(
      condMean = cond_mean_out,
      condStd = cond_std_out,
      stateProb = state_prob_out
    ))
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
