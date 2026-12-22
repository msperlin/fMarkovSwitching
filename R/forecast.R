#' Forecast Conditional Mean and Volatility from a Fitted `MS_Model`
#'
#' Computes 1-step or multi-step ahead forecasts of the conditional mean,
#' conditional standard deviation (including between-regime variance via the Law
#' of Total Variance), and regime probabilities from a fitted [MS_Model] object.
#' For MS-AR models fitted with [ms_var_fit()], omitting `newdata` performs
#' dynamic multi-step forecasting (analytic recursive or Monte Carlo simulation).
#'
#' @param object An S7 object of class [MS_Model].
#' @param newdata Optional matrix of new explanatory variables (1 row for 1-step
#'   ahead, or `n_ahead` rows for multi-step ahead), or a data frame when
#'   `object` was fitted via [ms_fit()]. May be omitted (`NULL`) for MS-AR
#'   models fitted via [ms_var_fit()] to run dynamic multi-step forecasting.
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
#'
#' @return A named list with:
#'   - `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional means
#'   - `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional standard deviations
#'   - `stateProb`: `n_ahead x k` numeric matrix of forecasted regime probabilities
#'   - `lower`, `upper`: `n_ahead x 1` predictive interval bounds (when `method = "simulate"`)
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
#' ms_forecast(fit, newdata = indep[201:205, ], n_ahead = 5)
ms_forecast <- function(object, newdata = NULL, n_ahead = 1L,
                        tvtp_newdata = NULL,
                        method = c("analytic", "simulate"),
                        n_sim = 500L, level = 0.95) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an S7 object of class {.cls MS_Model}.")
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
  cur_prob_init <- as.numeric(object@filtProb[object@sizeModel$nr, ])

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
  }

  list(
    condMean = cond_mean_out,
    condStd = cond_std_out,
    stateProb = state_prob_out
  )
}

#' 1-Step-Ahead Forecast for a Markov Switching Model (Legacy Interface)
#'
#' Backward-compatible wrapper around [ms_forecast()].
#'
#' @param myModel An S7 object of class [MS_Model].
#' @param newIndep Matrix (1 row) of explanatory variables for `t + 1`.
#'
#' @return A list with `condMean` and `condStd` (`1 x 1` numeric matrices).
#' @export
MS_Regress_For <- function(myModel, newIndep) {
  fc <- ms_forecast(object = myModel, newdata = newIndep, n_ahead = 1L)
  list(condMean = fc$condMean, condStd = fc$condStd)
}
