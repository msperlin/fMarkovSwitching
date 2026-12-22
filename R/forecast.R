#' Forecast Conditional Mean and Volatility from a Fitted `MS_Model`
#'
#' Computes 1-step or multi-step ahead forecasts of the conditional mean,
#' conditional standard deviation, and regime probabilities from a fitted
#' [MS_Model] object.
#'
#' @param object An S7 object of class [MS_Model].
#' @param newdata Matrix of new explanatory variables (1 row for 1-step ahead,
#'   or `n_ahead` rows for multi-step ahead), or a data frame when `object` was
#'   fitted via [ms_fit()].
#' @param n_ahead Positive integer number of forecast horizons (default `1L`).
#'   If `nrow(newdata) > 1` and `n_ahead == 1L`, `n_ahead` is automatically set
#'   to `nrow(newdata)`.
#'
#' @return A named list with:
#'   - `condMean`: `n_ahead x 1` numeric matrix of forecasted conditional means
#'   - `condStd`: `n_ahead x 1` numeric matrix of forecasted conditional standard deviations
#'   - `stateProb`: `n_ahead x k` numeric matrix of forecasted regime probabilities
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
#' ms_forecast(fit, newdata = indep[201:205, ], n_ahead = 5)
ms_forecast <- function(object, newdata, n_ahead = 1L) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an S7 object of class {.cls MS_Model}.")
  }
  if (!is.numeric(n_ahead) || length(n_ahead) != 1L || n_ahead < 1) {
    cli::cli_abort("`n_ahead` must be a positive integer.")
  }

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

  S <- object@sizeModel$S
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  k <- object@k
  Coeff <- object@Coeff

  X_S <- X_new[, S_S, drop = FALSE]
  X_nS <- X_new[, S_nS, drop = FALSE]

  cond_mean_out <- matrix(0, nrow = n_ahead, ncol = 1L)
  cond_std_out <- matrix(0, nrow = n_ahead, ncol = 1L)
  state_prob_out <- matrix(0, nrow = n_ahead, ncol = k)

  cur_prob <- as.numeric(object@filtProb[object@sizeModel$nr, ])

  for (h in seq_len(n_ahead)) {
    cur_prob <- as.numeric(Coeff$P %*% cur_prob)
    state_prob_out[h, ] <- cur_prob

    nS_part <- if (length(S_nS) > 0L) as.numeric(X_nS[h, , drop = FALSE] %*% Coeff$indep_nS) else 0
    state_means <- numeric(k)
    for (j in seq_len(k)) {
      state_means[j] <- nS_part + as.numeric(X_S[h, , drop = FALSE] %*% Coeff$indep_S[, j])
    }

    cond_mean_out[h, 1L] <- sum(state_means * cur_prob)
    cond_std_out[h, 1L] <- as.numeric(Coeff$sigma %*% cur_prob)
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
