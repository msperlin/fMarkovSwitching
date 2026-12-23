# Internal helper for selecting distinct state colors
ms_state_colors <- function(k) {
  base_colors <- c("#D55E00", "#0072B2", "#009E73", "#000000")
  if (k <= length(base_colors)) {
    return(base_colors[seq_len(k)])
  }
  extra <- setdiff(grDevices::colors(), c("red", "blue", "green", "black", "white"))
  c(base_colors, extra[seq_len(k - length(base_colors))])
}

ms_time_axis <- function(object) {
  if (!is.null(object@time_index) && length(object@time_index) == object@sizeModel$nr) {
    return(object@time_index)
  }
  seq_len(object@sizeModel$nr)
}

# Build contiguous [xmin, xmax] shading intervals where smoothProb[, regime] >= threshold
ms_regime_spans <- function(time_vec, prob_vec, threshold = 0.5) {
  flag <- !is.na(prob_vec) & (prob_vec >= threshold)
  n <- length(flag)
  if (!any(flag)) {
    return(data.frame(xmin = time_vec[0], xmax = time_vec[0]))
  }
  r <- rle(flag)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L
  keep <- which(r$values)
  xmin <- time_vec[starts[keep]]
  xmax <- time_vec[pmin(ends[keep] + 1L, n)]
  data.frame(xmin = xmin, xmax = xmax)
}

# Internal tidy parameter table used by both tidy() and confint()
ms_param_table_uni <- function(x) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- x@k
  S_S <- x@sizeModel$S_S
  S_nS <- x@sizeModel$S_nS
  col_names <- if (!is.null(x@indep) && !is.null(colnames(x@indep))) colnames(x@indep) else NULL
  col_label <- function(idx) {
    if (!is.null(col_names) && nzchar(col_names[idx])) col_names[idx] else sprintf("x%d", idx)
  }

  terms_v <- character(0)
  regime_v <- character(0)
  est_v <- numeric(0)
  se_v <- numeric(0)

  if (length(S_nS) > 0L) {
    for (i in seq_along(S_nS)) {
      terms_v <- c(terms_v, col_label(S_nS[i]))
      regime_v <- c(regime_v, "all")
      est_v <- c(est_v, as.numeric(x@Coeff$indep_nS[i]))
      se_v <- c(se_v, as.numeric(x@Coeff_Std$indep_nS[i]))
    }
  }
  for (i in seq_along(S_S)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("%s [R%d]", col_label(S_S[i]), j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$indep_S[i, j]))
      se_v <- c(se_v, as.numeric(x@Coeff_Std$indep_S[i, j]))
    }
  }
  for (j in seq_len(k)) {
    terms_v <- c(terms_v, sprintf("sigma [R%d]", j))
    regime_v <- c(regime_v, sprintf("Regime %d", j))
    est_v <- c(est_v, as.numeric(x@Coeff$sigma[1L, j]))
    se_v <- c(se_v, as.numeric(x@Coeff_Std$sigma[1L, j]))
  }
  if (x@distrib == "t" && !is.null(x@Coeff$v)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("v [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$v[1L, j]))
      se_v <- c(se_v, as.numeric(x@Coeff_Std$v[1L, j]))
    }
  }
  if (x@distrib == "GED" && !is.null(x@Coeff$K)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("K [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$K[1L, j]))
      se_v <- c(se_v, as.numeric(x@Coeff_Std$K[1L, j]))
    }
  }
  if (!isTRUE(x@sizeModel$has_tvtp)) {
    for (j in seq_len(k)) {
      for (i in seq_len(k)) {
        terms_v <- c(terms_v, sprintf("P[%d|%d]", i, j))
        regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
        est_v <- c(est_v, as.numeric(x@Coeff$P[i, j]))
        se_v <- c(se_v, as.numeric(x@Coeff_Std$P[i, j]))
      }
    }
  }

  stat_v <- est_v / se_v
  p_v <- 2 * (1 - stats::pt(abs(stat_v), df = df_res))
  data.frame(
    term = terms_v,
    regime = regime_v,
    estimate = est_v,
    std.error = se_v,
    statistic = stat_v,
    p.value = p_v,
    stringsAsFactors = FALSE
  )
}

ms_param_table_mv <- function(x) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- x@k
  nEq <- x@nEq
  eq_names <- if (!is.null(x@sizeModel$eq_names)) x@sizeModel$eq_names else sprintf("Eq%d", seq_len(nEq))
  has_se <- length(x@Coeff_Std) > 0L

  eq_v <- character(0)
  terms_v <- character(0)
  regime_v <- character(0)
  est_v <- numeric(0)
  se_v <- numeric(0)

  for (eq in seq_len(nEq)) {
    S_eq <- x@sizeModel$S[[eq]]
    S_S <- which(S_eq == 1)
    S_nS <- which(S_eq == 0)
    cn <- colnames(x@indep[[eq]])
    clab <- function(idx) if (!is.null(cn) && nzchar(cn[idx])) cn[idx] else sprintf("x%d", idx)
    if (length(S_nS) > 0L) {
      for (i in seq_along(S_nS)) {
        eq_v <- c(eq_v, eq_names[eq])
        terms_v <- c(terms_v, sprintf("%s:%s", eq_names[eq], clab(S_nS[i])))
        regime_v <- c(regime_v, "all")
        est_v <- c(est_v, as.numeric(x@Coeff$indep_nS[[eq]][i]))
        se_v <- c(se_v, if (has_se) as.numeric(x@Coeff_Std$indep_nS[[eq]][i]) else NA_real_)
      }
    }
    if (length(S_S) > 0L) {
      for (i in seq_along(S_S)) {
        for (j in seq_len(k)) {
          eq_v <- c(eq_v, eq_names[eq])
          terms_v <- c(terms_v, sprintf("%s:%s [R%d]", eq_names[eq], clab(S_S[i]), j))
          regime_v <- c(regime_v, sprintf("Regime %d", j))
          est_v <- c(est_v, as.numeric(x@Coeff$indep_S[[eq]][i, j]))
          se_v <- c(se_v, if (has_se) as.numeric(x@Coeff_Std$indep_S[[eq]][i, j]) else NA_real_)
        }
      }
    }
  }
  for (j in seq_len(k)) {
    for (i in seq_len(k)) {
      eq_v <- c(eq_v, "transition")
      terms_v <- c(terms_v, sprintf("P[%d|%d]", i, j))
      regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
      est_v <- c(est_v, as.numeric(x@Coeff$P[i, j]))
      se_v <- c(se_v, if (has_se && !is.null(x@Coeff_Std$P)) as.numeric(x@Coeff_Std$P[i, j]) else NA_real_)
    }
  }

  stat_v <- est_v / se_v
  p_v <- 2 * (1 - stats::pt(abs(stat_v), df = df_res))
  data.frame(
    equation = eq_v,
    term = terms_v,
    regime = regime_v,
    estimate = est_v,
    std.error = se_v,
    statistic = stat_v,
    p.value = p_v,
    stringsAsFactors = FALSE
  )
}

# Internal helper to compute state means for a fitted MS_Model
ms_state_means <- function(object) {
  if (is.null(object@indep)) {
    return(NULL)
  }
  S_S <- object@sizeModel$S_S
  S_nS <- object@sizeModel$S_nS
  X_S <- object@indep[, S_S, drop = FALSE]
  X_nS <- object@indep[, S_nS, drop = FALSE]
  nr <- nrow(object@indep)
  k <- object@k
  nS_part <- if (length(S_nS) > 0L) as.numeric(X_nS %*% object@Coeff$indep_nS) else rep(0, nr)
  M <- matrix(0, nrow = nr, ncol = k)
  for (j in seq_len(k)) {
    M[, j] <- nS_part + as.numeric(X_S %*% object@Coeff$indep_S[, j])
  }
  M
}

# Internal helper to compute per-regime mean matrices for a fitted MS_MV_Model
ms_mv_state_means <- function(object) {
  nr <- object@sizeModel$nr
  nEq <- object@nEq
  k <- object@k
  out <- vector("list", k)
  for (j in seq_len(k)) {
    mu_j <- matrix(0, nrow = nr, ncol = nEq)
    for (eq in seq_len(nEq)) {
      S_eq <- object@sizeModel$S[[eq]]
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      X_eq <- object@indep[[eq]]
      nS_part <- if (length(ns_idx) > 0L) as.numeric(X_eq[, ns_idx, drop = FALSE] %*% object@Coeff$indep_nS[[eq]]) else rep(0, nr)
      S_part <- if (length(s_idx) > 0L) as.numeric(X_eq[, s_idx, drop = FALSE] %*% object@Coeff$indep_S[[eq]][, j]) else rep(0, nr)
      mu_j[, eq] <- nS_part + S_part
    }
    out[[j]] <- mu_j
  }
  out
}

# ---- S7 methods for MS_Model ----

#' Methods for `MS_Model` Objects
#'
#' Standard S7 methods for printing, summarizing, extracting model quantities,
#' predicting, plotting, and tidying fitted [MS_Model] objects.
#'
#' @param x,object An [MS_Model] object.
#' @param newdata Optional matrix or data frame of new explanatory variables for
#'   `predict()`. May be omitted for MS-AR models fitted with [ms_var_fit()].
#' @param n_ahead Integer number of forecast steps ahead (default `1L`).
#' @param type For `fitted()`: `"filtered"` (default), `"predicted"` (1-step-ahead),
#'   or `"smoothed"`. For `residuals()`: `"response"` (default), `"predicted"`,
#'   or `"standardized"`. For `autoplot()`: `"smooth"` or `"filtered"`.
#' @param ... Additional arguments passed to underlying methods (e.g.
#'   [ms_forecast()]).
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `summary()` returns an [MS_Model_Summary] object.
#' - `coef()` returns a named numeric vector of estimated parameters.
#' - `vcov()` returns the variance-covariance matrix of estimated parameters.
#' - `confint()` returns a numeric matrix with lower and upper confidence limits.
#' - `logLik()` returns an object of class `"logLik"`.
#' - `AIC()`, `BIC()`, and `nobs()` return numeric/integer scalars.
#' - `fitted()` and `residuals()` return numeric vectors.
#' - `predict()` returns the forecast list from [ms_forecast()].
#' - `autoplot()` returns a `ggplot2` object.
#' - `tidy()`, `glance()`, and `augment()` return data frames.
#'
#' @name MS_Model-methods
NULL

S7::method(print, MS_Model) <- function(x, ...) {
  n_S <- x@sizeModel$n_S
  n_nS <- x@sizeModel$n_nS
  S_S <- x@sizeModel$S_S
  S_nS <- x@sizeModel$S_nS
  Coeff <- x@Coeff
  Coeff_Std <- x@Coeff_Std
  k <- x@k
  distrib <- x@distrib
  stateDur <- x@stateDur
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  ll <- stats::logLik(x)
  rcm_val <- ms_rcm(x)

  col_names <- if (!is.null(x@indep) && !is.null(colnames(x@indep))) {
    colnames(x@indep)
  } else {
    NULL
  }
  col_label <- function(idx) {
    if (!is.null(col_names) && nzchar(col_names[idx])) {
      sprintf("%s (col %d)", col_names[idx], idx)
    } else {
      sprintf("Column %d", idx)
    }
  }

  fmt_est <- function(val, se, show_p = TRUE) {
    if (is.finite(se) && se > 0) {
      if (show_p) {
        pval <- 2 * (1 - stats::pt(abs(val / se), df_res))
        sprintf("%8.4f  (SE = %.4f, p = %.3f)", val, se, pval)
      } else {
        sprintf("%8.4f  (SE = %.4f)", val, se)
      }
    } else if (is.finite(se) && se == 0) {
      sprintf("%8.4f  (fixed)", val)
    } else {
      sprintf("%8.4f  (SE = NA)", val)
    }
  }

  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Regression Model ({.cls MS_Model})")
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Optimization converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {k}} | Distribution: {.val {distrib}} | Parameters: {.val {x@nParameter}}",
      "*" = "Log-Likelihood: {.val {round(as.numeric(ll), 4)}} | AIC: {.val {round(stats::AIC(ll), 4)}} | BIC: {.val {round(stats::BIC(ll), 4)}} | RCM: {.val {round(rcm_val, 2)}}"
    ))

    cli::cli_h2("Non-Switching Parameters")
    if (n_nS == 0L) {
      cli::cli_alert_info("No non-switching parameters in this model.")
    } else {
      ns_items <- vapply(seq_len(n_nS), function(i) {
        sprintf("%s: %s", col_label(S_nS[i]), fmt_est(Coeff$indep_nS[i], Coeff_Std$indep_nS[i]))
      }, character(1))
      names(ns_items) <- rep("*", length(ns_items))
      cli::cli_bullets(ns_items)
    }

    cli::cli_h2("Switching Parameters")
    for (i in seq_len(k)) {
      cli::cli_text("{.strong Regime {i}}")
      items <- c("*" = sprintf("Sigma: %s", fmt_est(Coeff$sigma[i], Coeff_Std$sigma[i], show_p = FALSE)))
      if (distrib == "t") {
        items <- c(items, "*" = sprintf("Degrees of freedom (v): %s", fmt_est(Coeff$v[i], Coeff_Std$v[i], show_p = FALSE)))
      } else if (distrib == "GED") {
        items <- c(items, "*" = sprintf("GED shape (K): %s", fmt_est(Coeff$K[i], Coeff_Std$K[i], show_p = FALSE)))
      }
      cli::cli_bullets(items)
    }

    for (i in seq_len(n_S)) {
      cli::cli_text("{.strong {col_label(S_S[i])}}")
      b_items <- vapply(seq_len(k), function(j) {
        sprintf("Regime %d: %s", j, fmt_est(Coeff$indep_S[i, j], Coeff_Std$indep_S[i, j]))
      }, character(1))
      names(b_items) <- rep("*", length(b_items))
      cli::cli_bullets(b_items)
    }

    if (isTRUE(x@sizeModel$has_tvtp)) {
      cli::cli_h2("Time-Varying Transition Probabilities (Average P)")
    } else {
      cli::cli_h2("Transition Probabilities Matrix")
    }
    p_mat <- Coeff$P
    rownames(p_mat) <- sprintf("To R%d", seq_len(k))
    colnames(p_mat) <- sprintf("From R%d", seq_len(k))
    cli::cli_verbatim(utils::capture.output(print(round(p_mat, 4))))

    if (!isTRUE(x@sizeModel$has_tvtp) && !is.null(Coeff_Std$P) && any(is.finite(Coeff_Std$P))) {
      cli::cli_text("{.emph Standard errors of P:}")
      p_se <- Coeff_Std$P
      rownames(p_se) <- sprintf("To R%d", seq_len(k))
      colnames(p_se) <- sprintf("From R%d", seq_len(k))
      cli::cli_verbatim(utils::capture.output(print(round(p_se, 4))))
    }

    if (isTRUE(x@sizeModel$has_tvtp) && !is.null(Coeff$tvtp)) {
      cli::cli_h2("TVTP Logit Coefficients")
      for (nm in names(Coeff$tvtp)) {
        cli::cli_text("{.strong {nm}}")
        cli::cli_verbatim(utils::capture.output(print(round(Coeff$tvtp[[nm]], 4))))
      }
    }

    cli::cli_h2("Expected Regime Durations")
    dur_items <- vapply(seq_len(k), function(i) {
      sprintf("Regime %d: %.2f periods", i, stateDur[i])
    }, character(1))
    names(dur_items) <- rep("*", length(dur_items))
    cli::cli_bullets(dur_items)
  })

  cli::cat_line(lines)
  invisible(x)
}

S7::method(summary, MS_Model) <- function(object, ...) {
  ll <- stats::logLik(object)
  MS_Model_Summary(
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    k = object@k,
    nobs = object@sizeModel$nr,
    nParameter = object@nParameter,
    distrib = object@distrib,
    convergence = object@convergence,
    Coeff = object@Coeff,
    Coeff_Std = object@Coeff_Std,
    stateDur = object@stateDur
  )
}

S7::method(print, MS_Model_Summary) <- function(x, ...) {
  dur_str <- paste(sprintf("R%d = %.2f", seq_along(x@stateDur), x@stateDur), collapse = ", ")
  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Regression Summary")
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Optimization converged (code {.val {x@convergence}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {x@nobs}} | Regimes: {.val {x@k}} | Distribution: {.val {x@distrib}}",
      "*" = "Parameters: {.val {x@nParameter}} | Log-Likelihood: {.val {round(x@logLik, 4)}}",
      "*" = "AIC: {.val {round(x@AIC, 4)}} | BIC: {.val {round(x@BIC, 4)}}",
      "*" = "Expected regime durations: {dur_str} periods"
    ))
  })
  cli::cat_line(lines)
  invisible(x)
}

S7::method(dim, MS_Model) <- function(x) {
  c(nr = x@sizeModel$nr, nParameter = x@nParameter, k = x@k)
}

S7::method(coef, MS_Model) <- function(object, ...) {
  object@Coeff
}

S7::method(vcov, MS_Model) <- function(object, ...) {
  object@vcov
}

S7::method(fitted, MS_Model) <- function(object, type = c("filtered", "predicted", "smoothed"), ...) {
  type <- match.arg(type)
  if (type == "filtered") {
    return(as.numeric(object@condMean))
  }
  M <- ms_state_means(object)
  if (is.null(M)) {
    cli::cli_abort("Explanatory matrix {.field indep} is not stored on this {.cls MS_Model} object.")
  }
  W <- if (type == "smoothed") {
    object@smoothProb
  } else {
    if (is.null(object@predProb)) {
      cli::cli_abort("Predicted probabilities {.field predProb} are not stored on this {.cls MS_Model} object.")
    }
    object@predProb
  }
  as.numeric(rowSums(W * M))
}

S7::method(residuals, MS_Model) <- function(object, type = c("response", "predicted", "standardized"), ...) {
  type <- match.arg(type)
  if (is.null(object@dep)) {
    cli::cli_abort("Dependent variable {.field dep} is not stored on this {.cls MS_Model} object.")
  }
  y <- as.numeric(object@dep)
  if (type == "response") {
    return(y - as.numeric(object@condMean))
  }
  M <- ms_state_means(object)
  if (is.null(M) || is.null(object@predProb)) {
    cli::cli_abort("Predicted probabilities and regressors are required for `type = '{type}'`.")
  }
  var_vec <- regime_innovation_var(object@Coeff, object@distrib)
  pred_mom <- mixture_moments(object@predProb, M, var_vec)
  pred_resid <- y - as.numeric(pred_mom$mean)
  if (type == "predicted") {
    return(pred_resid)
  }
  pred_resid / pmax(as.numeric(pred_mom$std), 1e-12)
}

S7::method(logLik, MS_Model) <- function(object, ...) {
  val <- object@LL
  attr(val, "df") <- object@nParameter
  n_eff <- if (!is.null(object@dep)) sum(!is.na(object@dep)) else object@sizeModel$nr
  attr(val, "nobs") <- as.integer(n_eff)
  class(val) <- "logLik"
  val
}

S7::method(nobs, MS_Model) <- function(object, ...) {
  if (!is.null(object@dep)) {
    return(as.integer(sum(!is.na(object@dep))))
  }
  as.integer(object@sizeModel$nr)
}

S7::method(confint, MS_Model) <- function(object, parm, level = 0.95, ...) {
  tbl <- ms_param_table_uni(object)
  a <- (1 - level) / 2
  z <- stats::qnorm(1 - a)
  ci <- cbind(tbl$estimate - z * tbl$std.error, tbl$estimate + z * tbl$std.error)
  rownames(ci) <- tbl$term
  colnames(ci) <- sprintf("%.1f %%", 100 * c(a, 1 - a))
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

S7::method(predict, MS_Model) <- function(object, newdata = NULL, n_ahead = 1L, ...) {
  ms_forecast(object = object, newdata = newdata, n_ahead = n_ahead, ...)
}

S7::method(plot, MS_Model) <- function(x, ...) {
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))
  t_ax <- ms_time_axis(x)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(2, 2))

  graphics::matplot(
    x = t_ax,
    y = x@filtProb,
    xlab = "Time",
    ylab = "Filtered Probabilities",
    type = "l",
    lty = 1,
    col = col
  )
  graphics::title("Filtered Probabilities for each State")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  graphics::matplot(
    x = t_ax,
    y = x@smoothProb,
    xlab = "Time",
    ylab = "Smoothed Probabilities",
    type = "l",
    lty = 1,
    col = col
  )
  graphics::title("Smoothed Probabilities")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  graphics::plot(
    x = t_ax,
    y = as.numeric(x@condMean),
    xlab = "Time",
    ylab = "Fitted Conditional Mean",
    type = "l"
  )
  graphics::title("Fitted Conditional Mean")

  graphics::plot(
    x = t_ax,
    y = as.numeric(x@condStd),
    xlab = "Time",
    ylab = "Conditional Standard Deviation",
    type = "l"
  )
  graphics::title("Fitted Conditional Standard Deviation")

  invisible(x)
}

# ---- S7 methods for MS_Simul ----

#' Methods for `MS_Simul` Objects
#'
#' Standard S7 methods for printing, inspecting dimensions, and plotting
#' simulated [MS_Simul] objects.
#'
#' @param x An [MS_Simul] object.
#' @param ... Additional arguments (currently unused).
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `dim()` returns an integer vector `c(nr, ncol(indep))`.
#' - `autoplot()` returns a `ggplot2` object.
#'
#' @name MS_Simul-methods
NULL

S7::method(print, MS_Simul) <- function(x, ...) {
  nr <- x@nr
  S <- x@S
  n_S <- sum(S)
  n_nS <- length(S) - n_S
  nIndep <- ncol(x@indep)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)
  Coeff <- x@Coeff
  k <- x@k
  distrib <- x@distrib

  lines <- cli::cli_fmt({
    cli::cli_h1("Simulated Markov Switching Process ({.cls MS_Simul})")
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {k}} | Distribution: {.val {distrib}}",
      "*" = "Predictors: {.val {nIndep}} total ({.val {n_S}} switching, {.val {n_nS}} non-switching)"
    ))

    cli::cli_h2("True Non-Switching Parameters")
    if (n_nS == 0L) {
      cli::cli_alert_info("No non-switching parameters in this simulation.")
    } else {
      ns_items <- vapply(seq_len(n_nS), function(i) {
        sprintf("Column %d: %.4f", S_nS[i], Coeff$nS_param[i])
      }, character(1))
      names(ns_items) <- rep("*", length(ns_items))
      cli::cli_bullets(ns_items)
    }

    cli::cli_h2("True Switching Parameters")
    for (i in seq_len(k)) {
      items <- c("*" = sprintf("Sigma: %.4f", Coeff$sigma[i]))
      if (distrib == "t") {
        items <- c(items, "*" = sprintf("Degrees of freedom (v): %.4f", Coeff$v[i]))
      } else if (distrib == "GED") {
        items <- c(items, "*" = sprintf("GED shape (K): %.4f", Coeff$K[i]))
      }
      cli::cli_text("{.strong Regime {i}}")
      cli::cli_bullets(items)
    }

    for (i in seq_len(n_S)) {
      cli::cli_text("{.strong Column {S_S[i]}}")
      b_items <- vapply(seq_len(k), function(j) {
        sprintf("Regime %d: %.4f", j, Coeff$S_param[i, j])
      }, character(1))
      names(b_items) <- rep("*", length(b_items))
      cli::cli_bullets(b_items)
    }

    cli::cli_h2("Transition Probabilities Matrix")
    p_mat <- Coeff$P
    rownames(p_mat) <- sprintf("To R%d", seq_len(k))
    colnames(p_mat) <- sprintf("From R%d", seq_len(k))
    cli::cli_verbatim(utils::capture.output(print(round(p_mat, 4))))
  })

  cli::cat_line(lines)
  invisible(x)
}

S7::method(dim, MS_Simul) <- function(x) {
  c(nr = x@nr, nIndep = ncol(x@indep), k = x@k)
}

S7::method(plot, MS_Simul) <- function(x, ...) {
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(2, 1))

  graphics::plot(
    x@dep,
    xlab = "Time",
    ylab = "Simulated Time Series",
    type = "l"
  )
  graphics::title("Simulated Time Series")

  graphics::matplot(
    x@trueStates,
    xlab = "Time",
    ylab = "True States",
    type = "l",
    lty = 1,
    col = col
  )
  graphics::title("True States")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  invisible(x)
}

# ---- Optional ggplot2::autoplot S7 external generic ----

.ext_autoplot <- S7::new_external_generic("ggplot2", "autoplot", "object")

S7::method(.ext_autoplot, MS_Model) <- function(object, type = c("smooth", "filtered", "regimes"),
                                                regime = 1L, threshold = 0.5, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  type <- match.arg(type)
  t_ax <- ms_time_axis(object)
  nr <- object@sizeModel$nr
  k <- object@k

  if (type == "regimes") {
    if (is.null(object@dep)) {
      cli::cli_abort("Dependent series {.field dep} must be stored on {.cls MS_Model} for `type = 'regimes'`.")
    }
    regime <- as.integer(regime)
    if (regime < 1L || regime > k) {
      cli::cli_abort("`regime` must be between 1 and {k}.")
    }
    df_series <- data.frame(time = t_ax, value = as.numeric(object@dep))
    spans <- ms_regime_spans(t_ax, object@smoothProb[, regime], threshold = threshold)

    time <- value <- xmin <- xmax <- NULL
    p <- ggplot2::ggplot(df_series, ggplot2::aes(x = time, y = value))
    if (nrow(spans) > 0L) {
      p <- p + ggplot2::geom_rect(
        data = spans,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        inherit.aes = FALSE,
        fill = ms_state_colors(k)[regime],
        alpha = 0.22
      )
    }
    return(
      p +
        ggplot2::geom_line(linewidth = 0.5, na.rm = TRUE) +
        ggplot2::labs(
          title = sprintf("Series with Regime %d Shading (Smoothed P >= %.2f)", regime, threshold),
          x = "Time",
          y = "Value"
        ) +
        ggplot2::theme_minimal()
    )
  }

  probs <- if (type == "smooth") object@smoothProb else object@filtProb
  df <- data.frame(
    time = rep(t_ax, times = k),
    probability = as.numeric(probs),
    state = factor(rep(sprintf("State %d", seq_len(k)), each = nr))
  )

  time <- probability <- state <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = time, y = probability, colour = state)) +
    ggplot2::geom_line() +
    ggplot2::labs(
      title = if (type == "smooth") "Smoothed State Probabilities" else "Filtered State Probabilities",
      x = "Time",
      y = "Probability",
      colour = "Regime"
    ) +
    ggplot2::theme_minimal()
}

S7::method(.ext_autoplot, MS_Simul) <- function(object, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  state_idx <- apply(object@trueStates, 1, which.max)
  df <- data.frame(
    time = seq_len(object@nr),
    value = as.numeric(object@dep),
    state = factor(sprintf("State %d", state_idx))
  )

  time <- value <- state <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = time, y = value, colour = state)) +
    ggplot2::geom_line(ggplot2::aes(group = 1)) +
    ggplot2::labs(
      title = "Simulated Markov Switching Series",
      x = "Time",
      y = "Value",
      colour = "True Regime"
    ) +
    ggplot2::theme_minimal()
}

# ---- Optional generics::tidy / glance / augment S7 external generics ----

.ext_tidy <- S7::new_external_generic("generics", "tidy", "x")
.ext_glance <- S7::new_external_generic("generics", "glance", "x")
.ext_augment <- S7::new_external_generic("generics", "augment", "x")

S7::method(.ext_tidy, MS_Model) <- function(x, ...) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- x@k
  S_S <- x@sizeModel$S_S
  S_nS <- x@sizeModel$S_nS
  col_names <- if (!is.null(x@indep) && !is.null(colnames(x@indep))) colnames(x@indep) else NULL
  col_label <- function(idx) {
    if (!is.null(col_names) && nzchar(col_names[idx])) col_names[idx] else sprintf("x%d", idx)
  }

  terms_v <- character(0)
  regime_v <- character(0)
  est_v <- numeric(0)
  se_v <- numeric(0)

  if (length(S_nS) > 0L) {
    for (i in seq_along(S_nS)) {
      terms_v <- c(terms_v, col_label(S_nS[i]))
      regime_v <- c(regime_v, "All")
      est_v <- c(est_v, x@Coeff$indep_nS[i, 1L])
      se_v <- c(se_v, x@Coeff_Std$indep_nS[i, 1L])
    }
  }
  for (i in seq_along(S_S)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, col_label(S_S[i]))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, x@Coeff$indep_S[i, j])
      se_v <- c(se_v, x@Coeff_Std$indep_S[i, j])
    }
  }
  for (j in seq_len(k)) {
    terms_v <- c(terms_v, "sigma")
    regime_v <- c(regime_v, sprintf("Regime %d", j))
    est_v <- c(est_v, x@Coeff$sigma[1L, j])
    se_v <- c(se_v, x@Coeff_Std$sigma[1L, j])
  }
  if (x@distrib == "t") {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, "v")
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, x@Coeff$v[1L, j])
      se_v <- c(se_v, x@Coeff_Std$v[1L, j])
    }
  } else if (x@distrib == "GED") {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, "K")
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, x@Coeff$K[1L, j])
      se_v <- c(se_v, x@Coeff_Std$K[1L, j])
    }
  }

  stat_v <- ifelse(is.finite(se_v) & se_v > 0, est_v / se_v, NA_real_)
  pval_v <- ifelse(is.finite(stat_v), 2 * (1 - stats::pt(abs(stat_v), df_res)), NA_real_)

  data.frame(
    term = terms_v,
    regime = regime_v,
    estimate = est_v,
    std.error = se_v,
    statistic = stat_v,
    p.value = pval_v,
    stringsAsFactors = FALSE
  )
}

S7::method(.ext_glance, MS_Model) <- function(x, ...) {
  ll <- stats::logLik(x)
  data.frame(
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    nobs = x@sizeModel$nr,
    npar = x@nParameter,
    k = x@k,
    distrib = x@distrib,
    rcm = ms_rcm(x),
    convergence = x@convergence,
    stringsAsFactors = FALSE
  )
}

S7::method(.ext_augment, MS_Model) <- function(x, ...) {
  df <- data.frame(
    .time = ms_time_axis(x),
    .fitted = as.numeric(x@condMean),
    .cond_std = as.numeric(x@condStd),
    .state = apply(x@smoothProb, 1L, which.max)
  )
  if (!is.null(x@dep)) {
    df$.dep <- as.numeric(x@dep)
    df$.resid <- as.numeric(x@dep) - as.numeric(x@condMean)
    if (!is.null(x@predProb) && !is.null(x@indep)) {
      df$.fitted_pred <- stats::fitted(x, type = "predicted")
      df$.std_resid <- stats::residuals(x, type = "standardized")
    }
  }
  for (j in seq_len(x@k)) {
    df[[sprintf(".prob_smooth_%d", j)]] <- x@smoothProb[, j]
  }
  df
}

S7::method(.ext_tidy, MS_MV_Model) <- function(x, ...) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- x@k
  nEq <- x@nEq
  eq_names <- if (!is.null(x@sizeModel$eq_names)) x@sizeModel$eq_names else sprintf("Eq%d", seq_len(nEq))
  has_se <- length(x@Coeff_Std) > 0L

  eq_v <- character(0)
  terms_v <- character(0)
  regime_v <- character(0)
  est_v <- numeric(0)
  se_v <- numeric(0)

  for (eq in seq_len(nEq)) {
    S_eq <- x@sizeModel$S[[eq]]
    s_idx <- which(S_eq == 1)
    ns_idx <- which(S_eq == 0)
    cn <- colnames(x@indep[[eq]])
    clab <- function(idx) if (!is.null(cn) && nzchar(cn[idx])) cn[idx] else sprintf("x%d", idx)

    if (length(ns_idx) > 0L) {
      for (i in seq_along(ns_idx)) {
        eq_v <- c(eq_v, eq_names[eq])
        terms_v <- c(terms_v, clab(ns_idx[i]))
        regime_v <- c(regime_v, "All")
        est_v <- c(est_v, x@Coeff$indep_nS[[eq]][i, 1L])
        se_v <- c(se_v, if (has_se) x@Coeff_Std$indep_nS[[eq]][i, 1L] else NA_real_)
      }
    }
    if (length(s_idx) > 0L) {
      for (i in seq_along(s_idx)) {
        for (j in seq_len(k)) {
          eq_v <- c(eq_v, eq_names[eq])
          terms_v <- c(terms_v, clab(s_idx[i]))
          regime_v <- c(regime_v, sprintf("Regime %d", j))
          est_v <- c(est_v, x@Coeff$indep_S[[eq]][i, j])
          se_v <- c(se_v, if (has_se) x@Coeff_Std$indep_S[[eq]][i, j] else NA_real_)
        }
      }
    }
  }

  stat_v <- ifelse(is.finite(se_v) & se_v > 0, est_v / se_v, NA_real_)
  pval_v <- ifelse(is.finite(stat_v), 2 * (1 - stats::pt(abs(stat_v), df_res)), NA_real_)

  data.frame(
    equation = eq_v,
    term = terms_v,
    regime = regime_v,
    estimate = est_v,
    std.error = se_v,
    statistic = stat_v,
    p.value = pval_v,
    stringsAsFactors = FALSE
  )
}

S7::method(.ext_glance, MS_MV_Model) <- function(x, ...) {
  ll <- stats::logLik(x)
  data.frame(
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    nobs = x@sizeModel$nr,
    nEq = x@nEq,
    npar = x@nParameter,
    k = x@k,
    diag_cov = x@diag_cov,
    rcm = ms_rcm(x),
    convergence = x@convergence,
    stringsAsFactors = FALSE
  )
}

S7::method(.ext_augment, MS_MV_Model) <- function(x, ...) {
  nr <- x@sizeModel$nr
  df <- data.frame(
    .time = seq_len(nr),
    .state = apply(x@smoothProb, 1L, which.max)
  )
  for (j in seq_len(x@k)) {
    df[[sprintf(".prob_smooth_%d", j)]] <- x@smoothProb[, j]
  }
  df
}

# ---- S7 methods for MS_MV_Model & MS_MV_Simul ----

#' Methods for `MS_MV_Model` and `MS_MV_Simul` Objects
#'
#' Standard S7 methods for multivariate Markov switching models and simulations.
#'
#' @param x,object An [MS_MV_Model] or [MS_MV_Simul] object.
#' @param newdata Optional list of matrices (or single matrix) of new explanatory
#'   variables. May be omitted for MS-VAR models fitted with [ms_var_fit()].
#' @param n_ahead Integer forecast horizon (default `1L`).
#' @param type For `fitted()`: `"filtered"`, `"predicted"`, or `"smoothed"`.
#'   For `residuals()`: `"response"`, `"predicted"`, or `"standardized"`.
#'   For `autoplot()`: `"smooth"` or `"filtered"`.
#' @param ... Additional arguments passed to underlying methods.
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `summary()` returns an [MS_Model_Summary] object.
#' - `coef()` returns a named numeric vector of estimated parameters.
#' - `vcov()` returns the variance-covariance matrix of estimated parameters.
#' - `confint()` returns a numeric matrix with lower and upper confidence limits.
#' - `logLik()` returns an object of class `"logLik"`.
#' - `AIC()`, `BIC()`, and `nobs()` return numeric/integer scalars.
#' - `fitted()` and `residuals()` return numeric matrices (`nr x nEq`).
#' - `predict()` returns the forecast list from [ms_forecast_mv()].
#' - `autoplot()` returns a `ggplot2` object.
#' - `tidy()`, `glance()`, and `augment()` return data frames.
#'
#' @name MS_MV-methods
NULL

S7::method(print, MS_MV_Model) <- function(x, ...) {
  ll <- stats::logLik(x)
  rcm_val <- ms_rcm(x)
  cov_label <- if (isTRUE(x@diag_cov)) "Diagonal" else "Full"
  title_str <- if (isTRUE(x@sizeModel$is_var)) {
    sprintf("Markov Switching VAR(%d) Model", x@sizeModel$n_lag)
  } else {
    "Multivariate Markov Switching Regression Model"
  }
  eq_names <- if (!is.null(x@sizeModel$eq_names)) x@sizeModel$eq_names else sprintf("Equation %d", seq_len(x@nEq))
  has_se <- length(x@Coeff_Std) > 0L
  df_res <- max(1, x@sizeModel$nr - x@nParameter)

  fmt_est <- function(val, se) {
    if (is.finite(se) && se > 0) {
      pval <- 2 * (1 - stats::pt(abs(val / se), df_res))
      sprintf("%8.4f  (SE = %.4f, p = %.3f)", val, se, pval)
    } else {
      sprintf("%8.4f  (SE = NA)", val)
    }
  }

  lines <- cli::cli_fmt({
    cli::cli_h1("{title_str} ({.cls MS_MV_Model})")
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Optimization converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {x@sizeModel$nr}} | Equations: {.val {x@nEq}} | Regimes: {.val {x@k}} | Covariance: {.val {cov_label}}",
      "*" = "Parameters: {.val {x@nParameter}} | Log-Likelihood: {.val {round(as.numeric(ll), 4)}} | AIC: {.val {round(stats::AIC(ll), 4)}} | BIC: {.val {round(stats::BIC(ll), 4)}} | RCM: {.val {round(rcm_val, 2)}}"
    ))

    cli::cli_h2("Regression Coefficients")
    for (eq in seq_len(x@nEq)) {
      cli::cli_text("{.strong {eq_names[eq]}}")
      S_eq <- x@sizeModel$S[[eq]]
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      cn <- colnames(x@indep[[eq]])
      clab <- function(idx) if (!is.null(cn) && nzchar(cn[idx])) cn[idx] else sprintf("Column %d", idx)

      if (length(ns_idx) > 0L) {
        ns_items <- vapply(seq_along(ns_idx), function(i) {
          se_val <- if (has_se) x@Coeff_Std$indep_nS[[eq]][i, 1L] else NA_real_
          sprintf("%s (non-switching): %s", clab(ns_idx[i]), fmt_est(x@Coeff$indep_nS[[eq]][i, 1L], se_val))
        }, character(1))
        names(ns_items) <- rep("*", length(ns_items))
        cli::cli_bullets(ns_items)
      }
      if (length(s_idx) > 0L) {
        for (i in seq_along(s_idx)) {
          b_items <- vapply(seq_len(x@k), function(j) {
            se_val <- if (has_se) x@Coeff_Std$indep_S[[eq]][i, j] else NA_real_
            sprintf("%s [R%d]: %s", clab(s_idx[i]), j, fmt_est(x@Coeff$indep_S[[eq]][i, j], se_val))
          }, character(1))
          names(b_items) <- rep("*", length(b_items))
          cli::cli_bullets(b_items)
        }
      }
    }

    cli::cli_h2("Regime Covariance Matrices")
    for (j in seq_len(x@k)) {
      cli::cli_text("{.strong Regime {j}}")
      cli::cli_verbatim(utils::capture.output(print(round(x@Coeff$covMat[[j]], 5))))
    }

    cli::cli_h2("Transition Probabilities Matrix")
    p_mat <- x@Coeff$P
    rownames(p_mat) <- sprintf("To R%d", seq_len(x@k))
    colnames(p_mat) <- sprintf("From R%d", seq_len(x@k))
    cli::cli_verbatim(utils::capture.output(print(round(p_mat, 4))))

    if (has_se && !is.null(x@Coeff_Std$P) && any(is.finite(x@Coeff_Std$P))) {
      cli::cli_text("{.emph Standard errors of P:}")
      p_se <- x@Coeff_Std$P
      rownames(p_se) <- sprintf("To R%d", seq_len(x@k))
      colnames(p_se) <- sprintf("From R%d", seq_len(x@k))
      cli::cli_verbatim(utils::capture.output(print(round(p_se, 4))))
    }

    cli::cli_h2("Expected Regime Durations")
    dur_items <- vapply(seq_len(x@k), function(i) {
      sprintf("Regime %d: %.2f periods", i, x@stateDur[i])
    }, character(1))
    names(dur_items) <- rep("*", length(dur_items))
    cli::cli_bullets(dur_items)
  })
  cli::cat_line(lines)
  invisible(x)
}

S7::method(summary, MS_MV_Model) <- function(object, ...) {
  ll <- stats::logLik(object)
  MS_Model_Summary(
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    k = object@k,
    nobs = object@sizeModel$nr,
    nParameter = object@nParameter,
    distrib = "MVNormal",
    convergence = object@convergence,
    Coeff = object@Coeff,
    Coeff_Std = object@Coeff_Std,
    stateDur = object@stateDur
  )
}

S7::method(dim, MS_MV_Model) <- function(x) {
  c(nr = x@sizeModel$nr, nEq = x@nEq, nParameter = x@nParameter, k = x@k)
}

S7::method(coef, MS_MV_Model) <- function(object, ...) {
  object@Coeff
}

S7::method(vcov, MS_MV_Model) <- function(object, ...) {
  object@vcov
}

S7::method(fitted, MS_MV_Model) <- function(object, type = c("filtered", "predicted", "smoothed"), ...) {
  type <- match.arg(type)
  if (type == "filtered") {
    return(object@condMean)
  }
  cond_means <- ms_mv_state_means(object)
  W <- if (type == "smoothed") {
    object@smoothProb
  } else {
    if (is.null(object@predProb)) {
      cli::cli_abort("Predicted probabilities {.field predProb} are not stored on this {.cls MS_MV_Model} object.")
    }
    object@predProb
  }
  mv_mixture_moments(W, cond_means, object@Coeff$covMat, object@nEq)$mean
}

S7::method(residuals, MS_MV_Model) <- function(object, type = c("response", "predicted", "standardized"), ...) {
  type <- match.arg(type)
  if (type == "response") {
    return(object@dep - object@condMean)
  }
  if (is.null(object@predProb)) {
    cli::cli_abort("Predicted probabilities {.field predProb} are required for `type = '{type}'`.")
  }
  cond_means <- ms_mv_state_means(object)
  pred_mom <- mv_mixture_moments(object@predProb, cond_means, object@Coeff$covMat, object@nEq)
  pred_resid <- object@dep - pred_mom$mean
  if (type == "predicted") {
    return(pred_resid)
  }
  pred_resid / pmax(pred_mom$std, 1e-12)
}

S7::method(logLik, MS_MV_Model) <- function(object, ...) {
  val <- object@LL
  attr(val, "df") <- object@nParameter
  attr(val, "nobs") <- as.integer(object@sizeModel$nr)
  class(val) <- "logLik"
  val
}

S7::method(nobs, MS_MV_Model) <- function(object, ...) {
  as.integer(object@sizeModel$nr)
}

S7::method(confint, MS_MV_Model) <- function(object, parm, level = 0.95, ...) {
  tbl <- ms_param_table_mv(object)
  a <- (1 - level) / 2
  z <- stats::qnorm(1 - a)
  ci <- cbind(tbl$estimate - z * tbl$std.error, tbl$estimate + z * tbl$std.error)
  rownames(ci) <- tbl$term
  colnames(ci) <- sprintf("%.1f %%", 100 * c(a, 1 - a))
  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }
  ci
}

S7::method(predict, MS_MV_Model) <- function(object, newdata = NULL, n_ahead = 1L, ...) {
  ms_forecast_mv(object = object, newdata = newdata, n_ahead = n_ahead, ...)
}

S7::method(plot, MS_MV_Model) <- function(x, ...) {
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))
  t_ax <- ms_time_axis(x)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(2, 1))

  graphics::matplot(x = t_ax, y = x@filtProb, xlab = "Time", ylab = "Filtered Probabilities",
                    type = "l", lty = 1, col = col)
  graphics::title("Filtered Probabilities")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  graphics::matplot(x = t_ax, y = x@smoothProb, xlab = "Time", ylab = "Smoothed Probabilities",
                    type = "l", lty = 1, col = col)
  graphics::title("Smoothed Probabilities")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  invisible(x)
}

S7::method(.ext_autoplot, MS_MV_Model) <- function(object, type = c("smooth", "filtered", "regimes"),
                                                   regime = 1L, threshold = 0.5, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  type <- match.arg(type)
  t_ax <- ms_time_axis(object)
  nr <- object@sizeModel$nr
  k <- object@k

  if (type == "regimes") {
    regime <- as.integer(regime)
    if (regime < 1L || regime > k) {
      cli::cli_abort("`regime` must be between 1 and {k}.")
    }
    eq_names <- if (!is.null(object@sizeModel$eq_names)) object@sizeModel$eq_names else sprintf("Eq%d", seq_len(object@nEq))
    df_s <- data.frame(
      time = rep(t_ax, times = object@nEq),
      value = as.numeric(object@dep),
      series = factor(rep(eq_names, each = nr), levels = eq_names)
    )
    spans <- ms_regime_spans(t_ax, object@smoothProb[, regime], threshold = threshold)
    time <- value <- xmin <- xmax <- NULL
    p <- ggplot2::ggplot(df_s, ggplot2::aes(x = time, y = value))
    if (nrow(spans) > 0L) {
      p <- p + ggplot2::geom_rect(
        data = spans,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        inherit.aes = FALSE,
        fill = ms_state_colors(k)[regime],
        alpha = 0.22
      )
    }
    return(
      p +
        ggplot2::geom_line(linewidth = 0.5) +
        ggplot2::facet_wrap(~ series, scales = "free_y", ncol = 1L) +
        ggplot2::labs(
          title = sprintf("Multivariate Series with Regime %d Shading (Smoothed P >= %.2f)", regime, threshold),
          x = "Time", y = "Value"
        ) +
        ggplot2::theme_minimal()
    )
  }

  probs <- if (type == "smooth") object@smoothProb else object@filtProb
  df <- data.frame(
    time = rep(t_ax, times = k),
    probability = as.numeric(probs),
    state = factor(rep(sprintf("State %d", seq_len(k)), each = nr))
  )
  time <- probability <- state <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = time, y = probability, colour = state)) +
    ggplot2::geom_line() +
    ggplot2::labs(
      title = if (type == "smooth") "Smoothed State Probabilities" else "Filtered State Probabilities",
      x = "Time", y = "Probability", colour = "Regime"
    ) +
    ggplot2::theme_minimal()
}

S7::method(print, MS_MV_Simul) <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Simulated Multivariate Markov Switching Process ({.cls MS_MV_Simul})")
    cli::cli_bullets(c(
      "*" = "Observations: {.val {x@nr}} | Equations: {.val {x@nEq}} | Regimes: {.val {x@k}}"
    ))
    cli::cli_h2("Transition Probabilities Matrix")
    p_mat <- x@Coeff$P
    rownames(p_mat) <- sprintf("To R%d", seq_len(x@k))
    colnames(p_mat) <- sprintf("From R%d", seq_len(x@k))
    cli::cli_verbatim(utils::capture.output(print(round(p_mat, 4))))
  })
  cli::cat_line(lines)
  invisible(x)
}

S7::method(dim, MS_MV_Simul) <- function(x) {
  c(nr = x@nr, nEq = x@nEq, k = x@k)
}

S7::method(plot, MS_MV_Simul) <- function(x, ...) {
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(2, 1))
  graphics::matplot(x@dep, xlab = "Time", ylab = "Simulated Series", type = "l", lty = 1)
  graphics::title("Simulated Multivariate Series")
  graphics::matplot(x@trueStates, xlab = "Time", ylab = "True States", type = "l", lty = 1, col = col)
  graphics::title("True States")
  graphics::legend("topright", state_labels, col = col, lty = 1)
  invisible(x)
}
