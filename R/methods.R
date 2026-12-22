# Internal helper for selecting distinct state colors
ms_state_colors <- function(k) {
  base_colors <- c("#D55E00", "#0072B2", "#009E73", "#000000")
  if (k <= length(base_colors)) {
    return(base_colors[seq_len(k)])
  }
  extra <- setdiff(grDevices::colors(), c("red", "blue", "green", "black", "white"))
  c(base_colors, extra[seq_len(k - length(base_colors))])
}

# ---- S7 methods for MS_Model ----

#' Methods for `MS_Model` Objects
#'
#' Standard S7 methods for printing, summarizing, extracting model quantities,
#' predicting, and plotting fitted [MS_Model] objects.
#'
#' @param x,object An [MS_Model] object.
#' @param newdata Matrix or data frame of new explanatory variables for `predict()`.
#' @param n_ahead Integer number of forecast steps ahead (default `1L`).
#' @param ... Additional arguments (currently unused).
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

  fmt_est <- function(val, se) {
    if (is.finite(se) && se > 0) {
      pval <- 2 * (1 - stats::pt(abs(val / se), df_res))
      sprintf("%8.4f  (SE = %.4f, p = %.3f)", val, se, pval)
    } else {
      sprintf("%8.4f  (SE = NA)", val)
    }
  }

  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Regression Model ({.cls MS_Model})")
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Optimization converged (code {.val {x@convergence}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {k}} | Distribution: {.val {distrib}} | Parameters: {.val {x@nParameter}}",
      "*" = "Log-Likelihood: {.val {round(as.numeric(ll), 4)}} | AIC: {.val {round(stats::AIC(ll), 4)}} | BIC: {.val {round(stats::BIC(ll), 4)}}"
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
      items <- c("*" = sprintf("Sigma: %s", fmt_est(Coeff$sigma[i], Coeff_Std$sigma[i])))
      if (distrib == "t") {
        items <- c(items, "*" = sprintf("Degrees of freedom (v): %s", fmt_est(Coeff$v[i], Coeff_Std$v[i])))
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

    cli::cli_h2("Transition Probabilities Matrix")
    p_mat <- Coeff$P
    rownames(p_mat) <- sprintf("To R%d", seq_len(k))
    colnames(p_mat) <- sprintf("From R%d", seq_len(k))
    cli::cli_verbatim(utils::capture.output(print(round(p_mat, 4))))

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
  nr <- x@sizeModel$nr
  nParameter <- x@nParameter
  n_S <- x@sizeModel$n_S
  n_nS <- x@sizeModel$n_nS
  k <- x@k
  distrib <- x@distrib

  lines <- cli::cli_fmt({
    cli::cli_h2("Markov Switching Model Dimensions")
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}}",
      "*" = "Parameters: {.val {nParameter}}",
      "*" = "Regimes: {.val {k}}",
      "*" = "Distribution: {.val {distrib}}",
      "*" = "Predictors: {.val {n_S + n_nS}} total ({.val {n_S}} switching, {.val {n_nS}} non-switching)"
    ))
  })
  cli::cat_line(lines)

  invisible(c(nr = nr, nParameter = nParameter, k = k))
}

S7::method(coef, MS_Model) <- function(object, ...) {
  object@Coeff
}

S7::method(vcov, MS_Model) <- function(object, ...) {
  object@vcov
}

S7::method(fitted, MS_Model) <- function(object, ...) {
  as.numeric(object@condMean)
}

S7::method(residuals, MS_Model) <- function(object, ...) {
  if (is.null(object@dep)) {
    cli::cli_abort("Dependent variable {.field dep} is not stored on this {.cls MS_Model} object.")
  }
  as.numeric(object@dep) - as.numeric(object@condMean)
}

S7::method(logLik, MS_Model) <- function(object, ...) {
  val <- object@LL
  attr(val, "df") <- object@nParameter
  attr(val, "nobs") <- object@sizeModel$nr
  class(val) <- "logLik"
  val
}

S7::method(predict, MS_Model) <- function(object, newdata, n_ahead = 1L, ...) {
  ms_forecast(object = object, newdata = newdata, n_ahead = n_ahead)
}

S7::method(plot, MS_Model) <- function(x, ...) {
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(2, 2))

  graphics::matplot(
    x@filtProb,
    xlab = "Time",
    ylab = "Filtered Probabilities",
    type = "l",
    lty = 1,
    col = col
  )
  graphics::title("Filtered Probabilities for each State")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  graphics::matplot(
    x@smoothProb,
    xlab = "Time",
    ylab = "Smoothed Probabilities",
    type = "l",
    lty = 1,
    col = col
  )
  graphics::title("Smoothed Probabilities")
  graphics::legend("topright", state_labels, col = col, lty = 1)

  graphics::plot(
    x@condMean,
    xlab = "Time",
    ylab = "Fitted Conditional Mean",
    type = "l"
  )
  graphics::title("Fitted Conditional Mean")

  graphics::plot(
    x@condStd,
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

autoplot <- S7::new_external_generic("ggplot2", "autoplot", "object")

S7::method(autoplot, MS_Model) <- function(object, type = c("smooth", "filtered"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  type <- match.arg(type)
  probs <- if (type == "smooth") object@smoothProb else object@filtProb
  nr <- nrow(probs)
  k <- ncol(probs)

  df <- data.frame(
    time = rep(seq_len(nr), times = k),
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

S7::method(autoplot, MS_Simul) <- function(object, ...) {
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
