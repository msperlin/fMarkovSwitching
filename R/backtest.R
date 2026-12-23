# Rolling and Expanding-Window Out-of-Sample Backtesting for Markov Switching Models
# Includes Kupiec (1995) POF, Christoffersen (1998) Independence & Conditional Coverage
# VaR tests, and Diebold-Mariano (1995) / Amisano-Giacomini (2007) tests vs. k = 1 benchmark.

kupiec_pof_test <- function(hits, alpha) {
  n <- length(hits)
  x <- sum(hits)
  p_hat <- x / n
  if (x == 0L) {
    ll_unr <- n * log(1 - 1e-12)
    ll_res <- n * log(1 - alpha)
  } else if (x == n) {
    ll_unr <- n * log(1 - 1e-12)
    ll_res <- n * log(alpha)
  } else {
    ll_unr <- x * log(p_hat) + (n - x) * log(1 - p_hat)
    ll_res <- x * log(alpha) + (n - x) * log(1 - alpha)
  }
  lr <- max(0, 2 * (ll_unr - ll_res))
  pval <- stats::pchisq(lr, df = 1, lower.tail = FALSE)
  list(lr = lr, p_value = pval, n_violations = as.integer(x), rate = p_hat)
}

christoffersen_ind_test <- function(hits) {
  n <- length(hits)
  if (n < 3L) {
    return(list(lr = NA_real_, p_value = NA_real_))
  }
  h0 <- hits[-n]
  h1 <- hits[-1L]
  n00 <- sum(h0 == 0L & h1 == 0L)
  n01 <- sum(h0 == 0L & h1 == 1L)
  n10 <- sum(h0 == 1L & h1 == 0L)
  n11 <- sum(h0 == 1L & h1 == 1L)

  pi01 <- if ((n00 + n01) > 0L) n01 / (n00 + n01) else 0
  pi11 <- if ((n10 + n11) > 0L) n11 / (n10 + n11) else 0
  pi_all <- (n01 + n11) / (n00 + n01 + n10 + n11)

  safe_ll <- function(k_succ, k_fail, p) {
    val <- 0
    if (k_succ > 0L) val <- val + k_succ * log(max(p, 1e-12))
    if (k_fail > 0L) val <- val + k_fail * log(max(1 - p, 1e-12))
    val
  }

  ll_unr <- safe_ll(n01, n00, pi01) + safe_ll(n11, n10, pi11)
  ll_res <- safe_ll(n01 + n11, n00 + n10, pi_all)
  lr <- max(0, 2 * (ll_unr - ll_res))
  pval <- stats::pchisq(lr, df = 1, lower.tail = FALSE)
  list(lr = lr, p_value = pval)
}

# Diebold-Mariano / Amisano-Giacomini two-sided z-test on loss/score differential d_t
dm_ag_test <- function(d) {
  d <- d[is.finite(d)]
  n <- length(d)
  if (n < 5L) {
    return(list(stat = NA_real_, p_value = NA_real_, mean_diff = mean(d)))
  }
  m <- mean(d)
  v <- stats::var(d)
  if (!is.finite(v) || v <= 1e-16) {
    return(list(stat = 0, p_value = 1, mean_diff = m))
  }
  stat <- m / sqrt(v / n)
  pval <- 2 * stats::pnorm(abs(stat), lower.tail = FALSE)
  list(stat = stat, p_value = pval, mean_diff = m)
}

#' Rolling or Expanding-Window Out-of-Sample Backtesting
#'
#' Performs a recursive expanding-window or fixed-length rolling-window
#' out-of-sample evaluation of a univariate Markov switching regression model.
#' Re-estimates parameters every `refit_every` observations and updates state
#' probabilities in real time via [ms_filter()] between refits. Computes
#' 1-step-ahead point forecasts, Value-at-Risk (VaR), Expected Shortfall (ES),
#' predictive log scores, Kupiec (1995) and Christoffersen (1998) VaR backtests,
#' and optional Diebold-Mariano (1995) / Amisano-Giacomini (2007) comparisons
#' against a single-regime (`k = 1`) Normal benchmark.
#'
#' @param formula A two-sided model formula (see [ms_fit()]).
#' @param data A data frame containing the variables in `formula`.
#' @param switching Optional switching specification passed to [ms_fit()].
#' @param tvtp Optional TVTP formula passed to [ms_fit()].
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution passed to [ms_fit()].
#' @param window_type Character: `"expanding"` (default) or `"rolling"`.
#' @param init_window Positive integer initial estimation window length. Defaults
#'   to `floor(0.6 * nrow(data))`.
#' @param refit_every Positive integer specifying how often (in observations) to
#'   re-estimate the model parameters (default `1L`). Values `> 1` accelerate
#'   long backtests by freezing parameters between refits and updating state
#'   probabilities via [ms_filter()].
#' @param var_level Lower-tail probability in `(0, 0.5)` for VaR and Expected
#'   Shortfall (default `0.05`).
#' @param benchmark Logical; if `TRUE` (default), also evaluate a single-regime
#'   (`k = 1`) Gaussian linear benchmark over the exact same window and run
#'   Diebold-Mariano and Amisano-Giacomini tests.
#' @param optimizer Optimization algorithm passed to [ms_fit()] (default `"BFGS"`).
#' @param n_starts Integer number of starting points per refit (default `1L`).
#' @param progress Logical; display a `cli` progress bar? Default `FALSE`.
#' @param ... Additional arguments passed to [ms_fit()].
#'
#' @return An S3 list of class `"ms_backtest"` containing `forecasts` (data frame),
#'   `metrics` (list), `var_tests` (list), `comparison` (list or `NULL`),
#'   `window_type`, `init_window`, `refit_every`, `var_level`, `k`, and `dist`.
#' @export
#' @examples
#' data(sp500_monthly)
#' df <- sp500_monthly[1:120, ]
#' bt <- ms_backtest(
#'   ret ~ 1,
#'   data = df,
#'   k = 2,
#'   init_window = 90,
#'   refit_every = 15,
#'   var_level = 0.05
#' )
#' print(bt)
ms_backtest <- function(formula, data, switching = NULL, tvtp = NULL,
                        k = 2L, dist = "Normal",
                        window_type = c("expanding", "rolling"),
                        init_window = NULL,
                        refit_every = 1L,
                        var_level = 0.05,
                        benchmark = TRUE,
                        optimizer = "BFGS",
                        n_starts = 1L,
                        progress = FALSE,
                        ...) {
  window_type <- match.arg(window_type)
  if (!inherits(formula, "formula")) cli::cli_abort("`formula` must be a formula.")
  if (!is.data.frame(data)) cli::cli_abort("`data` must be a data.frame.")
  if (!is.numeric(var_level) || length(var_level) != 1L || var_level <= 0 || var_level >= 0.5) {
    cli::cli_abort("`var_level` must be in `(0, 0.5)`.")
  }
  refit_every <- as.integer(refit_every)
  if (is.na(refit_every) || refit_every < 1L) {
    cli::cli_abort("`refit_every` must be a positive integer >= 1.")
  }

  nr <- nrow(data)
  if (is.null(init_window)) {
    init_window <- as.integer(floor(0.6 * nr))
  } else {
    init_window <- as.integer(init_window)
  }
  if (init_window < 20L || init_window >= nr) {
    cli::cli_abort("`init_window` ({init_window}) must be between 20 and `nrow(data) - 1` ({nr - 1L}).")
  }

  oos_idx <- seq.int(init_window + 1L, nr)
  n_oos <- length(oos_idx)

  mf_all <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  y_all <- as.numeric(stats::model.response(mf_all))
  X_all <- stats::model.matrix(formula, data = mf_all)
  Z_all <- if (!is.null(tvtp)) stats::model.matrix(tvtp, data = data) else NULL

  time_all <- extract_time_index(data = data, nr = nr)
  time_oos <- if (!is.null(time_all)) time_all[oos_idx] else oos_idx

  pred_mean <- rep(NA_real_, n_oos)
  pred_sd <- rep(NA_real_, n_oos)
  var_vec <- rep(NA_real_, n_oos)
  es_vec <- rep(NA_real_, n_oos)
  log_score <- rep(NA_real_, n_oos)
  actual <- y_all[oos_idx]

  bench_mean <- if (isTRUE(benchmark)) rep(NA_real_, n_oos) else NULL
  bench_sd <- if (isTRUE(benchmark)) rep(NA_real_, n_oos) else NULL
  bench_var <- if (isTRUE(benchmark)) rep(NA_real_, n_oos) else NULL
  bench_ls <- if (isTRUE(benchmark)) rep(NA_real_, n_oos) else NULL

  pb_id <- NULL
  if (isTRUE(progress)) {
    pb_id <- cli::cli_progress_bar("Running out-of-sample backtest", total = n_oos)
    on.exit(cli::cli_progress_done(id = pb_id), add = TRUE)
  }

  current_fit <- NULL
  last_refit_pos <- 0L

  for (i in seq_len(n_oos)) {
    t_now <- oos_idx[i]
    train_end <- t_now - 1L
    train_start <- if (window_type == "expanding") 1L else (train_end - init_window + 1L)
    train_idx <- seq.int(train_start, train_end)
    df_train <- data[train_idx, , drop = FALSE]

    need_refit <- is.null(current_fit) || ((i - 1L) %% refit_every == 0L)
    if (need_refit) {
      fit_try <- tryCatch(
        ms_fit(
          formula = formula, data = df_train, switching = switching, tvtp = tvtp,
          k = k, dist = dist, optimizer = optimizer, n_starts = n_starts, ...
        ),
        error = function(e) NULL
      )
      if (!is.null(fit_try)) {
        current_fit <- fit_try
        last_refit_pos <- train_end
      }
    }

    if (!is.null(current_fit)) {
      # Determine state probability vector at train_end
      if (train_end > last_refit_pos) {
        upd_idx <- seq.int(last_refit_pos + 1L, train_end)
        z_upd <- if (!is.null(Z_all)) Z_all[upd_idx, , drop = FALSE] else NULL
        flt_upd <- ms_filter(
          current_fit,
          newdata = X_all[upd_idx, , drop = FALSE],
          dep = y_all[upd_idx],
          tvtp_newdata = z_upd,
          init_prob = "last"
        )
        p_prev <- flt_upd$filtProb[nrow(flt_upd$filtProb), ]
      } else {
        p_prev <- current_fit@filtProb[nrow(current_fit@filtProb), ]
      }

      x_next <- X_all[t_now, , drop = FALSE]
      z_next <- if (!is.null(Z_all)) Z_all[t_now, , drop = FALSE] else NULL

      fc <- ms_forecast(
        current_fit,
        newdata = x_next,
        n_ahead = 1L,
        tvtp_newdata = z_next,
        init_prob = p_prev,
        var_level = var_level
      )
      pred_mean[i] <- fc$condMean[1L, 1L]
      pred_sd[i] <- fc$condStd[1L, 1L]
      var_vec[i] <- fc$VaR[1L, 1L]
      es_vec[i] <- fc$ES[1L, 1L]

      if (is.finite(actual[i])) {
        # 1-step-ahead predictive log density at y[t_now]
        flt_1 <- ms_filter(
          current_fit,
          newdata = x_next,
          dep = actual[i],
          tvtp_newdata = z_next,
          init_prob = as.numeric(fc$stateProb[1L, ])
        )
        log_score[i] <- flt_1$log_ft[1L]
      }
    }

    if (isTRUE(benchmark)) {
      y_tr <- y_all[train_idx]
      X_tr <- X_all[train_idx, , drop = FALSE]
      ok_tr <- is.finite(y_tr)
      ols <- stats::lm.fit(X_tr[ok_tr, , drop = FALSE], y_tr[ok_tr])
      beta_ols <- ols$coefficients
      beta_ols[is.na(beta_ols)] <- 0
      sig_ols <- sqrt(mean(ols$residuals^2))
      mu_b <- as.numeric(X_all[t_now, , drop = FALSE] %*% beta_ols)
      bench_mean[i] <- mu_b
      bench_sd[i] <- sig_ols
      bench_var[i] <- mu_b + stats::qnorm(var_level) * sig_ols
      if (is.finite(actual[i])) {
        bench_ls[i] <- stats::dnorm(actual[i], mean = mu_b, sd = sig_ols, log = TRUE)
      }
    }

    if (!is.null(pb_id)) cli::cli_progress_update(id = pb_id)
  }

  ok <- is.finite(actual) & is.finite(pred_mean) & is.finite(var_vec)
  violations <- as.integer(actual < var_vec)
  hits_ok <- violations[ok]

  kup <- kupiec_pof_test(hits_ok, var_level)
  chr <- christoffersen_ind_test(hits_ok)
  cc_lr <- if (is.finite(kup$lr) && is.finite(chr$lr)) kup$lr + chr$lr else NA_real_
  cc_p <- if (is.finite(cc_lr)) stats::pchisq(cc_lr, df = 2, lower.tail = FALSE) else NA_real_

  var_tests <- list(
    kupiec_lr = kup$lr,
    kupiec_p = kup$p_value,
    christoffersen_ind_lr = chr$lr,
    christoffersen_ind_p = chr$p_value,
    christoffersen_cc_lr = cc_lr,
    christoffersen_cc_p = cc_p,
    n_violations = kup$n_violations,
    violation_rate = kup$rate,
    expected_rate = var_level,
    n_oos = sum(ok)
  )

  err_ms <- actual[ok] - pred_mean[ok]
  metrics <- list(
    rmse = sqrt(mean(err_ms^2)),
    mae = mean(abs(err_ms)),
    mean_log_score = mean(log_score[ok], na.rm = TRUE),
    violation_rate = kup$rate,
    expected_rate = var_level
  )

  fc_df <- data.frame(
    time = time_oos,
    actual = actual,
    pred_mean = pred_mean,
    pred_sd = pred_sd,
    VaR = var_vec,
    ES = es_vec,
    violation = violations,
    log_score = log_score,
    stringsAsFactors = FALSE
  )

  comparison <- NULL
  if (isTRUE(benchmark)) {
    fc_df$bench_mean <- bench_mean
    fc_df$bench_sd <- bench_sd
    fc_df$bench_VaR <- bench_var
    fc_df$bench_log_score <- bench_ls

    err_b <- actual[ok] - bench_mean[ok]
    metrics$bench_rmse <- sqrt(mean(err_b^2))
    metrics$bench_mae <- mean(abs(err_b))
    metrics$bench_mean_log_score <- mean(bench_ls[ok], na.rm = TRUE)

    # Diebold-Mariano: d_t = e_ms^2 - e_bench^2 (negative favors MS)
    dm <- dm_ag_test(err_ms^2 - err_b^2)
    # Amisano-Giacomini: d_t = log_score_ms - log_score_bench (positive favors MS)
    ag <- dm_ag_test(log_score[ok] - bench_ls[ok])

    comparison <- list(
      dm_stat = dm$stat,
      dm_p = dm$p_value,
      ag_stat = ag$stat,
      ag_p = ag$p_value,
      log_score_diff = ag$mean_diff,
      rmse_ratio = metrics$rmse / metrics$bench_rmse
    )
  }

  structure(
    list(
      forecasts = fc_df,
      metrics = metrics,
      var_tests = var_tests,
      comparison = comparison,
      window_type = window_type,
      init_window = init_window,
      refit_every = refit_every,
      var_level = var_level,
      k = as.integer(k),
      dist = dist
    ),
    class = "ms_backtest"
  )
}

#' @export
print.ms_backtest <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Out-of-Sample Backtest ({.cls ms_backtest})")
    cli::cli_bullets(c(
      "*" = "Window: {.val {x$window_type}} (init = {.val {x$init_window}}, refit every {.val {x$refit_every}}) | OOS obs: {.val {x$var_tests$n_oos}}",
      "*" = "Model: k = {.val {x$k}}, dist = {.val {x$dist}} | VaR level: {.val {sprintf('%.1f%%', 100 * x$var_level)}}"
    ))
    cli::cli_h2("Forecast Accuracy & Density Scoring")
    cli::cli_bullets(c(
      "*" = "RMSE: {.val {round(x$metrics$rmse, 4)}} | MAE: {.val {round(x$metrics$mae, 4)}} | Mean Log Score: {.val {round(x$metrics$mean_log_score, 4)}}"
    ))
    cli::cli_h2("Value-at-Risk Calibration Tests")
    cli::cli_bullets(c(
      "*" = "Violations: {.val {x$var_tests$n_violations}} / {.val {x$var_tests$n_oos}} ({sprintf('%.2f%%', 100 * x$var_tests$violation_rate)} vs expected {sprintf('%.2f%%', 100 * x$var_tests$expected_rate)})",
      "*" = "Kupiec POF (UC):       LR = {.val {round(x$var_tests$kupiec_lr, 3)}}, p = {.val {round(x$var_tests$kupiec_p, 4)}}",
      "*" = "Christoffersen Indep.: LR = {.val {round(x$var_tests$christoffersen_ind_lr, 3)}}, p = {.val {round(x$var_tests$christoffersen_ind_p, 4)}}",
      "*" = "Christoffersen CC:     LR = {.val {round(x$var_tests$christoffersen_cc_lr, 3)}}, p = {.val {round(x$var_tests$christoffersen_cc_p, 4)}}"
    ))
    if (!is.null(x$comparison)) {
      cli::cli_h2("Comparison vs. Single-Regime (k = 1) Benchmark")
      cli::cli_bullets(c(
        "*" = "Benchmark RMSE: {.val {round(x$metrics$bench_rmse, 4)}} (ratio = {.val {round(x$comparison$rmse_ratio, 4)}}) | Mean Log Score: {.val {round(x$metrics$bench_mean_log_score, 4)}}",
        "*" = "Diebold-Mariano (MSE):       z = {.val {round(x$comparison$dm_stat, 3)}}, p = {.val {round(x$comparison$dm_p, 4)}}",
        "*" = "Amisano-Giacomini (LogS):    z = {.val {round(x$comparison$ag_stat, 3)}}, p = {.val {round(x$comparison$ag_p, 4)}} (diff = {.val {round(x$comparison$log_score_diff, 4)}})"
      ))
    }
  })
  cli::cat_line(lines)
  invisible(x)
}

#' @export
plot.ms_backtest <- function(x, ...) {
  df <- x$forecasts
  graphics::plot(
    df$time, df$actual, type = "l", col = "grey40",
    xlab = "Time", ylab = "Value",
    main = sprintf("Out-of-Sample %.0f%% VaR Backtest (k = %d, %s)", 100 * x$var_level, x$k, x$dist),
    ...
  )
  graphics::lines(df$time, df$VaR, col = "#D55E00", lwd = 1.5)
  viol <- which(df$violation == 1L)
  if (length(viol) > 0L) {
    graphics::points(df$time[viol], df$actual[viol], col = "#D55E00", pch = 19, cex = 0.9)
  }
  graphics::legend("bottomleft", c("Observed", "VaR", "Violation"),
                   col = c("grey40", "#D55E00", "#D55E00"),
                   lty = c(1, 1, NA), pch = c(NA, NA, 19))
  invisible(x)
}

#' @exportS3Method ggplot2::autoplot
autoplot.ms_backtest <- function(object, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  df <- object$forecasts
  viol_df <- df[!is.na(df$violation) & df$violation == 1L, , drop = FALSE]
  time <- actual <- VaR <- ES <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = time)) +
    ggplot2::geom_line(ggplot2::aes(y = actual), colour = "grey40", linewidth = 0.45) +
    ggplot2::geom_line(ggplot2::aes(y = VaR), colour = "#D55E00", linewidth = 0.7) +
    ggplot2::geom_line(ggplot2::aes(y = ES), colour = "#0072B2", linewidth = 0.6, linetype = "dashed")
  if (nrow(viol_df) > 0L) {
    p <- p + ggplot2::geom_point(data = viol_df, ggplot2::aes(y = actual), colour = "#D55E00", size = 1.8)
  }
  p +
    ggplot2::labs(
      title = sprintf("Out-of-Sample %.0f%% VaR & ES Backtest (k = %d, %s)", 100 * object$var_level, object$k, object$dist),
      subtitle = sprintf("Violations: %d / %d (%.2f%%) | Kupiec p = %.3f",
                         object$var_tests$n_violations, object$var_tests$n_oos,
                         100 * object$var_tests$violation_rate, object$var_tests$kupiec_p),
      x = "Time", y = "Value"
    ) +
    ggplot2::theme_minimal()
}
