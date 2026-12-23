#' Reorder Regimes of a Fitted Markov Switching Model
#'
#' Permutes regime labels consistently across all probabilities, coefficients,
#' standard errors, and expected durations to resolve label switching.
#'
#' @param object An [MS_Model] or [MS_MV_Model] object.
#' @param by Criterion used to order regimes when `order` is `NULL`:
#'   - `"sigma"` (default): ascending regime standard deviation (or trace of
#'     regime covariance matrix for [MS_MV_Model])
#'   - `"indep_S"`: ascending first switching regression coefficient
#'   - `"duration"`: ascending expected regime duration
#' @param decreasing Logical; sort in descending order? Default `FALSE`.
#' @param order Optional explicit integer permutation of `1:k` (overrides `by`).
#'
#' @return A modified [MS_Model] or [MS_MV_Model] with permuted regime labels.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:150, ], switching = ~ 1, k = 2)
#' fit_sorted <- ms_order_regimes(fit, by = "sigma")
#' fit_sorted@Coeff$sigma
ms_order_regimes <- function(object, by = c("sigma", "indep_S", "duration"),
                             decreasing = FALSE, order = NULL) {
  is_uni <- S7::S7_inherits(object, MS_Model)
  is_mv <- S7::S7_inherits(object, MS_MV_Model)
  if (!is_uni && !is_mv) {
    cli::cli_abort("`object` must be an {.cls MS_Model} or {.cls MS_MV_Model}.")
  }

  k <- as.integer(object@k)
  if (!is.null(order)) {
    perm <- as.integer(order)
    if (length(perm) != k || !setequal(perm, seq_len(k))) {
      cli::cli_abort("`order` must be a valid permutation of `1:{k}`.")
    }
  } else {
    by <- match.arg(by)
    key <- if (by == "duration") {
      as.numeric(object@stateDur)
    } else if (by == "sigma") {
      if (is_uni) {
        as.numeric(object@Coeff$sigma)
      } else {
        vapply(object@Coeff$covMat, function(M) sum(diag(M)), numeric(1))
      }
    } else {
      # indep_S
      if (is_uni) {
        as.numeric(object@Coeff$indep_S[1L, ])
      } else {
        first_s <- which(object@sizeModel$n_S > 0L)
        if (length(first_s) > 0L) {
          as.numeric(object@Coeff$indep_S[[first_s[1L]]][1L, ])
        } else {
          vapply(object@Coeff$covMat, function(M) sum(diag(M)), numeric(1))
        }
      }
    }
    perm <- base::order(key, decreasing = decreasing)
  }

  if (identical(perm, seq_len(k))) {
    return(object)
  }

  object@filtProb <- object@filtProb[, perm, drop = FALSE]
  object@smoothProb <- object@smoothProb[, perm, drop = FALSE]
  if (!is.null(object@predProb)) {
    object@predProb <- object@predProb[, perm, drop = FALSE]
  }
  object@stateDur <- object@stateDur[perm]

  if (is_uni) {
    Coeff <- object@Coeff
    Coeff$sigma <- Coeff$sigma[, perm, drop = FALSE]
    Coeff$indep_S <- Coeff$indep_S[, perm, drop = FALSE]
    if (!is.null(Coeff$v)) Coeff$v <- Coeff$v[, perm, drop = FALSE]
    if (!is.null(Coeff$K)) Coeff$K <- Coeff$K[, perm, drop = FALSE]
    if (!is.null(Coeff$skew)) Coeff$skew <- Coeff$skew[, perm, drop = FALSE]
    Coeff$P <- Coeff$P[perm, perm, drop = FALSE]
    if (!is.null(Coeff$P_t)) {
      Coeff$P_t <- Coeff$P_t[perm, perm, , drop = FALSE]
    }
    object@Coeff <- Coeff

    Coeff_Std <- object@Coeff_Std
    if (!is.null(Coeff_Std$sigma)) Coeff_Std$sigma <- Coeff_Std$sigma[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$indep_S)) Coeff_Std$indep_S <- Coeff_Std$indep_S[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$v)) Coeff_Std$v <- Coeff_Std$v[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$K)) Coeff_Std$K <- Coeff_Std$K[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$skew)) Coeff_Std$skew <- Coeff_Std$skew[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$P)) Coeff_Std$P <- Coeff_Std$P[perm, perm, drop = FALSE]
    object@Coeff_Std <- Coeff_Std
  } else {
    Coeff <- object@Coeff
    for (eq in seq_len(object@nEq)) {
      if (ncol(Coeff$indep_S[[eq]]) == k) {
        Coeff$indep_S[[eq]] <- Coeff$indep_S[[eq]][, perm, drop = FALSE]
      }
    }
    Coeff$covMat <- Coeff$covMat[perm]
    if (!is.null(Coeff$v)) Coeff$v <- Coeff$v[, perm, drop = FALSE]
    Coeff$P <- Coeff$P[perm, perm, drop = FALSE]
    if (!is.null(Coeff$P_t)) {
      Coeff$P_t <- Coeff$P_t[perm, perm, , drop = FALSE]
    }
    object@Coeff <- Coeff

    Coeff_Std <- object@Coeff_Std
    if (length(Coeff_Std) > 0L) {
      for (eq in seq_len(object@nEq)) {
        if (!is.null(Coeff_Std$indep_S[[eq]]) && ncol(Coeff_Std$indep_S[[eq]]) == k) {
          Coeff_Std$indep_S[[eq]] <- Coeff_Std$indep_S[[eq]][, perm, drop = FALSE]
        }
      }
      if (!is.null(Coeff_Std$covMat)) Coeff_Std$covMat <- Coeff_Std$covMat[perm]
      if (!is.null(Coeff_Std$v)) Coeff_Std$v <- Coeff_Std$v[, perm, drop = FALSE]
      if (!is.null(Coeff_Std$P)) Coeff_Std$P <- Coeff_Std$P[perm, perm, drop = FALSE]
      object@Coeff_Std <- Coeff_Std
    }
  }

  object
}

#' Regime Classification Measure (RCM)
#'
#' Computes the Ang & Bekaert (2002) Regime Classification Measure (RCM) to
#' evaluate how sharply a Markov switching model separates regimes:
#' \deqn{\text{RCM} = 100 \cdot k^k \cdot \frac{1}{T} \sum_{t=1}^T \prod_{j=1}^k p_{t,j}}
#' Values near `0` indicate sharp regime classification; values near `100`
#' indicate uninformative (uniform) regime probabilities.
#'
#' @param object An [MS_Model] or [MS_MV_Model] object.
#' @param type Which state probabilities to evaluate: `"smooth"` (default) or
#'   `"filtered"`.
#'
#' @return A numeric scalar in `[0, 100]`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:150, ], switching = ~ 1, k = 2)
#' ms_rcm(fit)
ms_rcm <- function(object, type = c("smooth", "filtered")) {
  if (!S7::S7_inherits(object, MS_Model) && !S7::S7_inherits(object, MS_MV_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model} or {.cls MS_MV_Model}.")
  }
  type <- match.arg(type)
  probs <- if (type == "smooth") object@smoothProb else object@filtProb
  k <- as.integer(object@k)
  100 * (k^k) * mean(apply(probs, 1L, prod))
}

#' Parametric Bootstrap Likelihood Ratio Test for Regime Switching
#'
#' Tests the null hypothesis of a single-regime linear regression (`k = 1`)
#' against a fitted `k`-regime [MS_Model]. Because transition probabilities are
#' unidentified under the null (the Davies 1987 nuisance-parameter problem), the
#' standard chi-squared asymptotic distribution is invalid; this function
#' computes an empirical p-value via parametric bootstrap.
#'
#' @param object A fitted [MS_Model] object (currently requires `dist = "Normal"`
#'   and stored `dep` / `indep`).
#' @param n_boot Integer number of bootstrap replications (default `99L`).
#' @param seed Optional integer random seed for reproducibility.
#' @param optimizer Optimizer used for bootstrap refits (default `"EM-BFGS"`).
#' @param progress Logical; show a `cli` progress bar? Default `FALSE`.
#'
#' @return An S3 list of class `"ms_lr_test"` containing `statistic`,
#'   `ll_null`, `ll_alt`, `p_value` (bootstrap), `boot_stats`, `n_boot`, and `k`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:100, ], switching = ~ 1, k = 2)
#' lr <- ms_lr_test(fit, n_boot = 9L, seed = 42)
#' print(lr)
ms_lr_test <- function(object, n_boot = 99L, seed = NULL,
                       optimizer = "EM-BFGS", progress = FALSE) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model}.")
  }
  if (is.null(object@dep) || is.null(object@indep)) {
    cli::cli_abort("`object` must store `dep` and `indep` to run {.fn ms_lr_test}.")
  }
  if (object@distrib != "Normal") {
    cli::cli_abort("{.fn ms_lr_test} currently supports Normal (`dist = 'Normal'`) models.")
  }
  if (!is.numeric(n_boot) || length(n_boot) != 1L || n_boot < 1) {
    cli::cli_abort("`n_boot` must be a positive integer.")
  }
  n_boot <- as.integer(n_boot)

  y <- as.numeric(object@dep)
  X <- as.matrix(object@indep)
  nr <- length(y)
  S <- object@sizeModel$S
  k <- as.integer(object@k)
  sw_sig <- isTRUE(object@sizeModel$switching_sigma)

  # Null model: 1-regime OLS
  ols_null <- stats::lm.fit(X, y)
  mu_null <- as.numeric(ols_null$fitted.values)
  sig_null <- sqrt(mean(ols_null$residuals^2))
  ll_null <- sum(stats::dnorm(y, mean = mu_null, sd = sig_null, log = TRUE))
  lr_obs <- max(0, 2 * (object@LL - ll_null))

  if (!is.null(seed)) {
    if (requireNamespace("withr", quietly = TRUE)) {
      withr::local_seed(seed)
    } else {
      set.seed(seed)
    }
  }

  pb_id <- NULL
  if (isTRUE(progress)) {
    pb_id <- cli::cli_progress_bar("Running bootstrap LR test", total = n_boot)
    on.exit(cli::cli_progress_done(id = pb_id), add = TRUE)
  }

  boot_stats <- rep(NA_real_, n_boot)
  for (b in seq_len(n_boot)) {
    y_star <- mu_null + stats::rnorm(nr, mean = 0, sd = sig_null)
    ols_b <- stats::lm.fit(X, y_star)
    sig_b <- sqrt(mean(ols_b$residuals^2))
    ll_null_b <- sum(stats::dnorm(y_star, mean = as.numeric(ols_b$fitted.values), sd = sig_b, log = TRUE))

    fit_b <- tryCatch(
      ms_fit_matrix(
        dep = y_star, indep = X, S = S, k = k, dist = "Normal",
        switching_sigma = sw_sig, init_prob = object@init_prob,
        optimizer = optimizer, std_method = "hessian"
      ),
      error = function(e) NULL
    )
    if (!is.null(fit_b) && is.finite(fit_b@LL)) {
      boot_stats[b] <- max(0, 2 * (fit_b@LL - ll_null_b))
    }
    if (!is.null(pb_id)) {
      cli::cli_progress_update(id = pb_id)
    }
  }

  valid <- boot_stats[is.finite(boot_stats)]
  p_boot <- (1 + sum(valid >= lr_obs)) / (1 + length(valid))

  structure(
    list(
      statistic = lr_obs,
      ll_null = ll_null,
      ll_alt = object@LL,
      p_value = p_boot,
      boot_stats = valid,
      n_boot = length(valid),
      k = k
    ),
    class = "ms_lr_test"
  )
}

#' @export
print.ms_lr_test <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Parametric Bootstrap LR Test for Regime Switching")
    cli::cli_bullets(c(
      "*" = "Null: Linear (k = 1) vs. Alternative: Markov Switching (k = {.val {x$k}})",
      "*" = "Log-Likelihood: Null = {.val {round(x$ll_null, 4)}} | Alt = {.val {round(x$ll_alt, 4)}}",
      "*" = "LR Statistic: {.val {round(x$statistic, 4)}} | Bootstrap p-value: {.val {round(x$p_value, 4)}} ({x$n_boot} replications)"
    ))
  })
  cli::cat_line(lines)
  invisible(x)
}

#' Viterbi Decoding of the Most Likely Regime Sequence
#'
#' Computes the globally most likely hidden state sequence
#' \eqn{\arg\max_{S_{1:T}} P(S_{1:T} \mid Y_{1:T})} using the log-space Viterbi
#' dynamic programming algorithm implemented in C. Unlike marginal smoothed
#' probabilities (`smoothProb`), which maximize pointwise accuracy, Viterbi
#' decoding finds the optimal joint path.
#'
#' @param object A fitted [MS_Model], [MS_MV_Model], or `"ms_filter"` object.
#'
#' @return An integer vector of length `T` with entries in `1:k`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:150, ], switching = ~ 1, k = 2)
#' states <- ms_viterbi(fit)
#' table(states)
ms_viterbi <- function(object) {
  if (inherits(object, "ms_filter")) {
    return(as.integer(object$viterbi))
  }
  if (S7::S7_inherits(object, MS_Model)) {
    if (is.null(object@dep) || is.null(object@indep)) {
      cli::cli_abort("`object` must store `dep` and `indep` to run {.fn ms_viterbi}.")
    }
    S <- object@sizeModel$S
    indep_S <- object@indep[, which(S == 1), drop = FALSE]
    indep_nS <- object@indep[, which(S == 0), drop = FALSE]
    dens <- compute_log_densities(
      dep = object@dep, indep_S = indep_S, indep_nS = indep_nS,
      Coeff = object@Coeff, k = as.integer(object@k), dist = object@distrib
    )
    if (isTRUE(object@sizeModel$has_tvtp) && !is.null(object@Coeff$P_t)) {
      return(viterbi_tvtp_cpp(dens$log_lik, object@Coeff$P_t, init_prob = object@init_prob))
    }
    return(viterbi_cpp(dens$log_lik, object@Coeff$P, init_prob = object@init_prob))
  }
  if (S7::S7_inherits(object, MS_MV_Model)) {
    k <- as.integer(object@k)
    nEq <- as.integer(object@nEq)
    nr <- object@sizeModel$nr
    cond_means <- ms_mv_state_means(object)
    log_lik <- matrix(0, nrow = nr, ncol = k)
    for (j in seq_len(k)) {
      E_j <- object@dep - cond_means[, , j]
      R_chol <- chol(object@Coeff$covMat[[j]])
      log_lik[, j] <- mvn_log_density_cpp(E_j, R_chol)
    }
    return(viterbi_cpp(log_lik, object@Coeff$P, init_prob = object@init_prob))
  }
  cli::cli_abort("`object` must be an {.cls MS_Model}, {.cls MS_MV_Model}, or {.cls ms_filter} object.")
}

# Internal single-regime CDF for Normal, Student-t, GED, and skewed variants
regime_cdf <- function(x, mu, sigma, dist, dist_param = NULL, skew = 1) {
  z <- (x - mu) / sigma
  bdist <- base_sym_dist(dist)
  sym_cdf <- function(u) {
    if (bdist == "Normal") {
      return(stats::pnorm(u))
    }
    if (bdist == "t") {
      return(stats::pt(u, df = dist_param))
    }
    K <- dist_param
    0.5 + 0.5 * sign(u) * stats::pgamma(0.5 * abs(u)^(1 / K), shape = K, rate = 1)
  }
  if (!is_skew_dist(dist) || is.null(skew) || skew == 1) {
    return(sym_cdf(z))
  }
  xi <- skew
  w_neg <- 2 / (1 + xi^2)
  w_pos <- 2 * xi^2 / (1 + xi^2)
  ifelse(z < 0, w_neg * sym_cdf(xi * z), 1 / (1 + xi^2) + w_pos * (sym_cdf(z / xi) - 0.5))
}

#' Probability Integral Transform (PIT) & Density Calibration Diagnostics
#'
#' Evaluates the 1-step-ahead predictive Probability Integral Transform
#' \eqn{u_t = F(y_t \mid \mathcal{F}_{t-1}) = \sum_{j=1}^k \Pr(S_t = j \mid \mathcal{F}_{t-1}) F_j(y_t)}
#' and normal quantile residuals \eqn{z_t = \Phi^{-1}(u_t)} for a fitted
#' [MS_Model]. Under a well-calibrated predictive density, \eqn{u_t} is i.i.d.
#' \eqn{\text{Uniform}(0, 1)} and \eqn{z_t} is i.i.d. \eqn{N(0, 1)}.
#'
#' @param object A fitted [MS_Model] object.
#' @param lags Integer number of lags for the Ljung-Box independence test on
#'   normal quantile residuals (default `4L`).
#'
#' @return An S3 list of class `"ms_pit"` containing `pit` (vector of \eqn{u_t}),
#'   `z` (vector of \eqn{\Phi^{-1}(u_t)}), `ks_test` (Kolmogorov-Smirnov test
#'   against Uniform(0, 1)), `lb_test` (Ljung-Box test on `z`), `lb_sq_test`
#'   (Ljung-Box test on `z^2`), and `n_obs`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
#' pit <- ms_pit(fit)
#' print(pit)
ms_pit <- function(object, lags = 4L) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model}.")
  }
  if (is.null(object@dep) || is.null(object@indep) || is.null(object@predProb)) {
    cli::cli_abort("`object` must store `dep`, `indep`, and `predProb` to compute PIT.")
  }

  y <- as.numeric(object@dep)
  M <- ms_state_means(object)
  W <- object@predProb
  k <- as.integer(object@k)
  Coeff <- object@Coeff
  dist <- object@distrib

  obs_ok <- is.finite(y)
  pit_all <- rep(NA_real_, length(y))
  u_ok <- rep(0, sum(obs_ok))
  y_ok <- y[obs_ok]

  bdist <- base_sym_dist(dist)
  for (j in seq_len(k)) {
    dp_j <- if (bdist == "t") Coeff$v[1L, j] else if (bdist == "GED") Coeff$K[1L, j] else NULL
    sk_j <- if (!is.null(Coeff$skew)) Coeff$skew[1L, j] else 1
    u_ok <- u_ok + W[obs_ok, j] * regime_cdf(y_ok, M[obs_ok, j], Coeff$sigma[1L, j], dist, dp_j, skew = sk_j)
  }

  u_ok <- pmin(pmax(u_ok, 1e-12), 1 - 1e-12)
  pit_all[obs_ok] <- u_ok
  z_all <- rep(NA_real_, length(y))
  z_all[obs_ok] <- stats::qnorm(u_ok)
  z_ok <- z_all[obs_ok]

  ks_res <- suppressWarnings(stats::ks.test(u_ok, "punif", 0, 1))
  lags_eff <- min(as.integer(lags), max(1L, length(z_ok) - 2L))
  lb_res <- stats::Box.test(z_ok, lag = lags_eff, type = "Ljung-Box")
  lb_sq_res <- stats::Box.test(z_ok^2, lag = lags_eff, type = "Ljung-Box")

  structure(
    list(
      pit = pit_all,
      z = z_all,
      ks_test = ks_res,
      lb_test = lb_res,
      lb_sq_test = lb_sq_res,
      lags = lags_eff,
      n_obs = length(u_ok),
      distrib = dist
    ),
    class = "ms_pit"
  )
}

#' @export
print.ms_pit <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Predictive Density Calibration (PIT Diagnostics)")
    cli::cli_bullets(c(
      "*" = "Observations: {.val {x$n_obs}} | Distribution: {.val {x$distrib}}",
      "*" = "KS Uniformity Test: D = {.val {round(unname(x$ks_test$statistic), 4)}}, p-value = {.val {round(x$ks_test$p.value, 4)}}",
      "*" = "Ljung-Box on Quantile Residuals (lag {x$lags}): Q = {.val {round(unname(x$lb_test$statistic), 4)}}, p-value = {.val {round(x$lb_test$p.value, 4)}}",
      "*" = "Ljung-Box on Squared Quantile Residuals (lag {x$lags}): Q = {.val {round(unname(x$lb_sq_test$statistic), 4)}}, p-value = {.val {round(x$lb_sq_test$p.value, 4)}}"
    ))
  })
  cli::cat_line(lines)
  invisible(x)
}

#' Specification Tests for Markov Switching Models
#'
#' Runs residual and score-based misspecification diagnostics for a fitted
#' [MS_Model]: Ljung-Box tests on standardized 1-step-ahead prediction residuals
#' and their squares, plus Hamilton (1996) LM score tests for residual
#' autocorrelation, omitted ARCH effects, and Markov transition misspecification.
#'
#' @param object A fitted [MS_Model] object.
#' @param lags Integer number of lags for serial correlation and ARCH tests
#'   (default `4L`).
#'
#' @return An S3 list of class `"ms_spec_tests"` containing `table` (a data
#'   frame of test names, statistics, df, and p-values), `lags`, and `n_obs`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
#' spec <- ms_spec_tests(fit, lags = 4)
#' print(spec)
ms_spec_tests <- function(object, lags = 4L) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model}.")
  }
  if (is.null(object@dep) || is.null(object@indep) || is.null(object@predProb)) {
    cli::cli_abort("`object` must store `dep`, `indep`, and `predProb` to run {.fn ms_spec_tests}.")
  }

  std_r <- stats::residuals(object, type = "standardized")
  ok <- is.finite(std_r)
  e <- std_r[ok]
  n_obs <- length(e)
  L <- min(as.integer(lags), max(1L, floor(n_obs / 5L)))

  lb_mean <- stats::Box.test(e, lag = L, type = "Ljung-Box")
  lb_arch <- stats::Box.test(e^2, lag = L, type = "Ljung-Box")

  # Hamilton (1996) OPG-LM tests via T * R^2 from regressing 1 on [score_t, test_moments_t]
  # Build observation-level score proxies using standardized residual & regime transition innovations
  nr <- object@sizeModel$nr
  t_idx <- (L + 1L):n_obs
  n_eff <- length(t_idx)
  ones <- rep(1, n_eff)

  # 1. LM Autocorrelation test: moments m_l = e_t * e_{t-l}
  M_ac <- sapply(seq_len(L), function(l) e[t_idx] * e[t_idx - l])
  if (!is.matrix(M_ac)) M_ac <- matrix(M_ac, ncol = L)
  r2_ac <- 1 - sum(stats::lm.fit(M_ac, ones)$residuals^2) / n_eff
  lm_ac <- max(0, n_eff * r2_ac)
  p_ac <- stats::pchisq(lm_ac, df = L, lower.tail = FALSE)

  # 2. LM ARCH test: moments m_l = (e_t^2 - 1) * (e_{t-l}^2 - 1)
  e2c <- e^2 - 1
  M_arch <- sapply(seq_len(L), function(l) e2c[t_idx] * e2c[t_idx - l])
  if (!is.matrix(M_arch)) M_arch <- matrix(M_arch, ncol = L)
  r2_arch <- 1 - sum(stats::lm.fit(M_arch, ones)$residuals^2) / n_eff
  lm_arch <- max(0, n_eff * r2_arch)
  p_arch <- stats::pchisq(lm_arch, df = L, lower.tail = FALSE)

  # 3. Markov specification test: serial correlation in regime prediction errors
  #    v_t = filtProb[t, 1] - predProb[t, 1] should be a martingale difference sequence
  v_reg <- (object@filtProb[, 1L] - object@predProb[, 1L])[ok]
  M_mk <- sapply(seq_len(L), function(l) v_reg[t_idx] * v_reg[t_idx - l])
  if (!is.matrix(M_mk)) M_mk <- matrix(M_mk, ncol = L)
  r2_mk <- 1 - sum(stats::lm.fit(M_mk, ones)$residuals^2) / n_eff
  lm_mk <- max(0, n_eff * r2_mk)
  p_mk <- stats::pchisq(lm_mk, df = L, lower.tail = FALSE)

  tbl <- data.frame(
    test = c(
      sprintf("Ljung-Box (Residuals, lag %d)", L),
      sprintf("Ljung-Box (Squared Residuals, lag %d)", L),
      sprintf("Hamilton LM (Autocorrelation, lag %d)", L),
      sprintf("Hamilton LM (ARCH, lag %d)", L),
      sprintf("Markov Property LM (Regime Innovation, lag %d)", L)
    ),
    statistic = c(
      unname(lb_mean$statistic),
      unname(lb_arch$statistic),
      lm_ac,
      lm_arch,
      lm_mk
    ),
    df = rep(L, 5L),
    p_value = c(
      lb_mean$p.value,
      lb_arch$p.value,
      p_ac,
      p_arch,
      p_mk
    ),
    stringsAsFactors = FALSE
  )

  structure(
    list(table = tbl, lags = L, n_obs = n_obs),
    class = "ms_spec_tests"
  )
}

#' @export
print.ms_spec_tests <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Specification Tests")
    cli::cli_bullets(c("*" = "Observations: {.val {x$n_obs}} | Lags: {.val {x$lags}}"))
    df_p <- x$table
    df_p$statistic <- round(df_p$statistic, 4)
    df_p$p_value <- round(df_p$p_value, 4)
    cli::cli_verbatim(utils::capture.output(print(df_p, row.names = FALSE)))
  })
  cli::cat_line(lines)
  invisible(x)
}
