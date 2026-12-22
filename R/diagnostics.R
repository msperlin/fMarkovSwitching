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
#' fit <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2)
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
    Coeff$P <- Coeff$P[perm, perm, drop = FALSE]
    object@Coeff <- Coeff

    Coeff_Std <- object@Coeff_Std
    if (length(Coeff_Std) > 0L) {
      for (eq in seq_len(object@nEq)) {
        if (!is.null(Coeff_Std$indep_S[[eq]]) && ncol(Coeff_Std$indep_S[[eq]]) == k) {
          Coeff_Std$indep_S[[eq]] <- Coeff_Std$indep_S[[eq]][, perm, drop = FALSE]
        }
      }
      if (!is.null(Coeff_Std$covMat)) Coeff_Std$covMat <- Coeff_Std$covMat[perm]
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
#' fit <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2)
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
#' fit <- ms_fit_matrix(dep[1:100], indep[1:100, ], S = c(1, 0, 0), k = 2)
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
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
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
