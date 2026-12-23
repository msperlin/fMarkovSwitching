# Regime-Dependent Impulse Response Functions (IRFs) for MS-VAR / MS-AR models
# Implements Ehrmann, Ellison & Valla (2003) regime-dependent IRFs and
# Monte Carlo state-switching generalized IRFs (GIRFs) with Krinsky-Robb
# asymptotic confidence bands.

# Extract regime-specific VAR(p) lag coefficient matrices A_1..A_p (each nEq x nEq)
# and intercepts c_j (length nEq) from a fitted MS_MV_Model or MS_Model
extract_var_mats <- function(Coeff, S_list, nEq, k, n_lag, has_intercept) {
  A_list <- vector("list", k)
  c_list <- vector("list", k)
  offset <- if (isTRUE(has_intercept)) 1L else 0L

  for (j in seq_len(k)) {
    c_j <- numeric(nEq)
    A_j <- lapply(seq_len(n_lag), function(l) matrix(0, nrow = nEq, ncol = nEq))
    for (eq in seq_len(nEq)) {
      S_eq <- S_list[[eq]]
      n_cols <- length(S_eq)
      beta_eq <- numeric(n_cols)
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      if (length(ns_idx) > 0L) {
        beta_eq[ns_idx] <- if (nEq == 1L) as.numeric(Coeff$indep_nS) else as.numeric(Coeff$indep_nS[[eq]])
      }
      if (length(s_idx) > 0L) {
        beta_eq[s_idx] <- if (nEq == 1L) as.numeric(Coeff$indep_S[, j]) else as.numeric(Coeff$indep_S[[eq]][, j])
      }
      if (isTRUE(has_intercept)) {
        c_j[eq] <- beta_eq[1L]
      }
      for (l in seq_len(n_lag)) {
        idx <- offset + (l - 1L) * nEq + seq_len(nEq)
        A_j[[l]][eq, ] <- beta_eq[idx]
      }
    }
    A_list[[j]] <- A_j
    c_list[[j]] <- c_j
  }
  list(A = A_list, c = c_list)
}

# Compute within-regime IRF array: (n_ahead + 1) x nEq x nEq x k
compute_regime_irf_core <- function(A_list, cov_list, n_ahead, nEq, k, n_lag, ortho = TRUE) {
  H <- as.integer(n_ahead)
  out <- array(0, dim = c(H + 1L, nEq, nEq, k))
  for (j in seq_len(k)) {
    Sigma_j <- cov_list[[j]]
    B0 <- if (isTRUE(ortho)) {
      t(chol(Sigma_j))
    } else {
      diag(nEq)
    }
    Phi <- vector("list", H + 1L)
    Phi[[1L]] <- diag(nEq)
    out[1L, , , j] <- Phi[[1L]] %*% B0
    if (H >= 1L) {
      for (h in seq_len(H)) {
        acc <- matrix(0, nrow = nEq, ncol = nEq)
        max_l <- min(h, n_lag)
        for (l in seq_len(max_l)) {
          acc <- acc + A_list[[j]][[l]] %*% Phi[[h - l + 1L]]
        }
        Phi[[h + 1L]] <- acc
        out[h + 1L, , , j] <- acc %*% B0
      }
    }
  }
  out
}

# Compute state-switching Generalized IRF via common-random-numbers Monte Carlo
compute_girf_core <- function(A_list, c_list, cov_list, P, n_ahead, nEq, k, n_lag,
                              ortho = TRUE, n_sim = 500L) {
  H <- as.integer(n_ahead)
  n_sim <- as.integer(n_sim)
  out <- array(0, dim = c(H + 1L, nEq, nEq, k))

  B0_list <- lapply(seq_len(k), function(j) {
    if (isTRUE(ortho)) t(chol(cov_list[[j]])) else diag(nEq)
  })
  R_list <- lapply(seq_len(k), function(j) chol(cov_list[[j]]))

  for (j0 in seq_len(k)) {
    # Draw state paths starting from S_0 = j0 (n_sim x (H + 1))
    S_paths <- matrix(j0, nrow = n_sim, ncol = H + 1L)
    if (H >= 1L) {
      for (h in seq_len(H)) {
        u <- stats::runif(n_sim)
        prev_s <- S_paths[, h]
        next_s <- integer(n_sim)
        for (st in seq_len(k)) {
          idx <- which(prev_s == st)
          if (length(idx) > 0L) {
            cdf_col <- cumsum(P[, st])
            next_s[idx] <- findInterval(u[idx], cdf_col) + 1L
            next_s[idx] <- pmin(next_s[idx], k)
          }
        }
        S_paths[, h + 1L] <- next_s
      }
    }

    # For each impulse variable m = 1..nEq, propagate shock difference delta_y_h
    # Notice: because c_{S_h} and innovations eps_h cancel between shocked and baseline
    # paths under common state sequences, delta_y_h satisfies the linear time-varying
    # recursion delta_y_h = sum_{l=1}^{min(h,p)} A_l^{(S_h)} delta_y_{h-l} with delta_y_0 = B0^{(j0)}[, m]!
    for (m in seq_len(nEq)) {
      shock_vec <- B0_list[[j0]][, m]
      out[1L, , m, j0] <- shock_vec
      if (H >= 1L) {
        # Store history of delta_y for all n_sim paths: array (n_sim, nEq, H + 1)
        dy <- array(0, dim = c(n_sim, nEq, H + 1L))
        for (eq in seq_len(nEq)) {
          dy[, eq, 1L] <- shock_vec[eq]
        }
        for (h in seq_len(H)) {
          st_h <- S_paths[, h + 1L]
          max_l <- min(h, n_lag)
          acc <- matrix(0, nrow = n_sim, ncol = nEq)
          for (st in seq_len(k)) {
            idx <- which(st_h == st)
            if (length(idx) > 0L) {
              for (l in seq_len(max_l)) {
                dy_lag <- matrix(dy[idx, , h - l + 1L], nrow = length(idx), ncol = nEq)
                acc[idx, ] <- acc[idx, , drop = FALSE] + dy_lag %*% t(A_list[[st]][[l]])
              }
            }
          }
          dy[, , h + 1L] <- acc
          out[h + 1L, , m, j0] <- colMeans(acc)
        }
      }
    }
  }
  out
}

#' Regime-Dependent Impulse Response Functions (MS-VAR / MS-AR)
#'
#' Computes regime-dependent impulse response functions for a fitted MS-VAR
#' ([MS_MV_Model]) or MS-AR ([MS_Model]) estimated via [ms_var_fit()]. Supports
#' both within-regime IRFs conditional on remaining in regime \eqn{j}
#' (Ehrmann, Ellison & Valla, 2003) and state-switching Generalized IRFs (GIRFs)
#' where future regimes evolve according to the Markov transition matrix `P`.
#'
#' @param object A fitted [MS_MV_Model] or [MS_Model] produced by [ms_var_fit()].
#' @param n_ahead Non-negative integer forecast horizon (default `12L`).
#' @param ortho Logical; if `TRUE` (default), apply lower-triangular Cholesky
#'   orthogonalization (1-standard-deviation structural shocks). If `FALSE`,
#'   compute responses to 1-unit reduced-form shocks.
#' @param type Character: `"regime"` (default, conditional on staying in regime
#'   `j`) or `"generalized"` (Monte Carlo state-switching GIRF).
#' @param n_boot Non-negative integer number of Krinsky-Robb asymptotic
#'   parameter draws used to construct confidence bands (default `0L`, no bands).
#' @param ci Numeric confidence level in `(0, 1)` when `n_boot > 0` (default `0.95`).
#' @param n_sim Integer number of Monte Carlo state paths when
#'   `type = "generalized"` (default `500L`).
#' @param seed Optional integer random seed for reproducibility.
#'
#' @return An S3 list of class `"ms_irf"` containing:
#'   - `irf`: 4D numeric array `(n_ahead + 1) x nEq x nEq x k` indexed by
#'     `[horizon, response, impulse, regime]`.
#'   - `lower`, `upper`: 4D arrays of confidence bounds (or `NULL` if `n_boot == 0`).
#'   - `horizons`: integer vector `0:n_ahead`.
#'   - `type`, `ortho`, `ci`, `n_boot`, `eq_names`, `k`.
#' @export
#' @examples
#' data(us_macro)
#' Y <- cbind(
#'   gdp_growth = diff(log(us_macro$gdp)) * 100,
#'   du = diff(us_macro$unrate)
#' )
#' fit <- ms_var_fit(Y[1:120, ], n_lag = 1, k = 2, diag_cov = FALSE)
#' irf <- ms_irf(fit, n_ahead = 8, ortho = TRUE)
#' print(irf)
ms_irf <- function(object, n_ahead = 12L, ortho = TRUE,
                   type = c("regime", "generalized"),
                   n_boot = 0L, ci = 0.95, n_sim = 500L, seed = NULL) {
  is_mv <- S7::S7_inherits(object, MS_MV_Model)
  is_uni <- S7::S7_inherits(object, MS_Model)
  if (!is_mv && !is_uni) {
    cli::cli_abort("`object` must be an {.cls MS_MV_Model} or {.cls MS_Model} fitted by {.fn ms_var_fit}.")
  }
  if (!isTRUE(object@sizeModel$is_var) || is.null(object@sizeModel$n_lag)) {
    cli::cli_abort("`object` must be an MS-AR or MS-VAR model fitted via {.fn ms_var_fit}.")
  }
  if (is_uni && identical(object@sizeModel$ar_type, "MSM")) {
    cli::cli_abort("{.fn ms_irf} is currently supported for MSI/MSA MS-AR and MS-VAR models.")
  }

  type <- match.arg(type)
  n_ahead <- as.integer(n_ahead)
  n_boot <- as.integer(n_boot)
  if (n_ahead < 0L) cli::cli_abort("`n_ahead` must be >= 0.")
  if (n_boot < 0L) cli::cli_abort("`n_boot` must be >= 0.")
  if (!is.numeric(ci) || length(ci) != 1L || ci <= 0 || ci >= 1) {
    cli::cli_abort("`ci` must be a single probability in `(0, 1)`.")
  }

  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    set.seed(seed)
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
  }

  k <- as.integer(object@k)
  n_lag <- as.integer(object@sizeModel$n_lag)
  has_int <- isTRUE(object@sizeModel$intercept)

  if (is_mv) {
    nEq <- as.integer(object@nEq)
    eq_names <- if (!is.null(object@sizeModel$eq_names)) object@sizeModel$eq_names else sprintf("Eq%d", seq_len(nEq))
    S_list <- object@sizeModel$S
    cov_list <- object@Coeff$covMat
  } else {
    nEq <- 1L
    eq_names <- "y"
    S_list <- list(object@sizeModel$S)
    cov_list <- lapply(seq_len(k), function(j) matrix(object@Coeff$sigma[1L, j]^2, 1L, 1L))
  }

  mats <- extract_var_mats(object@Coeff, S_list, nEq, k, n_lag, has_int)
  eval_irf <- function(A_l, c_l, cov_l, P_m) {
    if (type == "regime") {
      compute_regime_irf_core(A_l, cov_l, n_ahead, nEq, k, n_lag, ortho = ortho)
    } else {
      compute_girf_core(A_l, c_l, cov_l, P_m, n_ahead, nEq, k, n_lag, ortho = ortho, n_sim = n_sim)
    }
  }

  irf_arr <- eval_irf(mats$A, mats$c, cov_list, object@Coeff$P)
  dnames <- list(
    horizon = as.character(0:n_ahead),
    response = eq_names,
    impulse = eq_names,
    regime = sprintf("Regime %d", seq_len(k))
  )
  dimnames(irf_arr) <- dnames

  lower_arr <- NULL
  upper_arr <- NULL
  if (n_boot > 0L) {
    V <- object@vcov
    if (is.null(V) || any(!is.finite(V))) {
      cli::cli_warn("Parameter `vcov` is unavailable or non-finite; skipping confidence bands.")
    } else {
      # Ensure PSD via eigen-clipping
      eig <- eigen(0.5 * (V + t(V)), symmetric = TRUE)
      vals <- pmax(eig$values, 0)
      L_v <- eig$vectors %*% diag(sqrt(vals), nrow = length(vals))

      if (is_mv) {
        th_hat <- object@paramVec
        n_z <- if (!is.null(object@sizeModel$n_z)) as.integer(object@sizeModel$n_z) else 0L
      } else {
        spec <- build_param_spec(
          k = k, n_S = object@sizeModel$n_S, n_nS = object@sizeModel$n_nS,
          dist = object@distrib,
          switching_sigma = isTRUE(object@sizeModel$switching_sigma),
          switching_dist = isTRUE(object@sizeModel$switching_dist),
          n_z = if (!is.null(object@sizeModel$n_z)) as.integer(object@sizeModel$n_z) else 0L
        )
        th_hat <- pack_free_unconstrained(object@paramVec, spec)
      }

      p_dim <- length(th_hat)
      draws <- array(NA_real_, dim = c(n_ahead + 1L, nEq, nEq, k, n_boot))
      n_ok <- 0L
      for (b in seq_len(n_boot)) {
        th_b <- th_hat + as.numeric(L_v %*% stats::rnorm(p_dim))
        res_b <- tryCatch({
          if (is_mv) {
            cb <- mv_unpack_unconstrained(th_b, k, nEq, object@sizeModel$n_S, object@sizeModel$n_nS,
                                          object@diag_cov, dist = object@distrib, n_z = n_z)
            P_b <- if (n_z > 0L) object@Coeff$P else cb$P
            mb <- extract_var_mats(cb, S_list, nEq, k, n_lag, has_int)
            eval_irf(mb$A, mb$c, cb$covMat, P_b)
          } else {
            rp <- unpack_free_unconstrained(th_b, spec)
            cb <- unpack_raw_params(rp, k, spec$n_S, spec$n_nS, spec$dist, n_z = spec$n_z)
            P_b <- if (spec$n_z > 0L) object@Coeff$P else cb$P
            cov_b <- lapply(seq_len(k), function(j) matrix(cb$sigma[1L, j]^2, 1L, 1L))
            mb <- extract_var_mats(cb, S_list, nEq, k, n_lag, has_int)
            eval_irf(mb$A, mb$c, cov_b, P_b)
          }
        }, error = function(e) NULL)
        if (!is.null(res_b) && all(is.finite(res_b))) {
          n_ok <- n_ok + 1L
          draws[, , , , n_ok] <- res_b
        }
      }

      if (n_ok >= 5L) {
        draws_ok <- draws[, , , , seq_len(n_ok), drop = FALSE]
        alpha <- (1 - ci) / 2
        lower_arr <- apply(draws_ok, c(1L, 2L, 3L, 4L), stats::quantile, probs = alpha, na.rm = TRUE)
        upper_arr <- apply(draws_ok, c(1L, 2L, 3L, 4L), stats::quantile, probs = 1 - alpha, na.rm = TRUE)
        dimnames(lower_arr) <- dnames
        dimnames(upper_arr) <- dnames
      }
    }
  }

  structure(
    list(
      irf = irf_arr,
      lower = lower_arr,
      upper = upper_arr,
      horizons = 0:n_ahead,
      type = type,
      ortho = isTRUE(ortho),
      ci = ci,
      n_boot = n_boot,
      eq_names = eq_names,
      k = k
    ),
    class = "ms_irf"
  )
}

#' @export
print.ms_irf <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Regime-Dependent Impulse Response Functions ({.cls ms_irf})")
    cli::cli_bullets(c(
      "*" = "Type: {.val {x$type}} | Orthogonalized: {.val {x$ortho}} | Horizon: {.val {max(x$horizons)}}",
      "*" = "Regimes: {.val {x$k}} | Equations: {.val {paste(x$eq_names, collapse = ', ')}}"
    ))
    if (!is.null(x$lower)) {
      cli::cli_alert_info("Includes {round(100 * x$ci)}% confidence bands ({x$n_boot} draws).")
    }
    cli::cli_h2("Impact Responses (h = 0)")
    for (j in seq_len(x$k)) {
      cli::cli_text("{.strong Regime {j}}:")
      mat <- round(x$irf[1L, , , j], 4)
      if (!is.matrix(mat)) mat <- matrix(mat, nrow = length(x$eq_names), dimnames = list(x$eq_names, x$eq_names))
      cli::cli_verbatim(utils::capture.output(print(mat)))
    }
  })
  cli::cat_line(lines)
  invisible(x)
}

#' @export
plot.ms_irf <- function(x, impulse = x$eq_names[1L], response = x$eq_names[1L], ...) {
  k <- x$k
  col <- ms_state_colors(k)
  y_mat <- matrix(0, nrow = length(x$horizons), ncol = k)
  for (j in seq_len(k)) {
    y_mat[, j] <- x$irf[, response, impulse, j]
  }
  graphics::matplot(
    x = x$horizons, y = y_mat, type = "l", lty = 1, col = col,
    xlab = "Horizon", ylab = sprintf("Response of %s", response),
    main = sprintf("IRF: %s -> %s (%s)", impulse, response, x$type),
    ...
  )
  graphics::abline(h = 0, lty = 2, col = "gray50")
  graphics::legend("topright", sprintf("Regime %d", seq_len(k)), col = col, lty = 1)
  invisible(x)
}

#' @exportS3Method ggplot2::autoplot
autoplot.ms_irf <- function(object, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  H_len <- length(object$horizons)
  nEq <- length(object$eq_names)
  k <- object$k

  rows <- list()
  idx <- 1L
  for (j in seq_len(k)) {
    for (imp in object$eq_names) {
      for (resp in object$eq_names) {
        df_sub <- data.frame(
          horizon = object$horizons,
          response = resp,
          impulse = imp,
          regime = sprintf("Regime %d", j),
          value = as.numeric(object$irf[, resp, imp, j]),
          stringsAsFactors = FALSE
        )
        if (!is.null(object$lower)) {
          df_sub$lower <- as.numeric(object$lower[, resp, imp, j])
          df_sub$upper <- as.numeric(object$upper[, resp, imp, j])
        }
        rows[[idx]] <- df_sub
        idx <- idx + 1L
      }
    }
  }
  df <- do.call(rbind, rows)
  df$regime <- factor(df$regime, levels = sprintf("Regime %d", seq_len(k)))
  df$panel <- factor(sprintf("Shock: %s -> Response: %s", df$impulse, df$response))

  horizon <- value <- regime <- lower <- upper <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = horizon, y = value, colour = regime, fill = regime)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50")
  if (!is.null(object$lower)) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.18, colour = NA)
  }
  p +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~ panel, scales = "free_y") +
    ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
    ggplot2::scale_fill_manual(values = ms_state_colors(k)) +
    ggplot2::labs(
      title = sprintf("Regime-Dependent Impulse Responses (%s)", object$type),
      x = "Horizon", y = "Response", colour = "Regime", fill = "Regime"
    ) +
    ggplot2::theme_minimal()
}
