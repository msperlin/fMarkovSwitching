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

# Compute impact matrix B0 for Cholesky or Pesaran-Shin (1998) generalized identification
compute_impact_matrix <- function(Sigma_j, ortho = TRUE,
                                  identification = c("cholesky", "generalized")) {
  identification <- match.arg(identification)
  nEq <- nrow(Sigma_j)
  if (!isTRUE(ortho)) {
    return(diag(nEq))
  }
  if (identification == "cholesky") {
    return(t(chol(Sigma_j)))
  }
  # Pesaran & Shin (1998) order-invariant generalized 1-s.d. impact matrix:
  # column m is Sigma_j %*% e_m / sqrt(Sigma_j[m, m])
  inv_sd <- 1 / sqrt(pmax(diag(Sigma_j), 1e-16))
  Sigma_j %*% diag(inv_sd, nrow = nEq, ncol = nEq)
}

# Compute within-regime IRF array: (n_ahead + 1) x nEq x nEq x k
compute_regime_irf_core <- function(A_list, cov_list, n_ahead, nEq, k, n_lag,
                                    ortho = TRUE, identification = "cholesky") {
  H <- as.integer(n_ahead)
  out <- array(0, dim = c(H + 1L, nEq, nEq, k))
  for (j in seq_len(k)) {
    B0 <- compute_impact_matrix(cov_list[[j]], ortho = ortho, identification = identification)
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
                              ortho = TRUE, identification = "cholesky", n_sim = 500L) {
  H <- as.integer(n_ahead)
  n_sim <- as.integer(n_sim)
  out <- array(0, dim = c(H + 1L, nEq, nEq, k))

  B0_list <- lapply(seq_len(k), function(j) {
    compute_impact_matrix(cov_list[[j]], ortho = ortho, identification = identification)
  })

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
#' @param ortho Logical; if `TRUE` (default), apply shock orthogonalization /
#'   scaling according to `identification` (1-standard-deviation shocks). If
#'   `FALSE`, compute responses to 1-unit reduced-form shocks.
#' @param identification Character: `"cholesky"` (default, lower-triangular
#'   Cholesky orthogonalization) or `"generalized"` (Pesaran & Shin 1998
#'   order-invariant generalized impulse responses). Only used when
#'   `ortho = TRUE`.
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
#'   - `type`, `ortho`, `identification`, `ci`, `n_boot`, `eq_names`, `k`.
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
                   identification = c("cholesky", "generalized"),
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
  identification <- match.arg(identification)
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
      compute_regime_irf_core(
        A_l, cov_l, n_ahead, nEq, k, n_lag,
        ortho = ortho, identification = identification
      )
    } else {
      compute_girf_core(
        A_l, c_l, cov_l, P_m, n_ahead, nEq, k, n_lag,
        ortho = ortho, identification = identification, n_sim = n_sim
      )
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
      identification = identification,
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
  id_lbl <- if (!is.null(x$identification)) x$identification else "cholesky"
  lines <- cli::cli_fmt({
    cli::cli_h1("Regime-Dependent Impulse Response Functions ({.cls ms_irf})")
    cli::cli_bullets(c(
      "*" = "Type: {.val {x$type}} | Identification: {.val {id_lbl}} | Orthogonalized: {.val {x$ortho}} | Horizon: {.val {max(x$horizons)}}",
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

#' Regime-Dependent Forecast Error Variance Decomposition (MS-VAR / MS-AR)
#'
#' Computes within-regime Forecast Error Variance Decompositions (FEVDs) for a
#' fitted MS-VAR ([MS_MV_Model]) or MS-AR ([MS_Model]) produced by
#' [ms_var_fit()]. Supports both lower-triangular Cholesky orthogonalization
#' (`identification = "cholesky"`) and order-invariant Pesaran & Shin (1998)
#' generalized variance decompositions (`identification = "generalized"`,
#' normalized so rows sum to 1 across shocks at each horizon).
#'
#' @param object A fitted [MS_MV_Model] or [MS_Model] produced by [ms_var_fit()].
#' @param n_ahead Positive integer maximum forecast horizon (default `12L`).
#' @param identification Character: `"cholesky"` (default) or `"generalized"`
#'   (Pesaran & Shin 1998 order-invariant generalized FEVD).
#'
#' @return An S3 list of class `"ms_fevd"` containing:
#'   - `fevd`: 4D numeric array `n_ahead x nEq x nEq x k` indexed by
#'     `[horizon, response, shock, regime]`, where entries sum to 1 across
#'     `shock` for every `(horizon, response, regime)`.
#'   - `horizons`: integer vector `1:n_ahead`.
#'   - `identification`, `eq_names`, `k`.
#' @export
#' @examples
#' data(us_macro)
#' Y <- cbind(
#'   gdp_growth = diff(log(us_macro$gdp)) * 100,
#'   du = diff(us_macro$unrate)
#' )
#' fit <- ms_var_fit(Y[1:120, ], n_lag = 1, k = 2, diag_cov = FALSE)
#' fv <- ms_fevd(fit, n_ahead = 8, identification = "generalized")
#' print(fv)
ms_fevd <- function(object, n_ahead = 12L,
                    identification = c("cholesky", "generalized")) {
  is_mv <- S7::S7_inherits(object, MS_MV_Model)
  is_uni <- S7::S7_inherits(object, MS_Model)
  if (!is_mv && !is_uni) {
    cli::cli_abort("`object` must be an {.cls MS_MV_Model} or {.cls MS_Model} fitted by {.fn ms_var_fit}.")
  }
  if (!isTRUE(object@sizeModel$is_var) || is.null(object@sizeModel$n_lag)) {
    cli::cli_abort("`object` must be an MS-AR or MS-VAR model fitted via {.fn ms_var_fit}.")
  }
  if (is_uni && identical(object@sizeModel$ar_type, "MSM")) {
    cli::cli_abort("{.fn ms_fevd} is currently supported for MSI/MSA MS-AR and MS-VAR models.")
  }

  identification <- match.arg(identification)
  H <- as.integer(n_ahead)
  if (is.na(H) || H < 1L) {
    cli::cli_abort("`n_ahead` must be a positive integer >= 1.")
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
  fevd_arr <- array(0, dim = c(H, nEq, nEq, k))

  for (j in seq_len(k)) {
    Sigma_j <- cov_list[[j]]
    B0_j <- compute_impact_matrix(Sigma_j, ortho = TRUE, identification = identification)
    Phi <- vector("list", H)
    Phi[[1L]] <- diag(nEq)
    if (H >= 2L) {
      for (s in 2:H) {
        acc <- matrix(0, nrow = nEq, ncol = nEq)
        max_l <- min(s - 1L, n_lag)
        for (l in seq_len(max_l)) {
          acc <- acc + mats$A[[j]][[l]] %*% Phi[[s - l]]
        }
        Phi[[s]] <- acc
      }
    }

    mse_acc <- matrix(0, nrow = nEq, ncol = nEq)
    num_acc <- matrix(0, nrow = nEq, ncol = nEq)
    for (h in seq_len(H)) {
      Phi_s <- Phi[[h]]
      mse_acc <- mse_acc + Phi_s %*% Sigma_j %*% t(Phi_s)
      Theta_s <- Phi_s %*% B0_j
      num_acc <- num_acc + Theta_s^2
      tot_var <- pmax(diag(mse_acc), 1e-16)
      shares <- num_acc / tot_var
      # Normalize rows to sum to 1 (exact identity for Cholesky; Pesaran-Shin / Diebold-Yilmaz for generalized)
      row_sums <- pmax(rowSums(shares), 1e-16)
      fevd_arr[h, , , j] <- shares / row_sums
    }
  }

  dimnames(fevd_arr) <- list(
    horizon = as.character(seq_len(H)),
    response = eq_names,
    shock = eq_names,
    regime = sprintf("Regime %d", seq_len(k))
  )

  structure(
    list(
      fevd = fevd_arr,
      horizons = seq_len(H),
      identification = identification,
      eq_names = eq_names,
      k = k
    ),
    class = "ms_fevd"
  )
}

#' @export
print.ms_fevd <- function(x, horizon = max(x$horizons), ...) {
  h_idx <- which(x$horizons == horizon)
  if (length(h_idx) == 0L) h_idx <- length(x$horizons)
  h_lbl <- x$horizons[h_idx[1L]]
  lines <- cli::cli_fmt({
    cli::cli_h1("Regime-Dependent Forecast Error Variance Decomposition ({.cls ms_fevd})")
    cli::cli_bullets(c(
      "*" = "Identification: {.val {x$identification}} | Max Horizon: {.val {max(x$horizons)}}",
      "*" = "Regimes: {.val {x$k}} | Equations: {.val {paste(x$eq_names, collapse = ', ')}}"
    ))
    cli::cli_h2("Variance Shares at Horizon h = {h_lbl} (Rows = Response, Cols = Shock)")
    for (j in seq_len(x$k)) {
      cli::cli_text("{.strong Regime {j}}:")
      mat <- round(x$fevd[h_idx[1L], , , j], 4)
      if (!is.matrix(mat)) {
        mat <- matrix(mat, nrow = length(x$eq_names), dimnames = list(x$eq_names, x$eq_names))
      }
      cli::cli_verbatim(utils::capture.output(print(mat)))
    }
  })
  cli::cat_line(lines)
  invisible(x)
}

#' @export
plot.ms_fevd <- function(x, response = x$eq_names[1L], regime = 1L, ...) {
  j <- as.integer(regime)
  mat <- t(x$fevd[, response, , j])
  if (!is.matrix(mat)) {
    mat <- matrix(mat, nrow = length(x$eq_names), dimnames = list(x$eq_names, as.character(x$horizons)))
  }
  cols <- ms_state_colors(length(x$eq_names))
  graphics::barplot(
    mat,
    col = cols,
    xlab = "Horizon",
    ylab = "Variance Share",
    main = sprintf("FEVD of %s (Regime %d, %s)", response, j, x$identification),
    legend.text = x$eq_names,
    ...
  )
  invisible(x)
}

#' @exportS3Method ggplot2::autoplot
autoplot.ms_fevd <- function(object, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  rows <- list()
  idx <- 1L
  for (j in seq_len(object$k)) {
    for (resp in object$eq_names) {
      for (shk in object$eq_names) {
        rows[[idx]] <- data.frame(
          horizon = object$horizons,
          response = resp,
          shock = shk,
          regime = sprintf("Regime %d", j),
          share = as.numeric(object$fevd[, resp, shk, j]),
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      }
    }
  }
  df <- do.call(rbind, rows)
  df$regime <- factor(df$regime, levels = sprintf("Regime %d", seq_len(object$k)))
  df$shock <- factor(df$shock, levels = object$eq_names)

  horizon <- share <- shock <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = horizon, y = share, fill = shock)) +
    ggplot2::geom_col(position = "stack", width = 0.85) +
    ggplot2::facet_grid(response ~ regime) +
    ggplot2::scale_fill_manual(values = ms_state_colors(length(object$eq_names))) +
    ggplot2::labs(
      title = sprintf("Regime-Dependent FEVD (%s)", object$identification),
      x = "Horizon", y = "Variance Share", fill = "Shock"
    ) +
    ggplot2::theme_minimal()
}
