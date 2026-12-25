# Internal helper for selecting distinct state colors
ms_state_colors <- function(k) {
  base_colors <- c("#D55E00", "#0072B2", "#009E73", "#000000")
  if (k <= length(base_colors)) {
    return(base_colors[seq_len(k)])
  }
  grDevices::hcl.colors(k, palette = "Dark 3")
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

# Internal tidy parameter table used by coef(), vcov(), confint(), and tidy()
ms_param_table_uni <- function(x, include_P = TRUE, include_tvtp = TRUE) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- as.integer(x@k)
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
  if (x@distrib %in% c("t", "st") && !is.null(x@Coeff$v)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("v [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$v[1L, j]))
      se_v <- c(se_v, if (!is.null(x@Coeff_Std$v)) as.numeric(x@Coeff_Std$v[1L, j]) else NA_real_)
    }
  }
  if (x@distrib %in% c("GED", "sGED") && !is.null(x@Coeff$K)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("K [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$K[1L, j]))
      se_v <- c(se_v, if (!is.null(x@Coeff_Std$K)) as.numeric(x@Coeff_Std$K[1L, j]) else NA_real_)
    }
  }
  if (x@distrib %in% c("sNormal", "st", "sGED") && !is.null(x@Coeff$skew)) {
    for (j in seq_len(k)) {
      terms_v <- c(terms_v, sprintf("skew [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$skew[1L, j]))
      se_v <- c(se_v, if (!is.null(x@Coeff_Std$skew)) as.numeric(x@Coeff_Std$skew[1L, j]) else NA_real_)
    }
  }
  if (isTRUE(include_P) && !isTRUE(x@sizeModel$has_tvtp)) {
    for (j in seq_len(k)) {
      for (i in seq_len(k)) {
        terms_v <- c(terms_v, sprintf("P[%d|%d]", i, j))
        regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
        est_v <- c(est_v, as.numeric(x@Coeff$P[i, j]))
        se_v <- c(se_v, if (!is.null(x@Coeff_Std$P)) as.numeric(x@Coeff_Std$P[i, j]) else NA_real_)
      }
    }
  }
  if (isTRUE(include_tvtp) && isTRUE(x@sizeModel$has_tvtp) && !is.null(x@Coeff$tvtp)) {
    for (j in seq_len(k)) {
      mat_j <- x@Coeff$tvtp[[j]]
      se_j <- if (!is.null(x@Coeff_Std$tvtp)) x@Coeff_Std$tvtp[[j]] else NULL
      z_labs <- rownames(mat_j)
      if (is.null(z_labs)) z_labs <- sprintf("z%d", seq_len(nrow(mat_j)))
      for (i in seq_len(ncol(mat_j))) {
        for (z in seq_len(nrow(mat_j))) {
          terms_v <- c(terms_v, sprintf("TVTP[%d|%d]:%s", i, j, z_labs[z]))
          regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
          est_v <- c(est_v, as.numeric(mat_j[z, i]))
          se_v <- c(se_v, if (!is.null(se_j)) as.numeric(se_j[z, i]) else NA_real_)
        }
      }
    }
  }

  stat_v <- ifelse(is.finite(se_v) & se_v > 0, est_v / se_v, NA_real_)
  p_v <- ifelse(is.finite(stat_v), 2 * (1 - stats::pt(abs(stat_v), df = df_res)), NA_real_)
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

ms_param_table_mv <- function(x, include_P = TRUE, include_tvtp = TRUE) {
  nr <- x@sizeModel$nr
  df_res <- max(1, nr - x@nParameter)
  k <- as.integer(x@k)
  nEq <- as.integer(x@nEq)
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
  if (identical(x@distrib, "t") && !is.null(x@Coeff$v)) {
    for (j in seq_len(k)) {
      eq_v <- c(eq_v, "distribution")
      terms_v <- c(terms_v, sprintf("v [R%d]", j))
      regime_v <- c(regime_v, sprintf("Regime %d", j))
      est_v <- c(est_v, as.numeric(x@Coeff$v[1L, j]))
      se_v <- c(se_v, if (has_se && !is.null(x@Coeff_Std$v)) as.numeric(x@Coeff_Std$v[1L, j]) else NA_real_)
    }
  }
  if (isTRUE(include_P) && !isTRUE(x@sizeModel$has_tvtp)) {
    for (j in seq_len(k)) {
      for (i in seq_len(k)) {
        eq_v <- c(eq_v, "transition")
        terms_v <- c(terms_v, sprintf("P[%d|%d]", i, j))
        regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
        est_v <- c(est_v, as.numeric(x@Coeff$P[i, j]))
        se_v <- c(se_v, if (has_se && !is.null(x@Coeff_Std$P)) as.numeric(x@Coeff_Std$P[i, j]) else NA_real_)
      }
    }
  }
  if (isTRUE(include_tvtp) && isTRUE(x@sizeModel$has_tvtp) && !is.null(x@Coeff$tvtp)) {
    for (j in seq_len(k)) {
      mat_j <- x@Coeff$tvtp[[j]]
      se_j <- if (has_se && !is.null(x@Coeff_Std$tvtp)) x@Coeff_Std$tvtp[[j]] else NULL
      z_labs <- rownames(mat_j)
      if (is.null(z_labs)) z_labs <- sprintf("z%d", seq_len(nrow(mat_j)))
      for (i in seq_len(ncol(mat_j))) {
        for (z in seq_len(nrow(mat_j))) {
          eq_v <- c(eq_v, "transition")
          terms_v <- c(terms_v, sprintf("TVTP[%d|%d]:%s", i, j, z_labs[z]))
          regime_v <- c(regime_v, sprintf("R%d -> R%d", j, i))
          est_v <- c(est_v, as.numeric(mat_j[z, i]))
          se_v <- c(se_v, if (!is.null(se_j)) as.numeric(se_j[z, i]) else NA_real_)
        }
      }
    }
  }

  stat_v <- ifelse(is.finite(se_v) & se_v > 0, est_v / se_v, NA_real_)
  p_v <- ifelse(is.finite(stat_v), 2 * (1 - stats::pt(abs(stat_v), df = df_res)), NA_real_)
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

# Reconstruct parameter spec (including any fixed const_coeff detected from zero SEs)
ms_reconstruct_spec_uni <- function(object) {
  k <- as.integer(object@k)
  n_S <- as.integer(object@sizeModel$n_S)
  n_nS <- as.integer(object@sizeModel$n_nS)
  dist <- object@distrib
  switching_sigma <- if (is.null(object@sizeModel$switching_sigma)) TRUE else isTRUE(object@sizeModel$switching_sigma)
  switching_dist <- if (is.null(object@sizeModel$switching_dist)) TRUE else isTRUE(object@sizeModel$switching_dist)
  n_z <- if (isTRUE(object@sizeModel$has_tvtp)) as.integer(object@sizeModel$n_z) else 0L
  z_names <- if (n_z > 0L && !is.null(object@tvtp_indep)) colnames(object@tvtp_indep) else NULL

  spec <- build_param_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    n_z = n_z, z_names = z_names
  )
  if (spec$n_free == nrow(object@vcov)) {
    return(spec)
  }

  # Detect fixed parameters from zero SEs in Coeff_Std
  cc <- list()
  cs <- object@Coeff_Std
  cf <- object@Coeff
  is_fixed <- function(se_vec) is.finite(se_vec) & se_vec == 0

  if (!is.null(cs$sigma)) {
    sig_se <- if (switching_sigma) as.numeric(cs$sigma[1L, ]) else as.numeric(cs$sigma[1L, 1L])
    sig_v <- if (switching_sigma) as.numeric(cf$sigma[1L, ]) else as.numeric(cf$sigma[1L, 1L])
    if (any(is_fixed(sig_se))) {
      sig_c <- rep(NA_real_, length(sig_se))
      sig_c[is_fixed(sig_se)] <- sig_v[is_fixed(sig_se)]
      cc$sigma <- sig_c
    }
  }
  if (n_nS > 0L && !is.null(cs$indep_nS)) {
    ns_se <- as.numeric(cs$indep_nS)
    if (any(is_fixed(ns_se))) {
      ns_c <- rep(NA_real_, n_nS)
      ns_c[is_fixed(ns_se)] <- as.numeric(cf$indep_nS)[is_fixed(ns_se)]
      cc$indep_nS <- ns_c
    }
  }
  if (!is.null(cs$indep_S)) {
    s_se <- cs$indep_S
    if (any(is_fixed(s_se))) {
      s_c <- matrix(NA_real_, nrow = n_S, ncol = k)
      s_c[is_fixed(s_se)] <- cf$indep_S[is_fixed(s_se)]
      cc$indep_S <- s_c
    }
  }
  bdist <- base_sym_dist(dist)
  if (bdist == "t" && !is.null(cs$v)) {
    dp_se <- if (switching_dist) as.numeric(cs$v[1L, ]) else as.numeric(cs$v[1L, 1L])
    dp_v <- if (switching_dist) as.numeric(cf$v[1L, ]) else as.numeric(cf$v[1L, 1L])
    if (any(is_fixed(dp_se))) {
      dp_c <- rep(NA_real_, length(dp_se))
      dp_c[is_fixed(dp_se)] <- dp_v[is_fixed(dp_se)]
      cc$v <- dp_c
    }
  } else if (bdist == "GED" && !is.null(cs$K)) {
    dp_se <- if (switching_dist) as.numeric(cs$K[1L, ]) else as.numeric(cs$K[1L, 1L])
    dp_v <- if (switching_dist) as.numeric(cf$K[1L, ]) else as.numeric(cf$K[1L, 1L])
    if (any(is_fixed(dp_se))) {
      dp_c <- rep(NA_real_, length(dp_se))
      dp_c[is_fixed(dp_se)] <- dp_v[is_fixed(dp_se)]
      cc$K <- dp_c
    }
  }
  if (is_skew_dist(dist) && !is.null(cs$skew)) {
    sk_se <- if (switching_dist) as.numeric(cs$skew[1L, ]) else as.numeric(cs$skew[1L, 1L])
    sk_v <- if (switching_dist) as.numeric(cf$skew[1L, ]) else as.numeric(cf$skew[1L, 1L])
    if (any(is_fixed(sk_se))) {
      sk_c <- rep(NA_real_, length(sk_se))
      sk_c[is_fixed(sk_se)] <- sk_v[is_fixed(sk_se)]
      cc$skew <- sk_c
    }
  }
  if (n_z == 0L && !is.null(cs$P)) {
    p_c <- matrix(NA_real_, nrow = k, ncol = k)
    has_p_fix <- FALSE
    for (j in seq_len(k)) {
      if (all(is_fixed(cs$P[, j]))) {
        p_c[, j] <- cf$P[, j]
        has_p_fix <- TRUE
      }
    }
    if (has_p_fix) cc$P <- p_c
  }

  tryCatch(
    build_param_spec(
      k = k, n_S = n_S, n_nS = n_nS, dist = dist,
      switching_sigma = switching_sigma,
      switching_dist = switching_dist,
      const_coeff = if (length(cc) > 0L) cc else NULL,
      n_z = n_z, z_names = z_names
    ),
    error = function(e) NULL
  )
}

# Delta-method constrained vcov matching coef(MS_Model) names
ms_vcov_constrained_uni <- function(object) {
  if (is.null(object@vcov)) {
    return(NULL)
  }
  spec <- ms_reconstruct_spec_uni(object)
  if (is.null(spec) || spec$n_free != nrow(object@vcov)) {
    return(NULL)
  }
  tbl <- ms_param_table_uni(object, include_P = TRUE, include_tvtp = TRUE)
  theta_hat <- pack_free_unconstrained(object@paramVec, spec)
  dist <- object@distrib
  k <- spec$k
  n_S <- spec$n_S
  n_nS <- spec$n_nS
  n_z <- spec$n_z

  coef_map_fn <- function(th) {
    raw_p <- unpack_free_unconstrained(th, spec)
    cf <- unpack_raw_params(raw_p, k = k, n_S = n_S, n_nS = n_nS, dist = dist, n_z = n_z)
    out <- numeric(0)
    if (n_nS > 0L) out <- c(out, as.numeric(cf$indep_nS))
    if (n_S > 0L) out <- c(out, as.numeric(t(cf$indep_S)))
    out <- c(out, as.numeric(cf$sigma[1L, ]))
    if (dist %in% c("t", "st") && !is.null(cf$v)) out <- c(out, as.numeric(cf$v[1L, ]))
    if (dist %in% c("GED", "sGED") && !is.null(cf$K)) out <- c(out, as.numeric(cf$K[1L, ]))
    if (dist %in% c("sNormal", "st", "sGED") && !is.null(cf$skew)) out <- c(out, as.numeric(cf$skew[1L, ]))
    if (n_z == 0L) {
      out <- c(out, as.numeric(cf$P))
    } else {
      out <- c(out, as.numeric(cf$tvtp_gamma))
    }
    out
  }

  J <- numerical_jacobian(theta_hat, coef_map_fn)
  V <- J %*% object@vcov %*% t(J)
  V <- 0.5 * (V + t(V))
  zero_rows <- rowSums(abs(J)) == 0
  if (any(zero_rows)) {
    V[zero_rows, ] <- 0
    V[, zero_rows] <- 0
  }
  rownames(V) <- colnames(V) <- tbl$term
  V
}

# Delta-method constrained vcov matching coef(MS_MV_Model) names
ms_vcov_constrained_mv <- function(object) {
  if (is.null(object@vcov)) {
    return(NULL)
  }
  theta_hat <- object@paramVec
  if (length(theta_hat) != nrow(object@vcov)) {
    return(NULL)
  }
  tbl <- ms_param_table_mv(object, include_P = TRUE, include_tvtp = TRUE)
  k <- as.integer(object@k)
  nEq <- as.integer(object@nEq)
  n_S <- as.integer(object@sizeModel$n_S)
  n_nS <- as.integer(object@sizeModel$n_nS)
  diag_cov <- isTRUE(object@diag_cov)
  dist <- object@distrib
  n_z <- if (isTRUE(object@sizeModel$has_tvtp)) as.integer(object@sizeModel$n_z) else 0L

  coef_map_fn <- function(th) {
    cf <- mv_unpack_unconstrained(th, k, nEq, n_S, n_nS, diag_cov, dist = dist, n_z = n_z)
    out <- numeric(0)
    for (eq in seq_len(nEq)) {
      if (n_nS[eq] > 0L) out <- c(out, as.numeric(cf$indep_nS[[eq]]))
      if (n_S[eq] > 0L) out <- c(out, as.numeric(t(cf$indep_S[[eq]])))
    }
    if (identical(dist, "t") && !is.null(cf$v)) {
      out <- c(out, as.numeric(cf$v[1L, ]))
    }
    if (n_z == 0L) {
      out <- c(out, as.numeric(cf$P))
    } else {
      out <- c(out, as.numeric(cf$tvtp_gamma))
    }
    out
  }

  J <- numerical_jacobian(theta_hat, coef_map_fn)
  V <- J %*% object@vcov %*% t(J)
  V <- 0.5 * (V + t(V))
  rownames(V) <- colnames(V) <- tbl$term
  V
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

# ---- Exported Clean Accessors ----

#' Extract Structured Parameters from a Fitted Markov Switching Model
#'
#' Returns the structured parameter list (`object@Coeff`) containing regime
#' coefficients, scale/covariance matrices, distribution parameters, and
#' transition probabilities. Use [stats::coef()] for a flat named numeric vector.
#'
#' @param object An [MS_Model] or [MS_MV_Model] object.
#'
#' @return A named list of estimated model parameters.
#' @seealso [MS_Model-methods], [ms_probs()], [ms_transition()], [ms_durations()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
#' ms_params(fit)
ms_params <- function(object) {
  if (!S7::S7_inherits(object, MS_BaseModel)) {
    cli::cli_abort("{.arg object} must be an {.cls MS_Model} or {.cls MS_MV_Model} object.")
  }
  object@Coeff
}

#' Extract Regime Probabilities from a Fitted or Filtered Model
#'
#' Convenience accessor returning the `T x k` matrix of smoothed, filtered, or
#' 1-step-ahead predicted state probabilities without accessing S7 `@` slots
#' directly.
#'
#' @param object An [MS_Model], [MS_MV_Model], or `"ms_filter"` object.
#' @param type Character specifying which probabilities to extract: `"smooth"`
#'   (default, full-sample Kim-smoothed probabilities), `"filtered"` (real-time),
#'   or `"predicted"` (1-step-ahead ex-ante).
#'
#' @return A numeric matrix (`nr x k`) of regime probabilities with column names
#'   `Regime 1`, ..., `Regime k`.
#' @seealso [ms_transition()], [ms_durations()], [ms_viterbi()], [ms_filter()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
#' head(ms_probs(fit, type = "smooth"))
ms_probs <- function(object, type = c("smooth", "filtered", "predicted")) {
  type <- match.arg(type)
  if (inherits(object, "ms_filter")) {
    mat <- switch(type,
      smooth = object$smoothProb,
      filtered = object$filtProb,
      predicted = object$predProb
    )
    k <- as.integer(object$k)
  } else if (S7::S7_inherits(object, MS_BaseModel)) {
    mat <- switch(type,
      smooth = object@smoothProb,
      filtered = object@filtProb,
      predicted = object@predProb
    )
    k <- as.integer(object@k)
  } else {
    cli::cli_abort("{.arg object} must be an {.cls MS_Model}, {.cls MS_MV_Model}, or {.cls ms_filter} object.")
  }
  if (is.null(mat)) {
    cli::cli_abort("{.val {type}} probabilities are not stored on this object.")
  }
  if (is.null(colnames(mat))) {
    colnames(mat) <- sprintf("Regime %d", seq_len(k))
  }
  mat
}

#' Extract the Transition Probability Matrix
#'
#' Returns the `k x k` column-stochastic transition probability matrix `P`
#' (where entry `(i, j)` is \eqn{\Pr(S_t = i \mid S_{t-1} = j)}), or the
#' time-specific transition matrix `P_t[, , time]` for TVTP models.
#'
#' @param object An [MS_Model], [MS_MV_Model], [MS_Simul], or [MS_MV_Simul] object.
#' @param time Optional integer time index `t` for TVTP models; when `NULL`
#'   (default), returns the constant (or sample-average) transition matrix `P`.
#'
#' @return A `k x k` numeric matrix with row/column names `To R1..Rk` and
#'   `From R1..Rk`.
#' @seealso [ms_probs()], [ms_durations()], [ms_params()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
#' ms_transition(fit)
ms_transition <- function(object, time = NULL) {
  is_model <- S7::S7_inherits(object, MS_BaseModel)
  is_sim <- S7::S7_inherits(object, MS_Simul) || S7::S7_inherits(object, MS_MV_Simul)
  if (!is_model && !is_sim) {
    cli::cli_abort("{.arg object} must be an {.cls MS_Model}, {.cls MS_MV_Model}, {.cls MS_Simul}, or {.cls MS_MV_Simul} object.")
  }
  k <- as.integer(object@k)
  if (!is.null(time)) {
    if (is.null(object@Coeff$P_t)) {
      cli::cli_abort("{.arg time} is only supported for models with time-varying transition probabilities (TVTP).")
    }
    time <- as.integer(time)
    n_t <- dim(object@Coeff$P_t)[3L]
    if (length(time) != 1L || time < 1L || time > n_t) {
      cli::cli_abort("{.arg time} must be a single integer between 1 and {n_t}.")
    }
    P <- object@Coeff$P_t[, , time]
  } else {
    P <- object@Coeff$P
  }
  rownames(P) <- sprintf("To R%d", seq_len(k))
  colnames(P) <- sprintf("From R%d", seq_len(k))
  P
}

#' Extract Expected Regime Durations
#'
#' Returns the named numeric vector of expected regime durations
#' \eqn{E[D_i] = 1 / (1 - p_{ii})} for a fitted Markov switching model.
#'
#' @param object An [MS_Model] or [MS_MV_Model] object.
#'
#' @return A named numeric vector of length `k`.
#' @seealso [ms_transition()], [ms_probs()], [ms_params()]
#' @export
#' @examples
#' data(sp500_monthly)
#' fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2)
#' ms_durations(fit)
ms_durations <- function(object) {
  if (!S7::S7_inherits(object, MS_BaseModel)) {
    cli::cli_abort("{.arg object} must be an {.cls MS_Model} or {.cls MS_MV_Model} object.")
  }
  stats::setNames(as.numeric(object@stateDur), sprintf("Regime %d", seq_len(as.integer(object@k))))
}

# ---- S7 methods for MS_Model ----

#' Methods for `MS_Model` Objects
#'
#' Standard S7 methods for printing, summarizing, extracting model quantities,
#' predicting, updating, simulating, comparing, plotting, and tidying fitted
#' [MS_Model] objects.
#'
#' @param x,object An [MS_Model] object.
#' @param as_list Logical for `coef()`: if `FALSE` (default), returns a named
#'   numeric vector of estimated parameters matching `confint()` and `vcov()`;
#'   if `TRUE`, returns the structured parameter list `object@Coeff` (equivalent
#'   to [ms_params()]).
#' @param space Character for `vcov()`: `"constrained"` (default) returns the
#'   named Delta-method variance-covariance matrix in the parameter space of
#'   `coef()`; `"unconstrained"` returns the raw optimizer covariance matrix
#'   `object@vcov`.
#' @param parm Optional character or integer subset of parameters for `confint()`.
#' @param level Confidence level for `confint()` (default `0.95`).
#' @param newdata Optional matrix or data frame of new explanatory variables for
#'   `predict()`. May be omitted for MS-AR models fitted with [ms_var_fit()].
#' @param n_ahead Integer number of forecast steps ahead (default `1L`).
#' @param type For `fitted()`: `"filtered"` (default), `"predicted"` (1-step-ahead),
#'   or `"smoothed"`. For `residuals()`: `"response"` (default), `"predicted"`,
#'   or `"standardized"`. For `autoplot()`: `"smooth"` (default), `"filtered"`,
#'   or `"regimes"` (series with shaded high-probability regime bands).
#' @param regime Integer regime index to shade when `autoplot(..., type = "regimes")`
#'   (default `1L`).
#' @param threshold Probability threshold in `(0, 1)` used to shade regime spans
#'   when `autoplot(..., type = "regimes")` (default `0.5`).
#' @param which Integer vector of plot panels for base `plot()` (subset of
#'   `1:4`: `1` = filtered probabilities, `2` = smoothed probabilities,
#'   `3` = conditional mean, `4` = conditional standard deviation).
#' @param conf.int Logical for `generics::tidy()`: include Wald confidence
#'   intervals? Default `FALSE`.
#' @param conf.level Confidence level for `generics::tidy(..., conf.int = TRUE)`
#'   (default `0.95`).
#' @param include_P Logical for `generics::tidy()`: include transition
#'   probabilities `P[i|j]`? Default `FALSE`.
#' @param include_tvtp Logical for `generics::tidy()`: include TVTP logit
#'   coefficients (when present)? Default `FALSE`.
#' @param formula. Optional updated formula for `update()`.
#' @param evaluate Logical for `update()`: evaluate the updated call (`TRUE`,
#'   default) or return the unevaluated call (`FALSE`).
#' @param nsim Integer number of simulated series for `simulate()` (default `1`).
#' @param seed Optional integer random seed for `simulate()`.
#' @param ... Additional arguments passed to underlying methods (e.g.
#'   [ms_forecast()] or `anova()`).
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `summary()` returns an [MS_Model_Summary] object (whose `print()` displays
#'   the full parameter inference table).
#' - `dim()` returns a named numeric vector `c(nr, nParameter, k)`.
#' - `coef()` returns a named numeric vector (or structured list if `as_list = TRUE`).
#' - `vcov()` returns a named variance-covariance matrix (or `NULL` if unavailable).
#' - `confint()` returns a numeric matrix with lower and upper confidence limits.
#' - `sigma()` returns a named numeric vector of regime scale parameters.
#' - `formula()` and `terms()` return the model formula / `terms` object (or `NULL`).
#' - `update()` re-fits the model with modified arguments (or returns the call).
#' - `anova()` returns an `"anova"` data frame comparing nested models.
#' - `simulate()` returns a data frame of `nsim` simulated response series.
#' - `logLik()` returns an object of class `"logLik"`.
#' - `AIC()`, `BIC()`, and `nobs()` return numeric/integer scalars.
#' - `fitted()` and `residuals()` return numeric vectors.
#' - `predict()` returns an `"ms_forecast"` object from [ms_forecast()].
#' - `autoplot()` returns a `ggplot2` object.
#' - `tidy()`, `glance()`, and `augment()` return data frames.
#'
#' @seealso [ms_fit()], [MS_Model], [ms_params()], [ms_probs()],
#'   [ms_transition()], [ms_durations()], [ms_forecast()]
#' @examples
#' data(sp500_monthly)
#' fit <- ms_fit(ret ~ 1, data = sp500_monthly[1:120, ], k = 2, sort_regimes = "sigma")
#' print(fit)
#' summary(fit)
#' coef(fit)
#' confint(fit)
#' @name MS_Model-methods
NULL

.ext_print <- S7::new_external_generic("base", "print", "x")
.ext_plot <- S7::new_external_generic("base", "plot", "x")

# Concise print() for MS_Model (full inference table lives in summary())
S7::method(.ext_print, MS_Model) <- function(x, ...) {
  k <- x@k
  distrib <- x@distrib
  nr <- x@sizeModel$nr
  ll <- stats::logLik(x)
  rcm_val <- ms_rcm(x)
  dur_str <- paste(sprintf("R%d = %.2f", seq_along(x@stateDur), x@stateDur), collapse = ", ")
  title_str <- if (isTRUE(x@sizeModel$is_var)) {
    ar_type <- if (!is.null(x@sizeModel$ar_type)) x@sizeModel$ar_type else "MSI"
    sprintf("Markov Switching %s-AR(%d) Model", ar_type, x@sizeModel$n_lag)
  } else {
    "Markov Switching Regression Model"
  }

  lines <- cli::cli_fmt({
    cli::cli_h1("{title_str} ({.cls MS_Model})")
    if (!is.null(x@call)) {
      cli::cli_text("Call: {.code {deparse1(x@call)}}")
    }
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {k}} | Distribution: {.val {distrib}} | Parameters: {.val {x@nParameter}}",
      "*" = "Log-Likelihood: {.val {round(as.numeric(ll), 4)}} | AIC: {.val {round(stats::AIC(ll), 4)}} | BIC: {.val {round(stats::BIC(ll), 4)}} | RCM: {.val {round(rcm_val, 2)}}",
      "*" = "Expected regime durations: {dur_str} periods"
    ))
    cli::cli_text("{.emph Use {.fn summary} for parameter estimates, standard errors, and transition matrix.}")
  })

  cli::cat_line(lines)
  invisible(x)
}

S7::method(summary, MS_Model) <- function(object, ...) {
  ll <- stats::logLik(object)
  col_names <- if (!is.null(object@indep) && !is.null(colnames(object@indep))) {
    colnames(object@indep)
  } else {
    NULL
  }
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
    stateDur = object@stateDur,
    RCM = ms_rcm(object),
    optimizer = object@optimizer,
    std_method = object@std_method,
    sizeModel = object@sizeModel,
    col_names = col_names,
    nEq = 1,
    is_mv = FALSE,
    call = object@call
  )
}

# Full inference report for MS_Model_Summary (both univariate and multivariate)
S7::method(.ext_print, MS_Model_Summary) <- function(x, ...) {
  k <- as.integer(x@k)
  distrib <- x@distrib
  Coeff <- x@Coeff
  Coeff_Std <- x@Coeff_Std
  stateDur <- x@stateDur
  nr <- x@nobs
  df_res <- max(1, nr - x@nParameter)
  has_se <- length(Coeff_Std) > 0L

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

  if (isTRUE(x@is_mv)) {
    nEq <- as.integer(x@nEq)
    cov_label <- if (isTRUE(x@diag_cov)) "Diagonal" else "Full"
    title_str <- if (isTRUE(x@sizeModel$is_var)) {
      sprintf("Markov Switching VAR(%d) Summary", x@sizeModel$n_lag)
    } else {
      "Multivariate Markov Switching Regression Summary"
    }
    eq_names <- if (!is.null(x@sizeModel$eq_names)) x@sizeModel$eq_names else sprintf("Equation %d", seq_len(nEq))

    lines <- cli::cli_fmt({
      cli::cli_h1("{title_str}")
      if (!is.null(x@call)) {
        cli::cli_text("Call: {.code {deparse1(x@call)}}")
      }
      if (identical(as.integer(x@convergence), 0L)) {
        cli::cli_alert_success("Optimization converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}}, SE = {.val {x@std_method}})")
      } else {
        cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
      }
      rcm_str <- if (is.finite(x@RCM)) sprintf(" | RCM: %.2f", x@RCM) else ""
      cli::cli_bullets(c(
        "*" = "Observations: {.val {nr}} | Equations: {.val {nEq}} | Regimes: {.val {k}} | Distribution: {.val {distrib}} | Covariance: {.val {cov_label}}",
        "*" = "Parameters: {.val {x@nParameter}} | Log-Likelihood: {.val {round(x@logLik, 4)}} | AIC: {.val {round(x@AIC, 4)}} | BIC: {.val {round(x@BIC, 4)}}{rcm_str}"
      ))

      if (!is.null(x@sizeModel$S)) {
        cli::cli_h2("Regression Coefficients")
        for (eq in seq_len(nEq)) {
          cli::cli_text("{.strong {eq_names[eq]}}")
          S_eq <- x@sizeModel$S[[eq]]
          s_idx <- which(S_eq == 1)
          ns_idx <- which(S_eq == 0)
          cn <- if (!is.null(x@indep_names) && length(x@indep_names) >= eq) x@indep_names[[eq]] else NULL
          clab <- function(idx) if (!is.null(cn) && nzchar(cn[idx])) cn[idx] else sprintf("Column %d", idx)

          if (length(ns_idx) > 0L) {
            ns_items <- vapply(seq_along(ns_idx), function(i) {
              se_val <- if (has_se) Coeff_Std$indep_nS[[eq]][i, 1L] else NA_real_
              sprintf("%s (non-switching): %s", clab(ns_idx[i]), fmt_est(Coeff$indep_nS[[eq]][i, 1L], se_val))
            }, character(1))
            names(ns_items) <- rep("*", length(ns_items))
            cli::cli_bullets(ns_items)
          }
          if (length(s_idx) > 0L) {
            for (i in seq_along(s_idx)) {
              b_items <- vapply(seq_len(k), function(j) {
                se_val <- if (has_se) Coeff_Std$indep_S[[eq]][i, j] else NA_real_
                sprintf("%s [R%d]: %s", clab(s_idx[i]), j, fmt_est(Coeff$indep_S[[eq]][i, j], se_val))
              }, character(1))
              names(b_items) <- rep("*", length(b_items))
              cli::cli_bullets(b_items)
            }
          }
        }
      }

      if (!is.null(Coeff$covMat)) {
        cli::cli_h2("Regime Covariance Matrices")
        for (j in seq_len(k)) {
          cli::cli_text("{.strong Regime {j}}")
          cli::cli_verbatim(utils::capture.output(print(round(Coeff$covMat[[j]], 5))))
        }
      }

      if (identical(distrib, "t") && !is.null(Coeff$v)) {
        cli::cli_h2("Multivariate Student-t Degrees of Freedom")
        v_items <- vapply(seq_len(k), function(j) {
          se_v <- if (has_se && !is.null(Coeff_Std$v)) Coeff_Std$v[1L, j] else NA_real_
          sprintf("Regime %d (v): %s", j, fmt_est(Coeff$v[1L, j], se_v, show_p = FALSE))
        }, character(1))
        names(v_items) <- rep("*", length(v_items))
        cli::cli_bullets(v_items)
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

      if (!isTRUE(x@sizeModel$has_tvtp) && has_se && !is.null(Coeff_Std$P) && any(is.finite(Coeff_Std$P))) {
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
    return(invisible(x))
  }

  # Univariate summary
  n_S <- x@sizeModel$n_S
  n_nS <- x@sizeModel$n_nS
  S_S <- x@sizeModel$S_S
  S_nS <- x@sizeModel$S_nS
  col_names <- x@col_names
  col_label <- function(idx) {
    if (!is.null(col_names) && length(col_names) >= idx && nzchar(col_names[idx])) {
      sprintf("%s (col %d)", col_names[idx], idx)
    } else {
      sprintf("Column %d", idx)
    }
  }

  bdist <- base_sym_dist(distrib)
  has_skew <- is_skew_dist(distrib)

  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Regression Summary")
    if (!is.null(x@call)) {
      cli::cli_text("Call: {.code {deparse1(x@call)}}")
    }
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Optimization converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}}, SE = {.val {x@std_method}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    rcm_str <- if (is.finite(x@RCM)) sprintf(" | RCM: %.2f", x@RCM) else ""
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {k}} | Distribution: {.val {distrib}} | Parameters: {.val {x@nParameter}}",
      "*" = "Log-Likelihood: {.val {round(x@logLik, 4)}} | AIC: {.val {round(x@AIC, 4)}} | BIC: {.val {round(x@BIC, 4)}}{rcm_str}"
    ))

    if (!is.null(n_nS)) {
      cli::cli_h2("Non-Switching Parameters")
      if (n_nS == 0L) {
        cli::cli_alert_info("No non-switching parameters in this model.")
      } else {
        ns_items <- vapply(seq_len(n_nS), function(i) {
          se_v <- if (has_se && !is.null(Coeff_Std$indep_nS)) Coeff_Std$indep_nS[i] else NA_real_
          sprintf("%s: %s", col_label(S_nS[i]), fmt_est(Coeff$indep_nS[i], se_v))
        }, character(1))
        names(ns_items) <- rep("*", length(ns_items))
        cli::cli_bullets(ns_items)
      }
    }

    cli::cli_h2("Switching Parameters")
    for (i in seq_len(k)) {
      cli::cli_text("{.strong Regime {i}}")
      sig_se <- if (has_se && !is.null(Coeff_Std$sigma)) Coeff_Std$sigma[i] else NA_real_
      items <- c("*" = sprintf("Sigma: %s", fmt_est(Coeff$sigma[i], sig_se, show_p = FALSE)))
      if (bdist == "t" && !is.null(Coeff$v)) {
        v_se <- if (has_se && !is.null(Coeff_Std$v)) Coeff_Std$v[i] else NA_real_
        items <- c(items, "*" = sprintf("Degrees of freedom (v): %s", fmt_est(Coeff$v[i], v_se, show_p = FALSE)))
      } else if (bdist == "GED" && !is.null(Coeff$K)) {
        k_se <- if (has_se && !is.null(Coeff_Std$K)) Coeff_Std$K[i] else NA_real_
        items <- c(items, "*" = sprintf("GED shape (K): %s", fmt_est(Coeff$K[i], k_se, show_p = FALSE)))
      }
      if (has_skew && !is.null(Coeff$skew)) {
        sk_se <- if (has_se && !is.null(Coeff_Std$skew)) Coeff_Std$skew[i] else NA_real_
        items <- c(items, "*" = sprintf("Skewness (xi): %s", fmt_est(Coeff$skew[i], sk_se, show_p = FALSE)))
      }
      cli::cli_bullets(items)
    }

    if (!is.null(n_S) && n_S > 0L) {
      for (i in seq_len(n_S)) {
        cli::cli_text("{.strong {col_label(S_S[i])}}")
        b_items <- vapply(seq_len(k), function(j) {
          se_v <- if (has_se && !is.null(Coeff_Std$indep_S)) Coeff_Std$indep_S[i, j] else NA_real_
          sprintf("Regime %d: %s", j, fmt_est(Coeff$indep_S[i, j], se_v))
        }, character(1))
        names(b_items) <- rep("*", length(b_items))
        cli::cli_bullets(b_items)
      }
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

    if (!isTRUE(x@sizeModel$has_tvtp) && has_se && !is.null(Coeff_Std$P) && any(is.finite(Coeff_Std$P))) {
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

S7::method(dim, MS_Model) <- function(x) {
  c(nr = x@sizeModel$nr, nParameter = x@nParameter, k = x@k)
}

S7::method(coef, MS_Model) <- function(object, as_list = FALSE, ...) {
  if (isTRUE(as_list)) {
    return(object@Coeff)
  }
  tbl <- ms_param_table_uni(object, include_P = TRUE, include_tvtp = TRUE)
  stats::setNames(tbl$estimate, tbl$term)
}

S7::method(vcov, MS_Model) <- function(object, space = c("constrained", "unconstrained"), ...) {
  space <- match.arg(space)
  if (is.null(object@vcov)) {
    return(NULL)
  }
  if (space == "unconstrained") {
    return(object@vcov)
  }
  ms_vcov_constrained_uni(object)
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
    cli::cli_abort("Predicted probabilities and regressors are required for {.arg type} = {.val {type}}.")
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
  tbl <- ms_param_table_uni(object, include_P = TRUE, include_tvtp = TRUE)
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

S7::method(.ext_plot, MS_Model) <- function(x, which = 1:4, ...) {
  which <- sort(unique(as.integer(which)))
  if (length(which) == 0L || any(!(which %in% 1:4))) {
    cli::cli_abort("{.arg which} must be a non-empty subset of {.val {1:4}}.")
  }
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))
  t_ax <- ms_time_axis(x)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  n_p <- length(which)
  if (n_p == 1L) {
    graphics::par(mfrow = c(1, 1))
  } else if (n_p == 2L) {
    graphics::par(mfrow = c(2, 1))
  } else {
    graphics::par(mfrow = c(2, 2))
  }

  if (1L %in% which) {
    graphics::matplot(
      x = t_ax, y = x@filtProb,
      xlab = "Time", ylab = "Filtered Probabilities",
      type = "l", lty = 1, col = col
    )
    graphics::title("Filtered Probabilities for each State")
    graphics::legend("topright", state_labels, col = col, lty = 1)
  }
  if (2L %in% which) {
    graphics::matplot(
      x = t_ax, y = x@smoothProb,
      xlab = "Time", ylab = "Smoothed Probabilities",
      type = "l", lty = 1, col = col
    )
    graphics::title("Smoothed Probabilities")
    graphics::legend("topright", state_labels, col = col, lty = 1)
  }
  if (3L %in% which) {
    graphics::plot(
      x = t_ax, y = as.numeric(x@condMean),
      xlab = "Time", ylab = "Fitted Conditional Mean",
      type = "l"
    )
    graphics::title("Fitted Conditional Mean")
  }
  if (4L %in% which) {
    graphics::plot(
      x = t_ax, y = as.numeric(x@condStd),
      xlab = "Time", ylab = "Conditional Standard Deviation",
      type = "l"
    )
    graphics::title("Fitted Conditional Standard Deviation")
  }

  invisible(x)
}

# ---- S7 methods for MS_Simul ----

#' Methods for `MS_Simul` Objects
#'
#' Standard S7 methods for printing, inspecting dimensions, and plotting
#' simulated [MS_Simul] objects.
#'
#' @param x,object An [MS_Simul] object.
#' @param ... Additional arguments (currently unused).
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `dim()` returns a named numeric vector `c(nr, nIndep, k)`.
#' - `autoplot()` returns a `ggplot2` object.
#'
#' @seealso [ms_simulate()], [MS_Simul], [MS_Model-methods]
#' @name MS_Simul-methods
NULL

S7::method(.ext_print, MS_Simul) <- function(x, ...) {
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
  bdist <- base_sym_dist(distrib)
  has_skew <- is_skew_dist(distrib)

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
      if (bdist == "t" && !is.null(Coeff$v)) {
        items <- c(items, "*" = sprintf("Degrees of freedom (v): %.4f", Coeff$v[i]))
      } else if (bdist == "GED" && !is.null(Coeff$K)) {
        items <- c(items, "*" = sprintf("GED shape (K): %.4f", Coeff$K[i]))
      }
      if (has_skew && !is.null(Coeff$skew)) {
        items <- c(items, "*" = sprintf("Skewness (xi): %.4f", Coeff$skew[i]))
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

S7::method(.ext_plot, MS_Simul) <- function(x, ...) {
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
      cli::cli_abort("{.arg regime} must be between 1 and {k}.")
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
    ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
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
    ggplot2::scale_colour_manual(values = ms_state_colors(as.integer(object@k))) +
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

S7::method(.ext_tidy, MS_Model) <- function(x, conf.int = FALSE, conf.level = 0.95,
                                            include_P = FALSE, include_tvtp = FALSE, ...) {
  tbl <- ms_param_table_uni(x, include_P = include_P, include_tvtp = include_tvtp)
  if (isTRUE(conf.int)) {
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    tbl$conf.low <- tbl$estimate - z * tbl$std.error
    tbl$conf.high <- tbl$estimate + z * tbl$std.error
  }
  tbl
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

S7::method(.ext_tidy, MS_MV_Model) <- function(x, conf.int = FALSE, conf.level = 0.95,
                                               include_P = FALSE, include_tvtp = FALSE, ...) {
  tbl <- ms_param_table_mv(x, include_P = include_P, include_tvtp = include_tvtp)
  if (isTRUE(conf.int)) {
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    tbl$conf.low <- tbl$estimate - z * tbl$std.error
    tbl$conf.high <- tbl$estimate + z * tbl$std.error
  }
  tbl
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
    distrib = x@distrib,
    diag_cov = x@diag_cov,
    rcm = ms_rcm(x),
    convergence = x@convergence,
    stringsAsFactors = FALSE
  )
}

S7::method(.ext_augment, MS_MV_Model) <- function(x, ...) {
  nEq <- as.integer(x@nEq)
  eq_names <- if (!is.null(x@sizeModel$eq_names)) x@sizeModel$eq_names else sprintf("Eq%d", seq_len(nEq))
  df <- data.frame(
    .time = ms_time_axis(x),
    .state = apply(x@smoothProb, 1L, which.max)
  )
  resid_mat <- x@dep - x@condMean
  for (eq in seq_len(nEq)) {
    nm <- eq_names[eq]
    df[[sprintf(".dep_%s", nm)]] <- as.numeric(x@dep[, eq])
    df[[sprintf(".fitted_%s", nm)]] <- as.numeric(x@condMean[, eq])
    df[[sprintf(".resid_%s", nm)]] <- as.numeric(resid_mat[, eq])
  }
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
#' @param as_list Logical for `coef()`: if `FALSE` (default), returns a named
#'   numeric vector of estimated parameters; if `TRUE`, returns `object@Coeff`.
#' @param space Character for `vcov()`: `"constrained"` (default) returns the
#'   named Delta-method variance-covariance matrix matching `coef()`;
#'   `"unconstrained"` returns `object@vcov`.
#' @param parm Optional subset of parameters for `confint()`.
#' @param level Confidence level for `confint()` (default `0.95`).
#' @param newdata Optional list of matrices (or single matrix) of new explanatory
#'   variables. May be omitted for MS-VAR models fitted with [ms_var_fit()].
#' @param n_ahead Integer forecast horizon (default `1L`).
#' @param type For `fitted()`: `"filtered"`, `"predicted"`, or `"smoothed"`.
#'   For `residuals()`: `"response"`, `"predicted"`, or `"standardized"`.
#'   For `autoplot()`: `"smooth"`, `"filtered"`, or `"regimes"`.
#' @param regime Integer regime index to shade when `autoplot(..., type = "regimes")`
#'   (default `1L`).
#' @param threshold Probability threshold for regime shading (default `0.5`).
#' @param which Integer vector of plot panels for base `plot()` (subset of
#'   `1:2`: `1` = filtered probabilities, `2` = smoothed probabilities).
#' @param conf.int Logical for `generics::tidy()`: include Wald confidence
#'   intervals? Default `FALSE`.
#' @param conf.level Confidence level for `generics::tidy(..., conf.int = TRUE)`
#'   (default `0.95`).
#' @param include_P Logical for `generics::tidy()`: include transition
#'   probabilities `P[i|j]`? Default `FALSE`.
#' @param include_tvtp Logical for `generics::tidy()`: include TVTP logit
#'   coefficients? Default `FALSE`.
#' @param evaluate Logical for `update()` (default `TRUE`).
#' @param nsim Integer number of simulated series for `simulate()` (default `1`).
#' @param seed Optional integer random seed for `simulate()`.
#' @param ... Additional arguments passed to underlying methods.
#'
#' @return
#' - `print()` and `plot()` return `x` invisibly.
#' - `summary()` returns an [MS_Model_Summary] object (whose `print()` displays
#'   the full multivariate inference table).
#' - `dim()` returns a named numeric vector `c(nr, nEq, nParameter, k)`.
#' - `coef()` returns a named numeric vector (or structured list if `as_list = TRUE`).
#' - `vcov()` returns a named variance-covariance matrix (or `NULL`).
#' - `confint()` returns a numeric matrix with lower and upper confidence limits.
#' - `sigma()` returns a `k x nEq` matrix of regime error standard deviations.
#' - `update()` re-fits the model with modified arguments (or returns the call).
#' - `anova()` returns an `"anova"` data frame comparing nested models.
#' - `simulate()` returns a named list of `nsim` simulated `nr x nEq` matrices.
#' - `logLik()` returns an object of class `"logLik"`.
#' - `AIC()`, `BIC()`, and `nobs()` return numeric/integer scalars.
#' - `fitted()` and `residuals()` return numeric matrices (`nr x nEq`).
#' - `predict()` returns an `"ms_forecast"` object from [ms_forecast()].
#' - `autoplot()` returns a `ggplot2` object.
#' - `tidy()`, `glance()`, and `augment()` return data frames.
#'
#' @seealso [ms_fit_mv()], [ms_var_fit()], [MS_MV_Model], [MS_MV_Simul],
#'   [ms_params()], [ms_probs()], [ms_transition()], [ms_durations()]
#' @name MS_MV-methods
NULL

# Concise print() for MS_MV_Model (full inference table lives in summary())
S7::method(.ext_print, MS_MV_Model) <- function(x, ...) {
  ll <- stats::logLik(x)
  rcm_val <- ms_rcm(x)
  cov_label <- if (isTRUE(x@diag_cov)) "Diagonal" else "Full"
  dur_str <- paste(sprintf("R%d = %.2f", seq_along(x@stateDur), x@stateDur), collapse = ", ")
  title_str <- if (isTRUE(x@sizeModel$is_var)) {
    sprintf("Markov Switching VAR(%d) Model", x@sizeModel$n_lag)
  } else {
    "Multivariate Markov Switching Regression Model"
  }

  lines <- cli::cli_fmt({
    cli::cli_h1("{title_str} ({.cls MS_MV_Model})")
    if (!is.null(x@call)) {
      cli::cli_text("Call: {.code {deparse1(x@call)}}")
    }
    if (identical(as.integer(x@convergence), 0L)) {
      cli::cli_alert_success("Converged (code {.val {x@convergence}}, optimizer = {.val {x@optimizer}})")
    } else {
      cli::cli_alert_warning("Optimization ended with convergence code {.val {x@convergence}}")
    }
    cli::cli_bullets(c(
      "*" = "Observations: {.val {x@sizeModel$nr}} | Equations: {.val {x@nEq}} | Regimes: {.val {x@k}} | Distribution: {.val {x@distrib}} | Covariance: {.val {cov_label}}",
      "*" = "Parameters: {.val {x@nParameter}} | Log-Likelihood: {.val {round(as.numeric(ll), 4)}} | AIC: {.val {round(stats::AIC(ll), 4)}} | BIC: {.val {round(stats::BIC(ll), 4)}} | RCM: {.val {round(rcm_val, 2)}}",
      "*" = "Expected regime durations: {dur_str} periods"
    ))
    cli::cli_text("{.emph Use {.fn summary} for full regression coefficients, covariance matrices, and transition matrix.}")
  })
  cli::cat_line(lines)
  invisible(x)
}

S7::method(summary, MS_MV_Model) <- function(object, ...) {
  ll <- stats::logLik(object)
  indep_names <- lapply(object@indep, colnames)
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
    stateDur = object@stateDur,
    RCM = ms_rcm(object),
    optimizer = object@optimizer,
    std_method = object@std_method,
    sizeModel = object@sizeModel,
    indep_names = indep_names,
    nEq = object@nEq,
    diag_cov = object@diag_cov,
    is_mv = TRUE,
    call = object@call
  )
}

S7::method(dim, MS_MV_Model) <- function(x) {
  c(nr = x@sizeModel$nr, nEq = x@nEq, nParameter = x@nParameter, k = x@k)
}

S7::method(coef, MS_MV_Model) <- function(object, as_list = FALSE, ...) {
  if (isTRUE(as_list)) {
    return(object@Coeff)
  }
  tbl <- ms_param_table_mv(object, include_P = TRUE, include_tvtp = TRUE)
  stats::setNames(tbl$estimate, tbl$term)
}

S7::method(vcov, MS_MV_Model) <- function(object, space = c("constrained", "unconstrained"), ...) {
  space <- match.arg(space)
  if (is.null(object@vcov)) {
    return(NULL)
  }
  if (space == "unconstrained") {
    return(object@vcov)
  }
  ms_vcov_constrained_mv(object)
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
  v_vec <- if (identical(object@distrib, "t") && !is.null(object@Coeff$v)) as.numeric(object@Coeff$v) else NULL
  mv_mixture_moments(W, cond_means, object@Coeff$covMat, object@nEq, v_vec = v_vec)$mean
}

S7::method(residuals, MS_MV_Model) <- function(object, type = c("response", "predicted", "standardized"), ...) {
  type <- match.arg(type)
  if (type == "response") {
    return(object@dep - object@condMean)
  }
  if (is.null(object@predProb)) {
    cli::cli_abort("Predicted probabilities {.field predProb} are required for {.arg type} = {.val {type}}.")
  }
  cond_means <- ms_mv_state_means(object)
  v_vec <- if (identical(object@distrib, "t") && !is.null(object@Coeff$v)) as.numeric(object@Coeff$v) else NULL
  pred_mom <- mv_mixture_moments(object@predProb, cond_means, object@Coeff$covMat, object@nEq, v_vec = v_vec)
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
  tbl <- ms_param_table_mv(object, include_P = TRUE, include_tvtp = TRUE)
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

S7::method(.ext_plot, MS_MV_Model) <- function(x, which = 1:2, ...) {
  which <- sort(unique(as.integer(which)))
  if (length(which) == 0L || any(!(which %in% 1:2))) {
    cli::cli_abort("{.arg which} must be a non-empty subset of {.val {1:2}}.")
  }
  k <- x@k
  col <- ms_state_colors(k)
  state_labels <- sprintf("State %i", seq_len(k))
  t_ax <- ms_time_axis(x)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(length(which), 1))

  if (1L %in% which) {
    graphics::matplot(x = t_ax, y = x@filtProb, xlab = "Time", ylab = "Filtered Probabilities",
                      type = "l", lty = 1, col = col)
    graphics::title("Filtered Probabilities")
    graphics::legend("topright", state_labels, col = col, lty = 1)
  }
  if (2L %in% which) {
    graphics::matplot(x = t_ax, y = x@smoothProb, xlab = "Time", ylab = "Smoothed Probabilities",
                      type = "l", lty = 1, col = col)
    graphics::title("Smoothed Probabilities")
    graphics::legend("topright", state_labels, col = col, lty = 1)
  }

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
      cli::cli_abort("{.arg regime} must be between 1 and {k}.")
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
    ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
    ggplot2::labs(
      title = if (type == "smooth") "Smoothed State Probabilities" else "Filtered State Probabilities",
      x = "Time", y = "Probability", colour = "Regime"
    ) +
    ggplot2::theme_minimal()
}

S7::method(.ext_print, MS_MV_Simul) <- function(x, ...) {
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

S7::method(.ext_plot, MS_MV_Simul) <- function(x, ...) {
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

S7::method(.ext_autoplot, MS_MV_Simul) <- function(object, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  nr <- as.integer(object@nr)
  nEq <- as.integer(object@nEq)
  k <- as.integer(object@k)
  state_idx <- apply(object@trueStates, 1L, which.max)
  eq_names <- if (!is.null(colnames(object@dep))) colnames(object@dep) else sprintf("Eq%d", seq_len(nEq))
  df <- data.frame(
    time = rep(seq_len(nr), times = nEq),
    value = as.numeric(object@dep),
    series = factor(rep(eq_names, each = nr), levels = eq_names),
    state = factor(rep(sprintf("State %d", state_idx), times = nEq))
  )

  time <- value <- state <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = time, y = value, colour = state)) +
    ggplot2::geom_line(ggplot2::aes(group = 1)) +
    ggplot2::facet_wrap(~ series, scales = "free_y", ncol = 1L) +
    ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
    ggplot2::labs(
      title = "Simulated Multivariate Markov Switching Series",
      x = "Time",
      y = "Value",
      colour = "True Regime"
    ) +
    ggplot2::theme_minimal()
}

# ---- S3 print & autoplot methods for ms_forecast, ms_pit, ms_filter, ms_select ----

#' Print and Plot Methods for Forecast and Diagnostic Objects
#'
#' Concise `print()` and `ggplot2::autoplot()` methods for `"ms_forecast"`,
#' `"ms_pit"`, `"ms_filter"`, and `"ms_select"` objects.
#'
#' @param x,object An object of class `"ms_forecast"`, `"ms_pit"`, `"ms_filter"`,
#'   or `"ms_select"`.
#' @param type For `autoplot.ms_forecast()`: `"forecast"` (default, mean +
#'   predictive interval/quantiles/VaR/ES fan chart) or `"probs"` (forecasted
#'   regime probabilities). For `autoplot.ms_filter()`: `"smooth"` (default),
#'   `"filtered"`, or `"regimes"`.
#' @param regime Integer regime index to shade for `autoplot.ms_filter(..., type = "regimes")`
#'   (default `1L`).
#' @param threshold Probability threshold for regime shading (default `0.5`).
#' @param bins Positive integer number of histogram bins for `autoplot.ms_pit()`
#'   (default `10L`).
#' @param level Confidence level for the uniform reference band in
#'   `autoplot.ms_pit()` (default `0.95`).
#' @param criteria Character vector of information criteria to plot in
#'   `autoplot.ms_select()` (subset of `c("AIC", "BIC", "HQIC", "ICL")`).
#' @param ... Additional arguments (currently unused).
#'
#' @return `print()` returns `x` invisibly; `autoplot()` returns a `ggplot2` object.
#' @seealso [ms_forecast()], [ms_pit()], [ms_filter()], [ms_select()]
#' @name ms_diagnostics-methods
NULL

#' @rdname ms_diagnostics-methods
#' @export
print.ms_forecast <- function(x, ...) {
  H <- nrow(x$condMean)
  nEq <- ncol(x$condMean)
  k <- ncol(x$stateProb)
  is_mv <- nEq > 1L

  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Forecast ({.cls ms_forecast})")
    cli::cli_bullets(c(
      "*" = "Horizon: {.val {H}} step{?s} | Equations: {.val {nEq}} | Regimes: {.val {k}}"
    ))
    if (!is_mv) {
      tbl <- data.frame(
        h = seq_len(H),
        Mean = round(as.numeric(x$condMean), 4),
        Std = round(as.numeric(x$condStd), 4)
      )
      if (!is.null(x$lower) && !is.null(x$upper)) {
        tbl$Lower <- round(as.numeric(x$lower), 4)
        tbl$Upper <- round(as.numeric(x$upper), 4)
      }
      if (!is.null(x$VaR)) tbl$VaR <- round(as.numeric(x$VaR), 4)
      if (!is.null(x$ES)) tbl$ES <- round(as.numeric(x$ES), 4)
      if (!is.null(x$quantiles)) {
        q_df <- as.data.frame(round(x$quantiles, 4))
        tbl <- cbind(tbl, q_df)
      }
      cli::cli_h2("Forecast Summary")
      cli::cli_verbatim(utils::capture.output(print(tbl, row.names = FALSE)))
    } else {
      cli::cli_h2("Forecasted Conditional Means")
      m_mat <- round(x$condMean, 4)
      rownames(m_mat) <- sprintf("h=%d", seq_len(H))
      cli::cli_verbatim(utils::capture.output(print(m_mat)))
    }
    cli::cli_h2("Forecasted Regime Probabilities")
    p_mat <- round(x$stateProb, 4)
    rownames(p_mat) <- sprintf("h=%d", seq_len(H))
    colnames(p_mat) <- sprintf("R%d", seq_len(k))
    cli::cli_verbatim(utils::capture.output(print(p_mat)))
  })
  cli::cat_line(lines)
  invisible(x)
}

#' @rdname ms_diagnostics-methods
#' @exportS3Method ggplot2::autoplot
autoplot.ms_forecast <- function(object, type = c("forecast", "probs"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  type <- match.arg(type)
  H <- nrow(object$condMean)
  k <- ncol(object$stateProb)
  h_vec <- seq_len(H)

  if (type == "probs") {
    df_p <- data.frame(
      horizon = rep(h_vec, times = k),
      probability = as.numeric(object$stateProb),
      state = factor(rep(sprintf("State %d", seq_len(k)), each = H))
    )
    horizon <- probability <- state <- NULL
    return(
      ggplot2::ggplot(df_p, ggplot2::aes(x = horizon, y = probability, colour = state)) +
        ggplot2::geom_line(linewidth = 0.8) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
        ggplot2::labs(
          title = "Forecasted Regime Probabilities",
          x = "Horizon (h)", y = "Probability", colour = "Regime"
        ) +
        ggplot2::theme_minimal()
    )
  }

  nEq <- ncol(object$condMean)
  if (nEq > 1L) {
    eq_names <- if (!is.null(colnames(object$condMean))) colnames(object$condMean) else sprintf("Eq%d", seq_len(nEq))
    mean_v <- as.numeric(object$condMean)
    std_v <- as.numeric(object$condStd)
    lo_v <- if (!is.null(object$lower)) as.numeric(object$lower) else mean_v - 1.96 * std_v
    hi_v <- if (!is.null(object$upper)) as.numeric(object$upper) else mean_v + 1.96 * std_v
    df_mv <- data.frame(
      horizon = rep(h_vec, times = nEq),
      mean = mean_v,
      lower = lo_v,
      upper = hi_v,
      series = factor(rep(eq_names, each = H), levels = eq_names)
    )
    horizon <- lower <- upper <- NULL
    return(
      ggplot2::ggplot(df_mv, ggplot2::aes(x = horizon, y = mean)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#0072B2", alpha = 0.22) +
        ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
        ggplot2::geom_point(colour = "#0072B2", size = 1.8) +
        ggplot2::facet_wrap(~ series, scales = "free_y", ncol = 1L) +
        ggplot2::labs(
          title = "Multivariate Markov Switching Forecast",
          x = "Horizon (h)", y = "Forecast"
        ) +
        ggplot2::theme_minimal()
    )
  }

  # Univariate fan chart
  mean_v <- as.numeric(object$condMean)
  std_v <- as.numeric(object$condStd)
  if (!is.null(object$lower) && !is.null(object$upper)) {
    lo_v <- as.numeric(object$lower)
    hi_v <- as.numeric(object$upper)
  } else if (!is.null(object$quantiles) && ncol(object$quantiles) >= 2L) {
    lo_v <- as.numeric(object$quantiles[, 1L])
    hi_v <- as.numeric(object$quantiles[, ncol(object$quantiles)])
  } else {
    lo_v <- mean_v - 1.96 * std_v
    hi_v <- mean_v + 1.96 * std_v
  }

  df_u <- data.frame(horizon = h_vec, mean = mean_v, lower = lo_v, upper = hi_v)
  horizon <- lower <- upper <- VaR <- ES <- NULL
  p <- ggplot2::ggplot(df_u, ggplot2::aes(x = horizon, y = mean)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#0072B2", alpha = 0.22) +
    ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#0072B2", size = 2)

  if (!is.null(object$VaR)) {
    df_u$VaR <- as.numeric(object$VaR)
    p <- p + ggplot2::geom_line(data = df_u, ggplot2::aes(x = horizon, y = VaR),
                                colour = "#D55E00", linetype = "dashed", linewidth = 0.7)
  }
  if (!is.null(object$ES)) {
    df_u$ES <- as.numeric(object$ES)
    p <- p + ggplot2::geom_line(data = df_u, ggplot2::aes(x = horizon, y = ES),
                                colour = "#8B0000", linetype = "dotted", linewidth = 0.7)
  }

  p +
    ggplot2::labs(
      title = "Markov Switching Forecast",
      subtitle = if (!is.null(object$VaR)) "Blue: mean & interval | Orange dashed: VaR | Red dotted: ES" else "Blue: conditional mean & predictive interval",
      x = "Horizon (h)", y = "Forecast"
    ) +
    ggplot2::theme_minimal()
}

#' @rdname ms_diagnostics-methods
#' @exportS3Method ggplot2::autoplot
autoplot.ms_pit <- function(object, bins = 10L, level = 0.95, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  bins <- as.integer(bins)
  u <- object$pit[is.finite(object$pit)]
  n <- length(u)
  p_bin <- 1 / bins
  z <- stats::qnorm(1 - (1 - level) / 2)
  se_dens <- sqrt(p_bin * (1 - p_bin) / n) * bins
  band_lo <- max(0, 1 - z * se_dens)
  band_hi <- 1 + z * se_dens

  df <- data.frame(pit = u)
  pit <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = pit)) +
    ggplot2::annotate("rect", xmin = 0, xmax = 1, ymin = band_lo, ymax = band_hi,
                      fill = "#0072B2", alpha = 0.15) +
    ggplot2::geom_histogram(
      ggplot2::aes(y = ggplot2::after_stat(density)),
      breaks = seq(0, 1, length.out = bins + 1L),
      fill = "#0072B2", colour = "white", alpha = 0.7
    ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "#D55E00", linewidth = 0.7) +
    ggplot2::labs(
      title = "Probability Integral Transform (PIT) Histogram",
      subtitle = sprintf("KS p-value = %.3f | Shaded %.0f%% Uniform(0, 1) band",
                         object$ks_test$p.value, 100 * level),
      x = "PIT (u_t)", y = "Density"
    ) +
    ggplot2::theme_minimal()
}

#' @rdname ms_diagnostics-methods
#' @exportS3Method ggplot2::autoplot
autoplot.ms_filter <- function(object, type = c("smooth", "filtered", "regimes"),
                               regime = 1L, threshold = 0.5, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  type <- match.arg(type)
  nr <- nrow(object$filtProb)
  k <- as.integer(object$k)
  t_ax <- if (!is.null(object$time_index) && length(object$time_index) == nr) {
    object$time_index
  } else {
    seq_len(nr)
  }

  if (type == "regimes") {
    regime <- as.integer(regime)
    if (regime < 1L || regime > k) {
      cli::cli_abort("{.arg regime} must be between 1 and {k}.")
    }
    spans <- ms_regime_spans(t_ax, object$smoothProb[, regime], threshold = threshold)
    dep_mat <- as.matrix(object$dep)
    nEq <- ncol(dep_mat)
    time <- value <- xmin <- xmax <- NULL
    if (nEq == 1L) {
      df_s <- data.frame(time = t_ax, value = as.numeric(dep_mat[, 1L]))
      p <- ggplot2::ggplot(df_s, ggplot2::aes(x = time, y = value))
      if (nrow(spans) > 0L) {
        p <- p + ggplot2::geom_rect(
          data = spans,
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
          inherit.aes = FALSE,
          fill = ms_state_colors(k)[regime], alpha = 0.22
        )
      }
      return(
        p +
          ggplot2::geom_line(linewidth = 0.5, na.rm = TRUE) +
          ggplot2::labs(
            title = sprintf("Out-of-Sample Series with Regime %d Shading (Smoothed P >= %.2f)", regime, threshold),
            x = "Time", y = "Value"
          ) +
          ggplot2::theme_minimal()
      )
    }
    eq_names <- if (!is.null(colnames(dep_mat))) colnames(dep_mat) else sprintf("Eq%d", seq_len(nEq))
    df_s <- data.frame(
      time = rep(t_ax, times = nEq),
      value = as.numeric(dep_mat),
      series = factor(rep(eq_names, each = nr), levels = eq_names)
    )
    p <- ggplot2::ggplot(df_s, ggplot2::aes(x = time, y = value))
    if (nrow(spans) > 0L) {
      p <- p + ggplot2::geom_rect(
        data = spans,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        inherit.aes = FALSE,
        fill = ms_state_colors(k)[regime], alpha = 0.22
      )
    }
    return(
      p +
        ggplot2::geom_line(linewidth = 0.5, na.rm = TRUE) +
        ggplot2::facet_wrap(~ series, scales = "free_y", ncol = 1L) +
        ggplot2::labs(
          title = sprintf("Out-of-Sample Multivariate Series with Regime %d Shading", regime),
          x = "Time", y = "Value"
        ) +
        ggplot2::theme_minimal()
    )
  }

  probs <- if (type == "smooth") object$smoothProb else object$filtProb
  df <- data.frame(
    time = rep(t_ax, times = k),
    probability = as.numeric(probs),
    state = factor(rep(sprintf("State %d", seq_len(k)), each = nr))
  )
  time <- probability <- state <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = time, y = probability, colour = state)) +
    ggplot2::geom_line() +
    ggplot2::scale_colour_manual(values = ms_state_colors(k)) +
    ggplot2::labs(
      title = if (type == "smooth") "Out-of-Sample Smoothed Probabilities" else "Out-of-Sample Filtered Probabilities",
      x = "Time", y = "Probability", colour = "Regime"
    ) +
    ggplot2::theme_minimal()
}

#' @rdname ms_diagnostics-methods
#' @exportS3Method ggplot2::autoplot
autoplot.ms_select <- function(object, criteria = c("AIC", "BIC", "HQIC", "ICL"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ggplot2} is required for {.fn autoplot}.")
  }
  tbl <- object$table
  criteria <- intersect(criteria, names(tbl))
  if (length(criteria) == 0L) {
    cli::cli_abort("{.arg criteria} must include at least one of {.val {c('AIC', 'BIC', 'HQIC', 'ICL')}}.")
  }

  long_list <- lapply(criteria, function(cr) {
    data.frame(
      model = factor(tbl$model, levels = tbl$model),
      criterion = cr,
      value = as.numeric(tbl[[cr]]),
      stringsAsFactors = FALSE
    )
  })
  df_long <- do.call(rbind, long_list)

  model <- value <- criterion <- NULL
  ggplot2::ggplot(df_long, ggplot2::aes(x = model, y = value, colour = criterion, group = criterion)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::labs(
      title = sprintf("Model Selection Information Criteria (Ranked by %s)", object$criterion),
      x = "Candidate Model", y = "Criterion Value (lower is better)", colour = "Criterion"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

# ---- Additional standard R modeling generics (sigma, formula, terms, update, simulate, anova) ----

S7::method(sigma, MS_Model) <- function(object, ...) {
  vals <- as.numeric(object@Coeff$sigma)
  names(vals) <- sprintf("Regime %d", seq_len(object@k))
  vals
}

S7::method(sigma, MS_MV_Model) <- function(object, ...) {
  eq_names <- if (!is.null(object@sizeModel$eq_names)) {
    object@sizeModel$eq_names
  } else {
    sprintf("Eq%d", seq_len(object@nEq))
  }
  out <- matrix(0, nrow = object@k, ncol = object@nEq,
                dimnames = list(sprintf("Regime %d", seq_len(object@k)), eq_names))
  for (j in seq_len(object@k)) {
    out[j, ] <- sqrt(pmax(diag(object@Coeff$covMat[[j]]), 0))
  }
  out
}

S7::method(formula, MS_Model) <- function(x, ...) {
  x@formula
}

S7::method(terms, MS_Model) <- function(x, ...) {
  if (is.null(x@formula)) {
    return(NULL)
  }
  stats::terms(x@formula, ...)
}

ms_update_impl <- function(object, formula., ..., evaluate = TRUE, envir = parent.frame(2L)) {
  call <- object@call
  if (is.null(call)) {
    cli::cli_abort("Cannot {.fn update} model: original call was not stored on the object.")
  }
  extras <- match.call(expand.dots = FALSE)$...
  if (!missing(formula.) && !is.null(call$formula)) {
    call$formula <- stats::update.formula(stats::formula(object), formula.)
  }
  if (length(extras) > 0L) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) {
      call[[a]] <- extras[[a]]
    }
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }
  if (isTRUE(evaluate)) {
    eval_env <- envir
    if (S7::S7_inherits(object, MS_Model) && !is.null(object@formula)) {
      f_env <- environment(object@formula)
      if (is.environment(f_env)) {
        eval_env <- f_env
      }
    }
    tryCatch(
      eval(call, envir = eval_env),
      error = function(e) {
        if (!identical(eval_env, envir)) {
          eval(call, envir = envir)
        } else {
          stop(e)
        }
      }
    )
  } else {
    call
  }
}

S7::method(update, MS_Model) <- function(object, formula., ..., evaluate = TRUE) {
  caller_env <- parent.frame()
  if (missing(formula.)) {
    ms_update_impl(object = object, ..., evaluate = evaluate, envir = caller_env)
  } else {
    ms_update_impl(object = object, formula. = formula., ..., evaluate = evaluate, envir = caller_env)
  }
}

S7::method(update, MS_MV_Model) <- function(object, ..., evaluate = TRUE) {
  ms_update_impl(object = object, ..., evaluate = evaluate, envir = parent.frame())
}

ms_draw_univariate_innov <- function(n, dist, sigma_val, dparam_val = NULL, skew_val = 1) {
  base_dist <- sub("^s", "", dist)
  is_skew <- startsWith(dist, "s")
  if (!is_skew) {
    if (base_dist == "Normal") {
      return(stats::rnorm(n, mean = 0, sd = sigma_val))
    } else if (base_dist == "t") {
      return(stats::rt(n, df = dparam_val) * sigma_val)
    } else {
      u <- stats::rgamma(n, shape = dparam_val, rate = 0.5)
      sgn <- ifelse(stats::runif(n) < 0.5, -1, 1)
      return(sgn * (u^dparam_val) * sigma_val)
    }
  }
  # Fernandez-Steel skewed draw with skewness xi = skew_val > 0
  xi <- skew_val
  p_pos <- xi^2 / (1 + xi^2)
  u_side <- stats::runif(n)
  z_abs <- if (base_dist == "Normal") {
    abs(stats::rnorm(n))
  } else if (base_dist == "t") {
    abs(stats::rt(n, df = dparam_val))
  } else {
    (stats::rgamma(n, shape = dparam_val, rate = 0.5))^dparam_val
  }
  z <- ifelse(u_side < p_pos, xi * z_abs, -z_abs / xi)
  z * sigma_val
}

S7::method(simulate, MS_Model) <- function(object, nsim = 1, seed = NULL, ...) {
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }

  nsim <- as.integer(nsim)
  nr <- as.integer(object@sizeModel$nr)
  k <- as.integer(object@k)
  Coeff <- object@Coeff
  dist <- object@distrib
  S_S <- object@sizeModel$S_S
  S_nS <- object@sizeModel$S_nS
  X <- object@indep
  P_mat <- Coeff$P

  out <- vector("list", nsim)
  for (s in seq_len(nsim)) {
    u <- stats::runif(nr)
    if (isTRUE(object@sizeModel$has_tvtp) && !is.null(Coeff$P_t)) {
      st_idx <- integer(nr)
      ip <- resolve_init_prob(object@init_prob, Coeff$P_t[, , 1L])
      st_idx[1L] <- which(cumsum(ip) >= u[1L])[1L]
      for (t in 2:nr) {
        p_col <- Coeff$P_t[, st_idx[t - 1L], t]
        st_idx[t] <- which(cumsum(p_col) >= u[t])[1L]
      }
      States <- matrix(0, nrow = nr, ncol = k)
      States[cbind(seq_len(nr), st_idx)] <- 1
    } else {
      States <- simulate_states_cpp(nr, P_mat, u, init_prob = object@init_prob)
    }

    y_sim <- numeric(nr)
    if (isTRUE(object@sizeModel$is_var) && !is.null(object@sizeModel$n_lag)) {
      n_lag <- as.integer(object@sizeModel$n_lag)
      has_int <- isTRUE(object@sizeModel$intercept)
      y_hist <- as.numeric(object@dep[seq_len(min(n_lag, nr)), 1L])
      if (length(y_hist) < n_lag) y_hist <- rep(mean(object@dep, na.rm = TRUE), n_lag)
      for (t in seq_len(nr)) {
        st <- which.max(States[t, ])
        x_t <- if (has_int) c(1, rev(y_hist)) else rev(y_hist)
        mu_t <- 0
        if (length(S_nS) > 0L) mu_t <- mu_t + sum(x_t[S_nS] * as.numeric(Coeff$indep_nS))
        if (length(S_S) > 0L) mu_t <- mu_t + sum(x_t[S_S] * as.numeric(Coeff$indep_S[, st]))
        dp_val <- if (dist %in% c("t", "st")) Coeff$v[1L, st] else if (dist %in% c("GED", "sGED")) Coeff$K[1L, st] else NULL
        sk_val <- if (!is.null(Coeff$skew)) Coeff$skew[1L, st] else 1
        y_t <- mu_t + ms_draw_univariate_innov(1L, dist, Coeff$sigma[1L, st], dp_val, sk_val)
        y_sim[t] <- y_t
        if (n_lag > 1L) y_hist <- c(y_hist[-1L], y_t) else y_hist <- y_t
      }
    } else {
      nS_part <- if (length(S_nS) > 0L) as.numeric(X[, S_nS, drop = FALSE] %*% Coeff$indep_nS) else rep(0, nr)
      for (j in seq_len(k)) {
        s_part <- if (length(S_S) > 0L) as.numeric(X[, S_S, drop = FALSE] %*% Coeff$indep_S[, j]) else rep(0, nr)
        dp_val <- if (dist %in% c("t", "st")) Coeff$v[1L, j] else if (dist %in% c("GED", "sGED")) Coeff$K[1L, j] else NULL
        sk_val <- if (!is.null(Coeff$skew)) Coeff$skew[1L, j] else 1
        eps_j <- ms_draw_univariate_innov(nr, dist, Coeff$sigma[1L, j], dp_val, sk_val)
        y_sim <- y_sim + States[, j] * (nS_part + s_part + eps_j)
      }
    }
    out[[s]] <- y_sim
  }
  names(out) <- sprintf("sim_%d", seq_len(nsim))
  df <- as.data.frame(out)
  attr(df, "seed") <- RNGstate
  df
}

S7::method(simulate, MS_MV_Model) <- function(object, nsim = 1, seed = NULL, ...) {
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }

  nsim <- as.integer(nsim)
  nr <- as.integer(object@sizeModel$nr)
  k <- as.integer(object@k)
  nEq <- as.integer(object@nEq)
  Coeff <- object@Coeff
  out <- vector("list", nsim)

  for (s in seq_len(nsim)) {
    u <- stats::runif(nr)
    States <- simulate_states_cpp(nr, Coeff$P, u, init_prob = object@init_prob)
    err_list <- vector("list", k)
    for (j in seq_len(k)) {
      R_chol <- chol(Coeff$covMat[[j]])
      z_mat <- matrix(stats::rnorm(nr * nEq), nrow = nr, ncol = nEq)
      if (identical(object@distrib, "t") && !is.null(Coeff$v)) {
        v_j <- as.numeric(Coeff$v[1L, j])
        w_scale <- sqrt(v_j / stats::rchisq(nr, df = v_j))
        z_mat <- z_mat * w_scale
      }
      err_list[[j]] <- z_mat %*% R_chol
    }

    dep_sim <- matrix(0, nrow = nr, ncol = nEq)
    colnames(dep_sim) <- object@sizeModel$eq_names
    for (eq in seq_len(nEq)) {
      S_eq <- object@sizeModel$S[[eq]]
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      X_eq <- object@indep[[eq]]
      nS_part <- if (length(ns_idx) > 0L) as.numeric(X_eq[, ns_idx, drop = FALSE] %*% Coeff$indep_nS[[eq]]) else rep(0, nr)
      mu_eq <- nS_part
      for (j in seq_len(k)) {
        s_part <- if (length(s_idx) > 0L) as.numeric(X_eq[, s_idx, drop = FALSE] %*% Coeff$indep_S[[eq]][, j]) else rep(0, nr)
        mu_eq <- mu_eq + States[, j] * (s_part + err_list[[j]][, eq])
      }
      dep_sim[, eq] <- mu_eq
    }
    out[[s]] <- dep_sim
  }
  names(out) <- sprintf("sim_%d", seq_len(nsim))
  attr(out, "seed") <- RNGstate
  out
}

ms_anova_impl <- function(object, ...) {
  models <- c(list(object), list(...))
  if (length(models) < 2L) {
    cli::cli_abort("Provide at least two fitted models to {.fn anova}.")
  }
  is_valid <- vapply(models, function(m) {
    S7::S7_inherits(m, MS_BaseModel)
  }, logical(1))
  if (!all(is_valid)) {
    cli::cli_abort("All arguments to {.fn anova} must be {.cls MS_Model} or {.cls MS_MV_Model} objects.")
  }

  n_mod <- length(models)
  npar <- vapply(models, function(m) as.numeric(m@nParameter), numeric(1))
  ord <- order(npar)
  models <- models[ord]

  k_vec <- vapply(models, function(m) as.integer(m@k), integer(1))
  dist_vec <- vapply(models, function(m) as.character(m@distrib), character(1))
  ll_vec <- vapply(models, function(m) as.numeric(stats::logLik(m)), numeric(1))
  npar_vec <- vapply(models, function(m) as.integer(m@nParameter), integer(1))
  aic_vec <- vapply(models, stats::AIC, numeric(1))
  bic_vec <- vapply(models, stats::BIC, numeric(1))

  df_diff <- c(NA_integer_, diff(npar_vec))
  lr_stat <- c(NA_real_, 2 * diff(ll_vec))
  p_val <- rep(NA_real_, n_mod)
  for (i in 2:n_mod) {
    if (!is.na(df_diff[i]) && df_diff[i] > 0L && is.finite(lr_stat[i])) {
      p_val[i] <- stats::pchisq(max(lr_stat[i], 0), df = df_diff[i], lower.tail = FALSE)
    }
  }

  tab <- data.frame(
    k = k_vec,
    Dist = dist_vec,
    nPar = npar_vec,
    logLik = ll_vec,
    AIC = aic_vec,
    BIC = bic_vec,
    LR = lr_stat,
    Df = df_diff,
    `Pr(>Chisq)` = p_val,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(tab) <- sprintf("Model %d", seq_len(n_mod))
  heading <- "Analysis of Likelihood Ratio Table for Markov Switching Models\n"
  if (length(unique(k_vec)) > 1L) {
    heading <- paste0(
      heading,
      "Note: Models differ in regime count `k`. Asymptotic chi-squared p-values are non-standard\n",
      "due to the Davies (1977) nuisance-parameter problem; use `ms_lr_test()` for bootstrap p-values.\n"
    )
  }
  structure(tab, heading = heading, class = c("anova", "data.frame"))
}

S7::method(anova, MS_Model) <- function(object, ...) {
  ms_anova_impl(object, ...)
}

S7::method(anova, MS_MV_Model) <- function(object, ...) {
  ms_anova_impl(object, ...)
}
