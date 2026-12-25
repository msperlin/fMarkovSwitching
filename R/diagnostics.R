# Build linear transformation matrix for transition logit parameters under regime permutation `perm`
# (new regime a = old regime perm[a], with reference regime k -> old regime perm[k]).
# Parameter layout: origin j = 1..k, target i = 1..(k-1), covariate z = 1..n_z (n_z = 1 for constant P).
build_trans_perm_matrix <- function(perm, n_z = 1L) {
  k <- length(perm)
  n_z <- as.integer(n_z)
  dim_t <- k * (k - 1L) * n_z
  T_mat <- matrix(0, nrow = dim_t, ncol = dim_t)
  r_old <- perm[k]
  for (b in seq_len(k)) {
    j_old <- perm[b]
    for (a in seq_len(k - 1L)) {
      i_old <- perm[a]
      row_idx <- ((b - 1L) * (k - 1L) + (a - 1L)) * n_z + seq_len(n_z)
      if (i_old < k) {
        col_i <- ((j_old - 1L) * (k - 1L) + (i_old - 1L)) * n_z + seq_len(n_z)
        T_mat[cbind(row_idx, col_i)] <- T_mat[cbind(row_idx, col_i)] + 1
      }
      if (r_old < k) {
        col_r <- ((j_old - 1L) * (k - 1L) + (r_old - 1L)) * n_z + seq_len(n_z)
        T_mat[cbind(row_idx, col_r)] <- T_mat[cbind(row_idx, col_r)] - 1
      }
    }
  }
  T_mat
}

# Build block permutation matrix for `k` blocks of size `block_size`
build_block_perm_matrix <- function(perm, block_size) {
  k <- length(perm)
  bs <- as.integer(block_size)
  dim_b <- k * bs
  B <- matrix(0, nrow = dim_b, ncol = dim_b)
  for (a in seq_len(k)) {
    j_old <- perm[a]
    r_idx <- (a - 1L) * bs + seq_len(bs)
    c_idx <- (j_old - 1L) * bs + seq_len(bs)
    B[cbind(r_idx, c_idx)] <- 1
  }
  B
}

# Combine a list of square blocks into a block-diagonal matrix
block_diag_list <- function(blocks) {
  blocks <- Filter(function(M) nrow(M) > 0L, blocks)
  if (length(blocks) == 0L) return(matrix(0, 0L, 0L))
  dims <- vapply(blocks, nrow, integer(1))
  tot <- sum(dims)
  out <- matrix(0, nrow = tot, ncol = tot)
  pos <- 1L
  for (i in seq_along(blocks)) {
    d <- dims[i]
    idx <- pos:(pos + d - 1L)
    out[idx, idx] <- blocks[[i]]
    pos <- pos + d
  }
  out
}

#' Reorder Regimes of a Fitted Markov Switching Model
#'
#' Permutes regime labels consistently across all probabilities, coefficients,
#' standard errors, parameter vectors, covariance matrices, TVTP logits, and
#' expected durations to resolve label switching.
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

  has_tvtp <- isTRUE(object@sizeModel$has_tvtp)
  n_z <- if (has_tvtp) as.integer(object@sizeModel$n_z) else 0L
  T_trans <- build_trans_perm_matrix(perm, n_z = if (has_tvtp) n_z else 1L)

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
    gamma_new <- NULL
    z_names <- NULL
    if (has_tvtp && !is.null(Coeff$tvtp)) {
      z_names <- rownames(Coeff$tvtp[[1L]])
      gamma_old <- unlist(lapply(Coeff$tvtp, as.numeric), use.names = FALSE)
      gamma_new <- as.numeric(T_trans %*% gamma_old)
      Coeff$tvtp <- tvtp_gamma_to_list(gamma_new, n_z, k, z_names)
    }
    object@Coeff <- Coeff

    # Rebuild raw paramVec from permuted Coeff
    bdist <- base_sym_dist(object@distrib)
    dp_part <- if (bdist == "t") {
      as.numeric(Coeff$v)
    } else if (bdist == "GED") {
      as.numeric(Coeff$K)
    } else {
      numeric(0)
    }
    sk_part <- if (is_skew_dist(object@distrib)) as.numeric(Coeff$skew) else numeric(0)
    trans_part <- if (has_tvtp && !is.null(gamma_new)) {
      gamma_new
    } else {
      as.numeric(Coeff$P[seq_len(k - 1L), , drop = FALSE])
    }
    object@paramVec <- c(
      as.numeric(Coeff$sigma),
      as.numeric(Coeff$indep_nS),
      as.numeric(Coeff$indep_S),
      dp_part,
      sk_part,
      trans_part
    )

    # Transform unconstrained vcov via exact block-diagonal linear Jacobian
    sw_sig <- !isFALSE(object@sizeModel$switching_sigma)
    sw_dist <- !isFALSE(object@sizeModel$switching_dist)
    n_S <- as.integer(object@sizeModel$n_S)
    n_nS <- as.integer(object@sizeModel$n_nS)
    blocks <- list()
    blocks[[length(blocks) + 1L]] <- if (sw_sig) build_block_perm_matrix(perm, 1L) else diag(1)
    if (n_nS > 0L) blocks[[length(blocks) + 1L]] <- diag(n_nS)
    if (n_S > 0L) blocks[[length(blocks) + 1L]] <- build_block_perm_matrix(perm, n_S)
    if (bdist %in% c("t", "GED")) {
      blocks[[length(blocks) + 1L]] <- if (sw_dist) build_block_perm_matrix(perm, 1L) else diag(1)
    }
    if (is_skew_dist(object@distrib)) {
      blocks[[length(blocks) + 1L]] <- if (sw_dist) build_block_perm_matrix(perm, 1L) else diag(1)
    }
    blocks[[length(blocks) + 1L]] <- T_trans
    T_full <- block_diag_list(blocks)

    vcov_new <- object@vcov
    if (!is.null(vcov_new) && is.matrix(vcov_new) && nrow(vcov_new) == nrow(T_full)) {
      vcov_new <- T_full %*% vcov_new %*% t(T_full)
      vcov_new <- 0.5 * (vcov_new + t(vcov_new))
      object@vcov <- vcov_new
    }

    Coeff_Std <- object@Coeff_Std
    if (!is.null(Coeff_Std$sigma)) Coeff_Std$sigma <- Coeff_Std$sigma[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$indep_S)) Coeff_Std$indep_S <- Coeff_Std$indep_S[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$v)) Coeff_Std$v <- Coeff_Std$v[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$K)) Coeff_Std$K <- Coeff_Std$K[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$skew)) Coeff_Std$skew <- Coeff_Std$skew[, perm, drop = FALSE]
    if (!is.null(Coeff_Std$P)) Coeff_Std$P <- Coeff_Std$P[perm, perm, drop = FALSE]
    if (has_tvtp && !is.null(Coeff_Std$tvtp)) {
      if (!is.null(vcov_new) && is.matrix(vcov_new) && nrow(vcov_new) == nrow(T_full)) {
        n_tvtp <- nrow(T_trans)
        tvtp_idx <- (nrow(vcov_new) - n_tvtp + 1L):nrow(vcov_new)
        se_tvtp <- sqrt(pmax(diag(vcov_new[tvtp_idx, tvtp_idx, drop = FALSE]), 0))
        Coeff_Std$tvtp <- tvtp_gamma_to_list(se_tvtp, n_z, k, z_names)
      }
    }
    object@Coeff_Std <- Coeff_Std
  } else {
    Coeff <- object@Coeff
    nEq <- as.integer(object@nEq)
    for (eq in seq_len(nEq)) {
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
    z_names <- NULL
    if (has_tvtp && !is.null(Coeff$tvtp)) {
      z_names <- rownames(Coeff$tvtp[[1L]])
      gamma_old <- unlist(lapply(Coeff$tvtp, as.numeric), use.names = FALSE)
      gamma_new <- as.numeric(T_trans %*% gamma_old)
      Coeff$tvtp <- tvtp_gamma_to_list(gamma_new, n_z, k, z_names)
    }
    object@Coeff <- Coeff

    # Build exact unconstrained block transformation matrix for MS_MV_Model
    n_S_vec <- as.integer(object@sizeModel$n_S)
    n_nS_vec <- as.integer(object@sizeModel$n_nS)
    blocks <- list()
    for (eq in seq_len(nEq)) {
      if (n_nS_vec[eq] > 0L) blocks[[length(blocks) + 1L]] <- diag(n_nS_vec[eq])
      if (n_S_vec[eq] > 0L) blocks[[length(blocks) + 1L]] <- build_block_perm_matrix(perm, n_S_vec[eq])
    }
    n_cov_block <- if (isTRUE(object@diag_cov)) nEq else as.integer(nEq + nEq * (nEq - 1L) / 2L)
    blocks[[length(blocks) + 1L]] <- build_block_perm_matrix(perm, n_cov_block)
    if (identical(object@distrib, "t")) {
      blocks[[length(blocks) + 1L]] <- build_block_perm_matrix(perm, 1L)
    }
    blocks[[length(blocks) + 1L]] <- T_trans
    T_full <- block_diag_list(blocks)

    if (!is.null(object@paramVec) && length(object@paramVec) == nrow(T_full)) {
      object@paramVec <- as.numeric(T_full %*% object@paramVec)
    }
    vcov_new <- object@vcov
    if (!is.null(vcov_new) && is.matrix(vcov_new) && nrow(vcov_new) == nrow(T_full)) {
      vcov_new <- T_full %*% vcov_new %*% t(T_full)
      vcov_new <- 0.5 * (vcov_new + t(vcov_new))
      object@vcov <- vcov_new
    }

    Coeff_Std <- object@Coeff_Std
    if (length(Coeff_Std) > 0L) {
      for (eq in seq_len(nEq)) {
        if (!is.null(Coeff_Std$indep_S[[eq]]) && ncol(Coeff_Std$indep_S[[eq]]) == k) {
          Coeff_Std$indep_S[[eq]] <- Coeff_Std$indep_S[[eq]][, perm, drop = FALSE]
        }
      }
      if (!is.null(Coeff_Std$covMat)) Coeff_Std$covMat <- Coeff_Std$covMat[perm]
      if (!is.null(Coeff_Std$v)) Coeff_Std$v <- Coeff_Std$v[, perm, drop = FALSE]
      if (!is.null(Coeff_Std$P)) Coeff_Std$P <- Coeff_Std$P[perm, perm, drop = FALSE]
      if (has_tvtp && !is.null(Coeff_Std$tvtp)) {
        if (!is.null(vcov_new) && is.matrix(vcov_new) && nrow(vcov_new) == nrow(T_full)) {
          n_tvtp <- nrow(T_trans)
          tvtp_idx <- (nrow(vcov_new) - n_tvtp + 1L):nrow(vcov_new)
          se_tvtp <- sqrt(pmax(diag(vcov_new[tvtp_idx, tvtp_idx, drop = FALSE]), 0))
          Coeff_Std$tvtp <- tvtp_gamma_to_list(se_tvtp, n_z, k, z_names)
        }
      }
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
#' Tests the null hypothesis of `k0` regimes (default `k0 = 1`, single-regime
#' regression) against a fitted `k`-regime [MS_Model] (`k0 < k`). Because
#' transition probabilities are unidentified under the null (the Davies 1987
#' nuisance-parameter problem), the standard chi-squared asymptotic distribution
#' is invalid; this function computes an empirical p-value via parametric
#' bootstrap. Supports `NA` values in `dep`, recursive AR simulation for MS-AR
#' models, non-Gaussian distributions (`"t"`, `"GED"`, `"sNormal"`, `"st"`,
#' `"sGED"`), multi-start refits, and parallel execution on Unix.
#'
#' @param object A fitted [MS_Model] object with stored `dep` and `indep`.
#' @param n_boot Integer number of bootstrap replications (default `99L`).
#' @param k0 Integer number of regimes under the null hypothesis (`1 <= k0 < k`,
#'   default `1L`).
#' @param seed Optional integer random seed for reproducibility.
#' @param optimizer Optimizer used for bootstrap refits (default `"EM-BFGS"`).
#' @param n_starts Integer number of optimization starting points per bootstrap
#'   refit (default `1L`).
#' @param parallel Logical; run bootstrap replications in parallel on Unix?
#'   Default `FALSE`.
#' @param progress Logical; show a `cli` progress bar? Default `FALSE`.
#'
#' @return An S3 list of class `"ms_lr_test"` containing `statistic`,
#'   `ll_null`, `ll_alt`, `p_value` (bootstrap), `boot_stats`, `n_boot`, `k0`,
#'   and `k`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:100, ], switching = ~ 1, k = 2)
#' lr <- ms_lr_test(fit, n_boot = 9L, seed = 42)
#' print(lr)
ms_lr_test <- function(object, n_boot = 99L, k0 = 1L, seed = NULL,
                       optimizer = "EM-BFGS", n_starts = 1L,
                       parallel = FALSE, progress = FALSE) {
  if (!S7::S7_inherits(object, MS_Model)) {
    cli::cli_abort("`object` must be an {.cls MS_Model}.")
  }
  if (is.null(object@dep) || is.null(object@indep)) {
    cli::cli_abort("`object` must store `dep` and `indep` to run {.fn ms_lr_test}.")
  }
  if (!is.numeric(n_boot) || length(n_boot) != 1L || n_boot < 1) {
    cli::cli_abort("`n_boot` must be a positive integer.")
  }
  n_boot <- as.integer(n_boot)
  k <- as.integer(object@k)
  k0 <- as.integer(k0)
  if (is.na(k0) || k0 < 1L || k0 >= k) {
    cli::cli_abort("`k0` must be an integer with `1 <= k0 < k` (here `k = {k}`).")
  }
  n_starts <- as.integer(n_starts)
  if (is.na(n_starts) || n_starts < 1L) {
    cli::cli_abort("`n_starts` must be a positive integer.")
  }

  y <- as.numeric(object@dep)
  X <- as.matrix(object@indep)
  nr <- length(y)
  na_mask <- !is.finite(y)
  S <- object@sizeModel$S
  dist <- object@distrib
  bdist <- base_sym_dist(dist)
  sw_sig <- isTRUE(object@sizeModel$switching_sigma)
  sw_dist <- !isFALSE(object@sizeModel$switching_dist)
  tvtp_indep <- object@tvtp_indep
  is_ar <- isTRUE(object@sizeModel$is_var) && !is.null(object@sizeModel$n_lag) &&
    !identical(object@sizeModel$ar_type, "MSM")
  n_lag <- if (is_ar) as.integer(object@sizeModel$n_lag) else 0L
  has_int <- isTRUE(object@sizeModel$intercept)

  opt_eff <- if (optimizer == "EM-BFGS" && (dist != "Normal" || !is.null(tvtp_indep))) {
    "BFGS"
  } else {
    optimizer
  }

  # Fit null model (k0 = 1 or k0 >= 2)
  if (k0 == 1L) {
    null_fit <- fit_single_regime_mle(y, X, dist = dist)
    ll_null <- null_fit$LL
    mu_null <- as.numeric(X %*% null_fit$coef)
    sig_null <- null_fit$sigma
    dp_null <- if (bdist == "t") null_fit$v else if (bdist == "GED") null_fit$K else NULL
    sk_null <- if (is_skew_dist(dist)) null_fit$skew else 1
  } else {
    null_fit <- ms_fit_matrix(
      dep = y, indep = X, S = S, k = k0, dist = dist,
      switching_sigma = sw_sig, switching_dist = sw_dist,
      tvtp_indep = tvtp_indep, init_prob = object@init_prob,
      optimizer = opt_eff, n_starts = n_starts, std_method = "hessian"
    )
    ll_null <- null_fit@LL
  }
  lr_obs <- max(0, 2 * (object@LL - ll_null))

  # Extract initial pre-sample lags for recursive AR bootstrap
  y_init_lags <- NULL
  if (is_ar) {
    lag_cols <- if (has_int) seq.int(2L, 1L + n_lag) else seq_len(n_lag)
    # Row 1 of X has (y_p, y_{p-1}, ..., y_1); reverse to oldest -> newest
    y_init_lags <- rev(as.numeric(X[1L, lag_cols]))
  }

  # Helper to simulate one bootstrap sample (y_star, X_star) under the null
  sim_null_sample <- function() {
    if (k0 == 1L) {
      eps <- ms_draw_univariate_innov(nr, dist, sig_null, dp_null, sk_null)
      if (!is_ar) {
        y_star <- mu_null + eps
        X_star <- X
      } else {
        alpha_0 <- if (has_int) null_fit$coef[1L] else 0
        phi_0 <- if (has_int) null_fit$coef[-1L] else null_fit$coef
        y_full <- numeric(n_lag + nr)
        y_full[seq_len(n_lag)] <- y_init_lags
        for (t in seq_len(nr)) {
          lags_t <- y_full[(n_lag + t - 1L):(t)]
          y_full[n_lag + t] <- alpha_0 + sum(phi_0 * lags_t) + eps[t]
        }
        y_star <- y_full[(n_lag + 1L):(n_lag + nr)]
        X_lags_star <- sapply(seq_len(n_lag), function(l) y_full[(n_lag + 1L - l):(n_lag + nr - l)])
        if (!is.matrix(X_lags_star)) X_lags_star <- matrix(X_lags_star, ncol = n_lag)
        X_star <- if (has_int) cbind(1, X_lags_star) else X_lags_star
        colnames(X_star) <- colnames(X)
      }
    } else {
      c0 <- null_fit@Coeff
      u_st <- stats::runif(nr)
      st_mat <- simulate_states_cpp(nr, c0$P, u_st, init_prob = object@init_prob)
      st_idx <- max.col(st_mat, ties.method = "first")
      eps <- numeric(nr)
      for (j in seq_len(k0)) {
        idx_j <- which(st_idx == j)
        if (length(idx_j) > 0L) {
          dp_j <- if (bdist == "t") c0$v[1L, j] else if (bdist == "GED") c0$K[1L, j] else NULL
          sk_j <- if (is_skew_dist(dist) && !is.null(c0$skew)) c0$skew[1L, j] else 1
          eps[idx_j] <- ms_draw_univariate_innov(length(idx_j), dist, c0$sigma[1L, j], dp_j, sk_j)
        }
      }
      S_S <- which(S == 1)
      S_nS <- which(S == 0)
      if (!is_ar) {
        nS_part <- if (length(S_nS) > 0L) as.numeric(X[, S_nS, drop = FALSE] %*% c0$indep_nS) else rep(0, nr)
        S_part <- numeric(nr)
        for (j in seq_len(k0)) {
          idx_j <- which(st_idx == j)
          if (length(idx_j) > 0L) {
            S_part[idx_j] <- as.numeric(X[idx_j, S_S, drop = FALSE] %*% c0$indep_S[, j])
          }
        }
        y_star <- nS_part + S_part + eps
        X_star <- X
      } else {
        alpha_k0 <- numeric(k0)
        phi_k0 <- matrix(0, nrow = n_lag, ncol = k0)
        for (j in seq_len(k0)) {
          b_j <- numeric(length(S))
          if (length(S_nS) > 0L) b_j[S_nS] <- as.numeric(c0$indep_nS)
          if (length(S_S) > 0L) b_j[S_S] <- as.numeric(c0$indep_S[, j])
          if (has_int) {
            alpha_k0[j] <- b_j[1L]
            phi_k0[, j] <- b_j[-1L]
          } else {
            phi_k0[, j] <- b_j
          }
        }
        y_full <- numeric(n_lag + nr)
        y_full[seq_len(n_lag)] <- y_init_lags
        for (t in seq_len(nr)) {
          j_t <- st_idx[t]
          lags_t <- y_full[(n_lag + t - 1L):t]
          y_full[n_lag + t] <- alpha_k0[j_t] + sum(phi_k0[, j_t] * lags_t) + eps[t]
        }
        y_star <- y_full[(n_lag + 1L):(n_lag + nr)]
        X_lags_star <- sapply(seq_len(n_lag), function(l) y_full[(n_lag + 1L - l):(n_lag + nr - l)])
        if (!is.matrix(X_lags_star)) X_lags_star <- matrix(X_lags_star, ncol = n_lag)
        X_star <- if (has_int) cbind(1, X_lags_star) else X_lags_star
        colnames(X_star) <- colnames(X)
      }
    }
    if (any(na_mask)) {
      y_star[na_mask] <- NA_real_
    }
    list(y = y_star, X = X_star)
  }

  if (!is.null(seed)) {
    if (requireNamespace("withr", quietly = TRUE)) {
      withr::local_seed(seed)
    } else {
      set.seed(seed)
    }
  }

  # Pre-generate bootstrap samples sequentially for deterministic seed reproducibility
  samples <- lapply(seq_len(n_boot), function(b) sim_null_sample())

  eval_boot <- function(b) {
    samp <- samples[[b]]
    ll_null_b <- tryCatch({
      if (k0 == 1L) {
        fit_single_regime_mle(samp$y, samp$X, dist = dist)$LL
      } else {
        ms_fit_matrix(
          dep = samp$y, indep = samp$X, S = S, k = k0, dist = dist,
          switching_sigma = sw_sig, switching_dist = sw_dist,
          tvtp_indep = tvtp_indep, init_prob = object@init_prob,
          optimizer = opt_eff, n_starts = n_starts, std_method = "hessian"
        )@LL
      }
    }, error = function(e) NA_real_)
    if (!is.finite(ll_null_b)) return(NA_real_)

    fit_b <- tryCatch(
      ms_fit_matrix(
        dep = samp$y, indep = samp$X, S = S, k = k, dist = dist,
        switching_sigma = sw_sig, switching_dist = sw_dist,
        tvtp_indep = tvtp_indep, init_prob = object@init_prob,
        optimizer = opt_eff, n_starts = n_starts, std_method = "hessian"
      ),
      error = function(e) NULL
    )
    if (!is.null(fit_b) && is.finite(fit_b@LL)) {
      return(max(0, 2 * (fit_b@LL - ll_null_b)))
    }
    NA_real_
  }

  boot_list <- run_multistart(
    n_starts = n_boot,
    worker_fn = eval_boot,
    parallel = parallel,
    progress = progress
  )
  boot_stats <- unlist(boot_list, use.names = FALSE)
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
      k0 = k0,
      k = k
    ),
    class = "ms_lr_test"
  )
}

#' @export
print.ms_lr_test <- function(x, ...) {
  k0_val <- if (!is.null(x$k0)) x$k0 else 1L
  null_lbl <- if (k0_val == 1L) "Linear (k = 1)" else sprintf("Markov Switching (k = %d)", k0_val)
  lines <- cli::cli_fmt({
    cli::cli_h1("Parametric Bootstrap LR Test for Regime Switching")
    cli::cli_bullets(c(
      "*" = "Null: {null_lbl} vs. Alternative: Markov Switching (k = {.val {x$k}})",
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
    is_t <- identical(object@distrib, "t")
    cond_means <- ms_mv_state_means(object)
    log_lik <- matrix(0, nrow = nr, ncol = k)
    for (j in seq_len(k)) {
      mu_j <- if (is.list(cond_means)) cond_means[[j]] else cond_means[, , j]
      E_j <- object@dep - mu_j
      R_chol <- chol(object@Coeff$covMat[[j]])
      log_lik[, j] <- if (is_t) {
        mvt_log_density_cpp(E_j, R_chol, object@Coeff$v[1L, j])
      } else {
        mvn_log_density_cpp(E_j, R_chol)
      }
    }
    if (isTRUE(object@sizeModel$has_tvtp) && !is.null(object@Coeff$P_t)) {
      return(viterbi_tvtp_cpp(log_lik, object@Coeff$P_t, init_prob = object@init_prob))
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
# Compute T x n_free observation-level score matrix G for Hamilton (1996) OPG-LM tests
compute_obs_score_matrix <- function(object, eps = 1e-5) {
  if (identical(object@sizeModel$ar_type, "MSM")) {
    return(NULL)
  }
  k <- as.integer(object@k)
  n_S <- as.integer(object@sizeModel$n_S)
  n_nS <- as.integer(object@sizeModel$n_nS)
  has_tvtp <- isTRUE(object@sizeModel$has_tvtp)
  n_z <- if (has_tvtp) as.integer(object@sizeModel$n_z) else 0L
  sw_sig <- !isFALSE(object@sizeModel$switching_sigma)
  sw_dist <- !isFALSE(object@sizeModel$switching_dist)

  spec <- tryCatch(
    build_param_spec(
      k = k, n_S = n_S, n_nS = n_nS, dist = object@distrib,
      switching_sigma = sw_sig, switching_dist = sw_dist,
      n_z = n_z
    ),
    error = function(e) NULL
  )
  if (is.null(spec) || spec$n_free != object@nParameter) {
    return(NULL)
  }
  theta_hat <- tryCatch(pack_free_unconstrained(object@paramVec, spec), error = function(e) NULL)
  if (is.null(theta_hat) || length(theta_hat) != spec$n_free) {
    return(NULL)
  }

  S <- object@sizeModel$S
  indep_S <- object@indep[, which(S == 1), drop = FALSE]
  indep_nS <- object@indep[, which(S == 0), drop = FALSE]
  log_ft_fn <- function(th) {
    raw_p <- unpack_free_unconstrained(th, spec)
    ms_loglik(
      raw_p, dep = object@dep, indep_S = indep_S, indep_nS = indep_nS,
      k = k, S = S, dist = object@distrib, type = "filtering",
      init_prob = object@init_prob, tvtp_indep = object@tvtp_indep
    )$log_ft
  }

  n_free <- length(theta_hat)
  nr <- object@sizeModel$nr
  G <- matrix(0, nrow = nr, ncol = n_free)
  for (j in seq_len(n_free)) {
    h <- max(abs(theta_hat[j]) * eps, eps)
    th_p <- theta_hat
    th_m <- theta_hat
    th_p[j] <- th_p[j] + h
    th_m[j] <- th_m[j] - h
    ft_p <- tryCatch(log_ft_fn(th_p), error = function(e) NULL)
    ft_m <- tryCatch(log_ft_fn(th_m), error = function(e) NULL)
    if (is.null(ft_p) || is.null(ft_m) || any(!is.finite(ft_p)) || any(!is.finite(ft_m))) {
      return(NULL)
    }
    G[, j] <- (ft_p - ft_m) / (2 * h)
  }
  G
}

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
  k <- as.integer(object@k)
  L <- min(as.integer(lags), max(1L, floor(n_obs / 5L)))

  lb_mean <- stats::Box.test(e, lag = L, type = "Ljung-Box")
  lb_arch <- stats::Box.test(e^2, lag = L, type = "Ljung-Box")

  # Hamilton (1996) OPG-LM tests via T * R^2 from regressing 1 on [score_t, test_moments_t]
  t_idx <- (L + 1L):n_obs
  n_eff <- length(t_idx)
  ones <- rep(1, n_eff)

  G_full <- compute_obs_score_matrix(object)
  G_eff <- if (!is.null(G_full)) G_full[ok, , drop = FALSE][t_idx, , drop = FALSE] else NULL

  opg_lm_stat <- function(M_test) {
    Z_mat <- if (!is.null(G_eff) && (ncol(G_eff) + ncol(M_test) < n_eff)) {
      cbind(G_eff, M_test)
    } else {
      M_test
    }
    r2 <- 1 - sum(stats::lm.fit(Z_mat, ones)$residuals^2) / n_eff
    max(0, n_eff * r2)
  }

  # 1. LM Autocorrelation test: moments m_l = e_t * e_{t-l}
  M_ac <- sapply(seq_len(L), function(l) e[t_idx] * e[t_idx - l])
  if (!is.matrix(M_ac)) M_ac <- matrix(M_ac, ncol = L)
  lm_ac <- opg_lm_stat(M_ac)
  p_ac <- stats::pchisq(lm_ac, df = L, lower.tail = FALSE)

  # 2. LM ARCH test: moments m_l = (e_t^2 - 1) * (e_{t-l}^2 - 1)
  e2c <- e^2 - 1
  M_arch <- sapply(seq_len(L), function(l) e2c[t_idx] * e2c[t_idx - l])
  if (!is.matrix(M_arch)) M_arch <- matrix(M_arch, ncol = L)
  lm_arch <- opg_lm_stat(M_arch)
  p_arch <- stats::pchisq(lm_arch, df = L, lower.tail = FALSE)

  # 3. Markov specification test: serial correlation in all (k - 1) independent
  #    regime prediction errors v_{t,j} = filtProb[t, j] - predProb[t, j]
  v_reg <- (object@filtProb[, seq_len(k - 1L), drop = FALSE] -
              object@predProb[, seq_len(k - 1L), drop = FALSE])[ok, , drop = FALSE]
  mk_cols <- vector("list", (k - 1L) * L)
  c_pos <- 1L
  for (j in seq_len(k - 1L)) {
    vj <- v_reg[, j]
    for (l in seq_len(L)) {
      mk_cols[[c_pos]] <- vj[t_idx] * vj[t_idx - l]
      c_pos <- c_pos + 1L
    }
  }
  M_mk <- do.call(cbind, mk_cols)
  df_mk <- ncol(M_mk)
  lm_mk <- opg_lm_stat(M_mk)
  p_mk <- stats::pchisq(lm_mk, df = df_mk, lower.tail = FALSE)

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
    df = c(L, L, L, L, df_mk),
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
    list(table = tbl, lags = L, n_obs = n_obs, score_orthogonalized = !is.null(G_eff)),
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
