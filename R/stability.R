# Stability and Mean-Square Stationarity (MSS) diagnostics for MS-AR / MS-VAR models
# Implements regime-wise companion eigenvalue checks and global Francq & Zakoian (2001) /
# Costa, Fragoso & Marques (2005) Mean-Square Stability (MSS) spectral radius criterion.

build_var_companion <- function(A_j, nEq, n_lag) {
  d <- nEq * n_lag
  F_mat <- matrix(0, nrow = d, ncol = d)
  for (l in seq_len(n_lag)) {
    col_idx <- ((l - 1L) * nEq + 1L):(l * nEq)
    F_mat[seq_len(nEq), col_idx] <- A_j[[l]]
  }
  if (n_lag > 1L) {
    sub_n <- nEq * (n_lag - 1L)
    F_mat[(nEq + 1L):d, seq_len(sub_n)] <- diag(sub_n)
  }
  F_mat
}

# Compute spectral radius of the second-moment transition operator
#   Psi = diag(F_1 %x% F_1, ..., F_k %x% F_k) %*% (P %x% I_{d^2})
# where P is column-stochastic: P[j, i] = P(S_t = j | S_{t-1} = i).
# Uses exact eigenvalues when k * d^2 <= 800 and matrix-free PSD-cone power
# iteration for higher dimensions.
compute_mss_spectral_radius <- function(F_list, P, max_iter = 500L, rel_tol = 1e-10) {
  k <- length(F_list)
  d <- nrow(F_list[[1L]])
  d2 <- d * d
  total_dim <- k * d2

  if (total_dim <= 800L) {
    # Construct block-Kronecker matrix Psi: block (j, i) is P[j, i] * (F_j %x% F_j)
    Psi <- matrix(0, nrow = total_dim, ncol = total_dim)
    for (j in seq_len(k)) {
      FF_j <- kronecker(F_list[[j]], F_list[[j]])
      r_idx <- ((j - 1L) * d2 + 1L):(j * d2)
      for (i in seq_len(k)) {
        c_idx <- ((i - 1L) * d2 + 1L):(i * d2)
        Psi[r_idx, c_idx] <- P[j, i] * FF_j
      }
    }
    eigs <- eigen(Psi, only.values = TRUE)$values
    return(max(Mod(eigs)))
  }

  # Matrix-free power iteration on the PSD cone: X_j^{(m+1)} = F_j (sum_i P[j,i] X_i^{(m)}) F_j'
  X <- lapply(seq_len(k), function(j) diag(1, nrow = d, ncol = d))
  norm_X <- sqrt(sum(vapply(X, function(M) sum(M * M), numeric(1))))
  X <- lapply(X, function(M) M / norm_X)
  rho_prev <- 0

  for (iter in seq_len(max_iter)) {
    X_next <- vector("list", k)
    for (j in seq_len(k)) {
      M_bar <- matrix(0, nrow = d, ncol = d)
      for (i in seq_len(k)) {
        M_bar <- M_bar + P[j, i] * X[[i]]
      }
      X_next[[j]] <- F_list[[j]] %*% M_bar %*% t(F_list[[j]])
    }
    rho <- sqrt(sum(vapply(X_next, function(M) sum(M * M), numeric(1))))
    if (!is.finite(rho) || rho <= 1e-300) {
      return(0)
    }
    X <- lapply(X_next, function(M) M / rho)
    if (iter > 10L && abs(rho - rho_prev) <= rel_tol * (1 + rho)) {
      return(rho)
    }
    rho_prev <- rho
  }
  rho_prev
}

#' Stability and Mean-Square Stationarity Diagnostics for MS-AR / MS-VAR Models
#'
#' Evaluates both within-regime stationarity (companion-matrix eigenvalue moduli
#' \eqn{\max |\lambda(\mathbf{F}_j)| < 1} for each regime \eqn{j = 1, \dots, k})
#' and global Mean-Square Stability (MSS) of a Markov-switching autoregressive
#' system (Francq & Zakoian, 2001; Costa, Fragoso & Marques, 2005). A switching
#' process is mean-square stationary if and only if the spectral radius of the
#' coupled second-moment operator
#' \eqn{\mathbf{\Psi} = \operatorname{diag}(\mathbf{F}_1 \otimes \mathbf{F}_1, \dots, \mathbf{F}_k \otimes \mathbf{F}_k)(\mathbf{P} \otimes \mathbf{I}_{d^2})}
#' is strictly less than 1. Notably, a system can be globally mean-square stable
#' even when an individual regime is transiently explosive.
#'
#' @param object A fitted [MS_Model] or [MS_MV_Model] produced by [ms_var_fit()].
#' @param tol Numerical tolerance for strict unit-circle comparison (default `1e-10`).
#'
#' @return An S3 list of class `"ms_stability"` containing:
#'   - `regime_spectral_radius`: numeric vector of length `k` giving
#'     \eqn{\max |\lambda(\mathbf{F}_j)|} in each regime
#'   - `regime_moduli`: list of length `k` of sorted eigenvalue moduli per regime
#'   - `regime_stable`: logical vector indicating within-regime stability
#'   - `all_regimes_stable`: logical scalar (`all(regime_stable)`)
#'   - `mss_spectral_radius`: global mean-square stability spectral radius \eqn{\rho(\mathbf{\Psi})}
#'   - `is_mss`: logical scalar (`mss_spectral_radius < 1 - tol`)
#'   - `k`, `nEq`, `n_lag`, `tol`
#' @export
#' @examples
#' data(gnp_hamilton)
#' gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
#' fit <- ms_var_fit(gnp_growth, n_lag = 1, k = 2)
#' stab <- ms_stability(fit)
#' print(stab)
ms_stability <- function(object, tol = 1e-10) {
  is_mv <- S7::S7_inherits(object, MS_MV_Model)
  is_uni <- S7::S7_inherits(object, MS_Model)
  if (!is_mv && !is_uni) {
    cli::cli_abort("`object` must be an {.cls MS_MV_Model} or {.cls MS_Model} fitted by {.fn ms_var_fit}.")
  }
  if (!isTRUE(object@sizeModel$is_var) || is.null(object@sizeModel$n_lag)) {
    cli::cli_abort("`object` must be an MS-AR or MS-VAR model fitted via {.fn ms_var_fit}.")
  }

  k <- as.integer(object@k)
  n_lag <- as.integer(object@sizeModel$n_lag)
  has_int <- isTRUE(object@sizeModel$intercept)

  if (is_uni && identical(object@sizeModel$ar_type, "MSM")) {
    nEq <- 1L
    phi_vec <- as.numeric(object@Coeff$indep_nS[, 1L])
    F_common <- build_ar_companion(phi_vec)
    F_list <- rep(list(F_common), k)
  } else {
    nEq <- if (is_mv) as.integer(object@nEq) else 1L
    S_list <- if (is_mv) object@sizeModel$S else list(object@sizeModel$S)
    mats <- extract_var_mats(object@Coeff, S_list, nEq, k, n_lag, has_int)
    F_list <- lapply(seq_len(k), function(j) build_var_companion(mats$A[[j]], nEq, n_lag))
  }

  regime_moduli <- lapply(F_list, function(F_j) {
    sort(Mod(eigen(F_j, only.values = TRUE)$values), decreasing = TRUE)
  })
  names(regime_moduli) <- sprintf("Regime %d", seq_len(k))
  regime_sr <- vapply(regime_moduli, function(m) m[1L], numeric(1))
  names(regime_sr) <- sprintf("Regime %d", seq_len(k))
  regime_stable <- regime_sr < (1 - tol)

  P_mat <- object@Coeff$P
  mss_sr <- compute_mss_spectral_radius(F_list, P_mat)
  is_mss <- is.finite(mss_sr) && (mss_sr < (1 - tol))

  structure(
    list(
      regime_spectral_radius = regime_sr,
      regime_moduli = regime_moduli,
      regime_stable = regime_stable,
      all_regimes_stable = all(regime_stable),
      mss_spectral_radius = mss_sr,
      is_mss = is_mss,
      k = k,
      nEq = nEq,
      n_lag = n_lag,
      tol = tol
    ),
    class = "ms_stability"
  )
}

#' @export
print.ms_stability <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Stability & Mean-Square Stationarity ({.cls ms_stability})")
    cli::cli_bullets(c(
      "*" = "System: nEq = {.val {x$nEq}}, lags = {.val {x$n_lag}}, regimes = {.val {x$k}}",
      "*" = "Global Mean-Square Stability (MSS): rho(Psi) = {.val {round(x$mss_spectral_radius, 4)}} -> {.strong {if (x$is_mss) 'STABLE (< 1)' else 'UNSTABLE (>= 1)'}}"
    ))
    cli::cli_h2("Within-Regime Companion Spectral Radii")
    for (j in seq_len(x$k)) {
      status_j <- if (x$regime_stable[j]) "stable" else "explosive"
      cli::cli_bullets(c(
        "*" = "Regime {j}: max|lambda(F_{j})| = {.val {round(x$regime_spectral_radius[j], 4)}} ({status_j})"
      ))
    }
    if (x$is_mss && !x$all_regimes_stable) {
      cli::cli_alert_info("System is globally mean-square stable despite transiently explosive regime(s).")
    }
  })
  cli::cat_line(lines)
  invisible(x)
}
