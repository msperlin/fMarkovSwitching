# Internal helpers for multivariate Markov switching models (Multivariate Normal)

mv_pack_unconstrained <- function(Coeff, k, nEq, diag_cov) {
  theta <- numeric(0)
  for (eq in seq_len(nEq)) {
    theta <- c(theta, as.numeric(Coeff$indep_nS[[eq]]), as.numeric(Coeff$indep_S[[eq]]))
  }
  for (j in seq_len(k)) {
    if (isTRUE(diag_cov)) {
      d_sd <- sqrt(pmax(diag(Coeff$covMat[[j]]), 1e-10))
      theta <- c(theta, log(d_sd))
    } else {
      R_chol <- tryCatch(chol(Coeff$covMat[[j]]), error = function(e) diag(sqrt(pmax(diag(Coeff$covMat[[j]]), 1e-10)), nEq))
      L <- t(R_chol)
      theta <- c(theta, log(pmax(diag(L), 1e-8)), L[lower.tri(L)])
    }
  }
  for (j in seq_len(k)) {
    p_col <- pmax(Coeff$P[, j], 1e-8)
    p_col <- p_col / sum(p_col)
    theta <- c(theta, log(p_col[1:(k - 1L)] / p_col[k]))
  }
  theta
}

mv_unpack_unconstrained <- function(theta, k, nEq, n_S, n_nS, diag_cov,
                                    dist = "Normal", n_z = 0L) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- theta[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }

  indep_nS <- vector("list", nEq)
  indep_S <- vector("list", nEq)
  for (eq in seq_len(nEq)) {
    indep_nS[[eq]] <- matrix(take(n_nS[eq]), nrow = n_nS[eq], ncol = 1L)
    indep_S[[eq]] <- matrix(take(n_S[eq] * k), nrow = n_S[eq], ncol = k)
  }

  covMat <- vector("list", k)
  n_lower <- if (diag_cov) 0L else as.integer(nEq * (nEq - 1L) / 2L)
  for (j in seq_len(k)) {
    diag_vals <- exp(pmin(pmax(take(nEq), -15), 15))
    if (diag_cov) {
      covMat[[j]] <- diag(diag_vals^2, nrow = nEq, ncol = nEq)
    } else {
      L <- diag(diag_vals, nrow = nEq, ncol = nEq)
      if (n_lower > 0L) {
        L[lower.tri(L)] <- take(n_lower)
      }
      covMat[[j]] <- tcrossprod(L)
    }
  }

  v_mat <- NULL
  if (identical(dist, "t")) {
    v_vals <- 2 + exp(pmin(pmax(take(k), -8), 10))
    v_mat <- matrix(v_vals, nrow = 1L, ncol = k)
  }

  if (n_z > 0L) {
    gamma_vec <- take(n_z * (k - 1L) * k)
    out <- list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat,
                P = matrix(NA_real_, nrow = k, ncol = k), tvtp_gamma = gamma_vec)
  } else {
    P <- matrix(0, nrow = k, ncol = k)
    for (j in seq_len(k)) {
      eta_col <- pmin(pmax(take(k - 1L), -20), 20)
      logits <- c(eta_col, 0)
      m <- max(logits)
      ex <- exp(logits - m)
      P[, j] <- ex / sum(ex)
    }
    out <- list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat, P = P)
  }

  if (!is.null(v_mat)) out$v <- v_mat
  out
}

# Flatten MV Coeff into a numeric vector for Delta-method SE computation
mv_display_vector <- function(theta, k, nEq, n_S, n_nS, diag_cov,
                              dist = "Normal", n_z = 0L) {
  Coeff <- mv_unpack_unconstrained(theta, k, nEq, n_S, n_nS, diag_cov,
                                   dist = dist, n_z = n_z)
  out <- numeric(0)
  for (eq in seq_len(nEq)) {
    out <- c(out, as.numeric(Coeff$indep_nS[[eq]]), as.numeric(Coeff$indep_S[[eq]]))
  }
  for (j in seq_len(k)) {
    out <- c(out, as.numeric(Coeff$covMat[[j]]))
  }
  if (identical(dist, "t")) {
    out <- c(out, as.numeric(Coeff$v))
  }
  if (n_z > 0L) {
    c(out, Coeff$tvtp_gamma)
  } else {
    c(out, as.numeric(Coeff$P))
  }
}

mv_unpack_display_se <- function(se_vec, k, nEq, n_S, n_nS,
                                 dist = "Normal", n_z = 0L, z_names = NULL) {
  pos <- 1L
  take <- function(n) {
    if (n == 0L) return(numeric(0))
    vals <- se_vec[pos:(pos + n - 1L)]
    pos <<- pos + n
    vals
  }
  indep_nS <- vector("list", nEq)
  indep_S <- vector("list", nEq)
  for (eq in seq_len(nEq)) {
    indep_nS[[eq]] <- matrix(take(n_nS[eq]), nrow = n_nS[eq], ncol = 1L)
    indep_S[[eq]] <- matrix(take(n_S[eq] * k), nrow = n_S[eq], ncol = k)
  }
  covMat <- vector("list", k)
  for (j in seq_len(k)) {
    covMat[[j]] <- matrix(take(nEq * nEq), nrow = nEq, ncol = nEq)
  }
  v_se <- if (identical(dist, "t")) matrix(take(k), nrow = 1L, ncol = k) else NULL
  if (n_z > 0L) {
    tvtp_se <- take(n_z * (k - 1L) * k)
    out <- list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat,
                P = matrix(NA_real_, nrow = k, ncol = k),
                tvtp = tvtp_gamma_to_list(tvtp_se, n_z, k, z_names))
  } else {
    P <- matrix(take(k * k), nrow = k, ncol = k)
    out <- list(indep_nS = indep_nS, indep_S = indep_S, covMat = covMat, P = P)
  }
  if (!is.null(v_se)) out$v <- v_se
  out
}

# Compute multivariate mixture mean and std (with Law of Total Variance)
mv_mixture_moments <- function(W, cond_means, covMat, nEq, v_vec = NULL) {
  nr <- nrow(W)
  k <- ncol(W)
  condMean <- matrix(0, nrow = nr, ncol = nEq)
  for (j in seq_len(k)) {
    condMean <- condMean + cond_means[[j]] * W[, j]
  }
  condVar <- matrix(0, nrow = nr, ncol = nEq)
  for (j in seq_len(k)) {
    w <- W[, j]
    scale_j <- if (!is.null(v_vec) && v_vec[j] > 2) v_vec[j] / (v_vec[j] - 2) else 1
    var_j <- pmax(diag(covMat[[j]]) * scale_j, 0)
    diff_j <- cond_means[[j]] - condMean
    condVar <- condVar + outer(w, var_j) + (diff_j^2) * w
  }
  list(mean = condMean, std = sqrt(pmax(condVar, 0)))
}

mv_loglik_core <- function(theta, dep, indep_S_list, indep_nS_list,
                           k, nEq, n_S, n_nS, diag_cov,
                           dist = "Normal",
                           tvtp_indep = NULL,
                           init_prob = "ergodic",
                           type = c("optim", "filtering")) {
  type <- match.arg(type)
  nr <- nrow(dep)
  n_z <- if (is.null(tvtp_indep)) 0L else ncol(tvtp_indep)
  Coeff <- mv_unpack_unconstrained(theta, k, nEq, n_S, n_nS, diag_cov,
                                   dist = dist, n_z = n_z)

  cond_means <- vector("list", k)
  log_lik <- matrix(0, nrow = nr, ncol = k)

  for (j in seq_len(k)) {
    mu_j <- matrix(0, nrow = nr, ncol = nEq)
    for (eq in seq_len(nEq)) {
      nS_part <- if (n_nS[eq] > 0L) as.numeric(indep_nS_list[[eq]] %*% Coeff$indep_nS[[eq]]) else rep(0, nr)
      S_part <- if (n_S[eq] > 0L) as.numeric(indep_S_list[[eq]] %*% Coeff$indep_S[[eq]][, j]) else rep(0, nr)
      mu_j[, eq] <- nS_part + S_part
    }
    cond_means[[j]] <- mu_j
    E <- dep - mu_j

    R_chol <- tryCatch(chol(Coeff$covMat[[j]]), error = function(e) NULL)
    if (is.null(R_chol)) {
      if (type == "optim") return(-nr * 100)
      log_lik[, j] <- -1e6
    } else if (identical(dist, "t")) {
      log_lik[, j] <- mvt_log_density_cpp(E, R_chol, Coeff$v[1L, j])
    } else {
      log_lik[, j] <- mvn_log_density_cpp(E, R_chol)
    }
  }

  if (n_z > 0L) {
    P_arr <- tvtp_build_P_array(Coeff$tvtp_gamma, tvtp_indep, k)
    filt <- hamilton_filter_tvtp_cpp(log_lik, P_arr, init_prob = init_prob)
    if (type == "optim") {
      return(filt$ll)
    }
    Coeff$P_t <- P_arr
    Coeff$P <- apply(P_arr, c(1L, 2L), mean)
    Coeff$tvtp <- tvtp_gamma_to_list(Coeff$tvtp_gamma, n_z, k, colnames(tvtp_indep))
    Coeff$tvtp_gamma <- NULL
  } else {
    filt <- hamilton_filter_cpp(log_lik, Coeff$P, init_prob = init_prob)
    if (type == "optim") {
      return(filt$ll)
    }
  }

  v_vec <- if (identical(dist, "t")) as.numeric(Coeff$v) else NULL
  filt_mom <- mv_mixture_moments(filt$filt_prob, cond_means, Coeff$covMat, nEq, v_vec = v_vec)

  list(
    LL = filt$ll,
    log_ft = filt$log_ft,
    filtProb = filt$filt_prob,
    predProb = filt$pred_prob,
    condMean = filt_mom$mean,
    condStd = filt_mom$std,
    Coeff = Coeff
  )
}

#' Fit a Multivariate Markov Switching Regression Model
#'
#' Estimates a multivariate Markov switching regression system with Multivariate
#' Normal innovations and either diagonal or full regime-dependent covariance
#' matrices.
#'
#' @param dep Numeric matrix (`nr x nEq`, `nEq >= 2`) of dependent series.
#' @param indep A list of `nEq` numeric matrices (one per equation), or a single
#'   numeric matrix shared across all equations.
#' @param S A list of `nEq` switching indicator vectors (`0`/`1`), or a single
#'   vector shared across all equations.
#' @param k Integer number of regimes (`>= 2`).
#' @param diag_cov Logical; if `TRUE` (default), estimate diagonal regime
#'   covariance matrices; if `FALSE`, estimate full symmetric positive-definite
#'   covariance matrices via unconstrained Cholesky factors.
#' @param dist Error distribution: `"Normal"` (default) or `"t"` (Multivariate
#'   Student-t with regime-specific degrees of freedom `v > 2`).
#' @param tvtp_indep Optional numeric matrix (`nr x n_z`) of covariates driving
#'   Time-Varying Transition Probabilities (TVTP).
#' @param init_prob Initial state probability specification (`"ergodic"`, `"uniform"`,
#'   `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, `"nlminb"`,
#'   `"EM"`, or `"EM-BFGS"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps (length `nrow(dep)`).
#'   Automatically extracted for `ts`, `zoo`, or `xts` inputs.
#' @param parallel Logical; run multi-start optimization in parallel on Unix?
#' @param progress Logical; show `cli` progress bar during multi-start?
#' @param control Optional list of optimizer control parameters.
#'
#' @return An S7 object of class [MS_MV_Model].
#' @export
#' @examples
#' set.seed(42)
#' P <- matrix(c(0.90, 0.10, 0.10, 0.90), 2, 2)
#' coeff <- list(
#'   P = P,
#'   S = list(c(1), c(1)),
#'   nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
#'   S_param = list(matrix(c(0.5, -0.5), 1, 2), matrix(c(-0.3, 0.4), 1, 2)),
#'   covMat = list(diag(c(0.04, 0.04)), diag(c(0.25, 0.25)))
#' )
#' sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
#' fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
#' print(fit)
ms_fit_mv <- function(dep, indep, S, k = 2L, diag_cov = TRUE,
                      dist = c("Normal", "t"),
                      tvtp_indep = NULL,
                      init_prob = "ergodic",
                      std_method = c("hessian", "opg", "sandwich"),
                      optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
                      n_starts = 1L,
                      sort_regimes = FALSE,
                      time_index = NULL,
                      parallel = FALSE,
                      progress = FALSE,
                      control = list()) {
  dep_orig <- dep
  dep <- as.matrix(dep)
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  validate_finite_numeric(dep, "dep")
  if (ncol(dep) < 2L) {
    cli::cli_abort("`dep` must have at least 2 columns for {.fn ms_fit_mv}. Use {.fn ms_fit_matrix} for univariate models.")
  }
  if (!is.numeric(k) || length(k) != 1L || k < 2) {
    cli::cli_abort("`k` must be an integer >= 2.")
  }
  if (!is.numeric(n_starts) || length(n_starts) != 1L || n_starts < 1) {
    cli::cli_abort("`n_starts` must be a positive integer.")
  }

  k <- as.integer(k)
  n_starts <- as.integer(n_starts)
  nEq <- ncol(dep)
  nr <- nrow(dep)
  if (is.null(time_index)) {
    time_index <- extract_time_index(x = dep_orig, nr = nr)
  } else if (length(time_index) != nr) {
    cli::cli_abort("`length(time_index)` ({length(time_index)}) must equal `nrow(dep)` ({nr}).")
  }

  n_z <- 0L
  z_names <- NULL
  if (!is.null(tvtp_indep)) {
    tvtp_indep <- as.matrix(tvtp_indep)
    validate_finite_numeric(tvtp_indep, "tvtp_indep")
    if (nrow(tvtp_indep) != nr) {
      cli::cli_abort("`nrow(tvtp_indep)` ({nrow(tvtp_indep)}) must equal `nrow(dep)` ({nr}).")
    }
    n_z <- ncol(tvtp_indep)
    z_names <- colnames(tvtp_indep)
    if (is.null(z_names)) {
      z_names <- sprintf("z%d", seq_len(n_z))
      colnames(tvtp_indep) <- z_names
    }
  }

  if (!is.list(indep)) {
    indep <- rep(list(as.matrix(indep)), nEq)
  } else {
    indep <- lapply(indep, as.matrix)
  }
  if (length(indep) != nEq) {
    cli::cli_abort("`indep` list length ({length(indep)}) must equal `ncol(dep)` ({nEq}).")
  }

  if (!is.list(S)) {
    S <- rep(list(as.numeric(S)), nEq)
  } else {
    S <- lapply(S, as.numeric)
  }
  if (length(S) != nEq) {
    cli::cli_abort("`S` list length ({length(S)}) must equal `ncol(dep)` ({nEq}).")
  }

  indep_S_list <- vector("list", nEq)
  indep_nS_list <- vector("list", nEq)
  n_S <- integer(nEq)
  n_nS <- integer(nEq)
  theta0 <- numeric(0)

  for (eq in seq_len(nEq)) {
    validate_finite_numeric(indep[[eq]], sprintf("indep[[%d]]", eq))
    if (nrow(indep[[eq]]) != nr) {
      cli::cli_abort("`nrow(indep[[{eq}]])` ({nrow(indep[[eq]])}) must equal `nrow(dep)` ({nr}).")
    }
    if (ncol(indep[[eq]]) != length(S[[eq]])) {
      cli::cli_abort("`ncol(indep[[{eq}]])` ({ncol(indep[[eq]])}) must match `length(S[[{eq}]])` ({length(S[[eq]])}).")
    }
    if (!all(S[[eq]] %in% c(0, 1))) {
      cli::cli_abort("`S[[{eq}]]` must contain only `0` and `1` values.")
    }
    s_idx <- which(S[[eq]] == 1)
    ns_idx <- which(S[[eq]] == 0)
    n_S[eq] <- length(s_idx)
    n_nS[eq] <- length(ns_idx)
    indep_S_list[[eq]] <- indep[[eq]][, s_idx, drop = FALSE]
    indep_nS_list[[eq]] <- indep[[eq]][, ns_idx, drop = FALSE]

    ols_nS <- if (n_nS[eq] > 0L) unname(stats::lm(dep[, eq] ~ indep_nS_list[[eq]] - 1)$coefficients) else numeric(0)
    ols_nS[is.na(ols_nS)] <- 0
    ols_S <- if (n_S[eq] > 0L) unname(stats::lm(dep[, eq] ~ indep_S_list[[eq]] - 1)$coefficients) else numeric(0)
    ols_S[is.na(ols_S)] <- 0

    s_init <- numeric(0)
    if (n_S[eq] > 0L) {
      for (j in seq_len(k)) {
        s_init <- c(s_init, ols_S / j)
      }
    }
    theta0 <- c(theta0, ols_nS, s_init)
  }

  # Initial covariance parameters
  sds <- apply(dep, 2, stats::sd)
  sds <- pmax(sds, 1e-4)
  n_lower <- if (diag_cov) 0L else as.integer(nEq * (nEq - 1L) / 2L)
  scales <- seq(1.2, 0.8, length.out = k)
  for (j in seq_len(k)) {
    theta0 <- c(theta0, log(sds * scales[j]), rep(0, n_lower))
  }

  # Initial Student-t df (log(v - 2))
  if (dist == "t") {
    theta0 <- c(theta0, rep(log(8), k))
  }

  # Initial transition logits (constant or TVTP)
  initial_pii <- 0.9
  P0 <- matrix((1 - initial_pii) / (k - 1), nrow = k, ncol = k)
  diag(P0) <- initial_pii
  if (n_z > 0L) {
    for (j in seq_len(k)) {
      eta_j <- log(P0[1:(k - 1L), j] / P0[k, j])
      for (i in seq_len(k - 1L)) {
        g_ij <- rep(0, n_z)
        g_ij[1L] <- eta_j[i]
        theta0 <- c(theta0, g_ij)
      }
    }
  } else {
    for (j in seq_len(k)) {
      theta0 <- c(theta0, log(P0[1:(k - 1L), j] / P0[k, j]))
    }
  }

  neg_ll <- function(th) {
    -mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov,
                    dist = dist, tvtp_indep = tvtp_indep,
                    init_prob = init_prob, type = "optim")
  }

  can_use_em_mv <- (dist == "Normal" && n_z == 0L)
  optimizer_eff <- optimizer
  if (optimizer == "EM" && !can_use_em_mv) {
    cli::cli_warn("`optimizer = 'EM'` is only supported for Multivariate Normal models without TVTP; falling back to `BFGS`.")
    optimizer_eff <- "BFGS"
  }

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      starts_list[[s_idx]] <- theta0 + stats::rnorm(length(theta0), mean = 0, sd = 0.25)
    }
  }

  solve_single <- function(s_idx) {
    th_start <- starts_list[[s_idx]]
    if (optimizer_eff == "EM") {
      em_maxit <- if (!is.null(control$maxit)) as.integer(control$maxit) else 500L
      em_tol <- if (!is.null(control$reltol)) control$reltol else 1e-6
      em_res <- em_multivariate_normal(
        dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, th_start,
        diag_cov = diag_cov, init_prob = init_prob, maxit = em_maxit, tol = em_tol
      )
      return(list(par = em_res$par, value = -em_res$ll, convergence = em_res$convergence))
    }
    if (optimizer_eff == "EM-BFGS") {
      if (can_use_em_mv) {
        em_warm <- tryCatch(
          em_multivariate_normal(
            dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, th_start,
            diag_cov = diag_cov, init_prob = init_prob, maxit = 30L, tol = 1e-4
          ),
          error = function(e) NULL
        )
        if (!is.null(em_warm) && is.finite(em_warm$ll)) {
          th_start <- em_warm$par
        }
      }
      return(run_optimizer(th_start, neg_ll, optimizer = "BFGS", control = control))
    }
    run_optimizer(th_start, neg_ll, optimizer = optimizer_eff, control = control)
  }

  candidates <- run_multistart(
    n_starts = n_starts,
    worker_fn = function(i) tryCatch(solve_single(i), error = function(e) NULL),
    parallel = parallel,
    progress = progress
  )

  best_opt <- NULL
  for (cand in candidates) {
    if (!is.null(cand) && is.finite(cand$value)) {
      if (is.null(best_opt) || cand$value < best_opt$value) {
        best_opt <- cand
      }
    }
  }
  if (is.null(best_opt)) {
    cli::cli_abort("Multivariate optimization failed to produce a finite log-likelihood.")
  }

  filt_out <- mv_loglik_core(best_opt$par, dep, indep_S_list, indep_nS_list,
                             k, nEq, n_S, n_nS, diag_cov,
                             dist = dist, tvtp_indep = tvtp_indep,
                             init_prob = init_prob, type = "filtering")

  ll_fn <- function(th) {
    mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov,
                   dist = dist, tvtp_indep = tvtp_indep,
                   init_prob = init_prob, type = "optim")
  }
  log_ft_fn <- function(th) {
    mv_loglik_core(th, dep, indep_S_list, indep_nS_list, k, nEq, n_S, n_nS, diag_cov,
                   dist = dist, tvtp_indep = tvtp_indep,
                   init_prob = init_prob, type = "filtering")$log_ft
  }
  vcov_mat <- compute_unconstrained_vcov(best_opt$par, ll_fn, log_ft_fn, std_method = std_method)
  se_disp <- delta_method_se(
    vcov_mat, best_opt$par,
    function(th) mv_display_vector(th, k, nEq, n_S, n_nS, diag_cov, dist = dist, n_z = n_z)
  )
  Coeff_Std <- mv_unpack_display_se(se_disp, k, nEq, n_S, n_nS,
                                    dist = dist, n_z = n_z, z_names = z_names)

  smoothProb <- if (n_z > 0L) {
    kim_smoother_tvtp_cpp(filt_out$filtProb, filt_out$predProb, filt_out$Coeff$P_t)
  } else {
    kim_smoother_cpp(filt_out$filtProb, filt_out$predProb, filt_out$Coeff$P)
  }
  stateDur <- 1 / (1 - diag(filt_out$Coeff$P))

  fit_obj <- MS_MV_Model(
    filtProb = filt_out$filtProb,
    smoothProb = smoothProb,
    predProb = filt_out$predProb,
    Coeff = filt_out$Coeff,
    Coeff_Std = Coeff_Std,
    condMean = filt_out$condMean,
    condStd = filt_out$condStd,
    LL = -best_opt$value,
    k = k,
    nEq = nEq,
    paramVec = best_opt$par,
    stateDur = stateDur,
    nParameter = length(best_opt$par),
    sizeModel = list(
      nr = nr,
      nEq = nEq,
      n_S = n_S,
      n_nS = n_nS,
      S = S,
      eq_names = colnames(dep),
      has_tvtp = (n_z > 0L),
      n_z = n_z
    ),
    dep = dep,
    indep = indep,
    vcov = vcov_mat,
    convergence = best_opt$convergence,
    diag_cov = diag_cov,
    std_method = std_method,
    optimizer = optimizer_eff,
    init_prob = init_prob,
    time_index = time_index,
    distrib = dist,
    tvtp_indep = tvtp_indep,
    call = match.call()
  )

  if (!identical(sort_regimes, FALSE)) {
    by_arg <- if (isTRUE(sort_regimes)) "sigma" else as.character(sort_regimes)
    fit_obj <- ms_order_regimes(fit_obj, by = by_arg)
  }

  fit_obj
}

#' Simulate a Multivariate Markov Switching Process
#'
#' Simulates an `nEq`-equation Markov switching regression system with
#' Multivariate Normal innovations.
#'
#' @param nr Positive integer number of observations.
#' @param coeff Named list containing `P` (`k x k`), `S` (list of `nEq`
#'   `0`/`1` vectors), `nS_param` (list of `nEq` matrices), `S_param` (list of
#'   `nEq` matrices with `k` columns), and `covMat` (list of `k` symmetric
#'   positive-definite `nEq x nEq` covariance matrices).
#' @param k Integer number of regimes (`>= 2`).
#' @param init_prob Initial state distribution: `"ergodic"` (default), `"uniform"`,
#'   `"first"`, or numeric probability vector of length `k`.
#'
#' @return An S7 object of class [MS_MV_Simul].
#' @examples
#' set.seed(42)
#' coeff <- list(
#'   P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
#'   S = list(c(1, 0), c(1, 0)),
#'   nS_param = list(matrix(0.5, 1, 1), matrix(-0.3, 1, 1)),
#'   S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
#'   covMat = list(diag(c(0.25, 0.25)), diag(c(1.0, 1.0)))
#' )
#' sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
#' sim
#' @export
ms_simulate_mv <- function(nr, coeff, k = 2L, init_prob = "ergodic") {
  if (!is.numeric(nr) || length(nr) != 1L || nr <= 0) {
    cli::cli_abort("`nr` must be a positive integer.")
  }
  if (!is.matrix(coeff$P) || !identical(dim(coeff$P), c(as.integer(k), as.integer(k)))) {
    cli::cli_abort("`coeff$P` must be a {k} x {k} matrix.")
  }
  if (any(abs(colSums(coeff$P) - 1) > 1e-3) || any(coeff$P < 0) || any(coeff$P > 1)) {
    cli::cli_abort("Columns of `coeff$P` must be valid probability vectors summing to 1.")
  }

  nr <- as.integer(nr)
  k <- as.integer(k)
  nEq <- length(coeff$S)
  if (nEq < 2L) {
    cli::cli_abort("`coeff$S` must be a list of length >= 2 for multivariate simulation.")
  }

  u <- stats::runif(nr)
  States <- simulate_states_cpp(nr, coeff$P, u, init_prob = init_prob)

  indep <- vector("list", nEq)
  dep <- matrix(0, nrow = nr, ncol = nEq)

  err_list <- vector("list", k)
  for (j in seq_len(k)) {
    R_chol <- chol(coeff$covMat[[j]])
    err_list[[j]] <- matrix(stats::rnorm(nr * nEq), nrow = nr, ncol = nEq) %*% R_chol
  }

  for (eq in seq_len(nEq)) {
    S_eq <- coeff$S[[eq]]
    n_indep <- length(S_eq)
    X_eq <- matrix(stats::rnorm(nr * n_indep), nrow = nr, ncol = n_indep)
    indep[[eq]] <- X_eq
    s_idx <- which(S_eq == 1)
    ns_idx <- which(S_eq == 0)

    nS_contrib <- if (length(ns_idx) > 0L) as.numeric(X_eq[, ns_idx, drop = FALSE] %*% coeff$nS_param[[eq]]) else rep(0, nr)
    mu_eq <- nS_contrib
    for (j in seq_len(k)) {
      s_contrib <- if (length(s_idx) > 0L) as.numeric(X_eq[, s_idx, drop = FALSE] %*% coeff$S_param[[eq]][, j]) else rep(0, nr)
      mu_eq <- mu_eq + States[, j] * (s_contrib + err_list[[j]][, eq])
    }
    dep[, eq] <- mu_eq
  }

  MS_MV_Simul(
    nr = nr,
    dep = dep,
    indep = indep,
    Coeff = coeff,
    S = coeff$S,
    trueStates = States,
    k = k,
    nEq = nEq
  )
}

#' Forecast from a Fitted Multivariate `MS_MV_Model`
#'
#' Computes 1-step or multi-step ahead forecasts of conditional means,
#' conditional standard deviations, regime covariance matrices (including
#' between-regime variance via the Law of Total Variance), and state
#' probabilities. For MS-VAR models fitted with [ms_var_fit()], omitting
#' `newdata` performs dynamic multi-step forecasting.
#'
#' @param object An S7 object of class [MS_MV_Model].
#' @param newdata Optional list of `nEq` matrices (or a single matrix shared
#'   across equations) with either 1 row or `n_ahead` rows. May be omitted
#'   (`NULL`) for MS-VAR models fitted via [ms_var_fit()] to run dynamic
#'   multi-step forecasting.
#' @param n_ahead Positive integer forecast horizon (default `1L`).
#' @param method Forecasting method when running dynamic MS-VAR forecasts:
#'   `"analytic"` (recursive conditional expectation, default) or `"simulate"`
#'   (Monte Carlo simulation with predictive intervals).
#' @param n_sim Integer number of Monte Carlo paths when `method = "simulate"`
#'   (default `500L`).
#' @param level Confidence level for simulation intervals (default `0.95`).
#'
#' @return A named list with `condMean` (`n_ahead x nEq`), `condStd`
#'   (`n_ahead x nEq`), `condCov` (list of `n_ahead` covariance matrices), and
#'   `stateProb` (`n_ahead x k`), plus `lower` and `upper` when
#'   `method = "simulate"`.
#' @examples
#' set.seed(42)
#' coeff <- list(
#'   P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
#'   S = list(c(1, 0), c(1, 0)),
#'   nS_param = list(matrix(0.5, 1, 1), matrix(-0.3, 1, 1)),
#'   S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
#'   covMat = list(diag(c(0.25, 0.25)), diag(c(1.0, 1.0)))
#' )
#' sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
#' fit <- ms_fit_mv(sim@dep, sim@indep, S = coeff$S, k = 2, diag_cov = TRUE)
#' newdata <- list(matrix(c(1, 0), 1, 2), matrix(c(1, 0), 1, 2))
#' fc <- ms_forecast_mv(fit, newdata = newdata, n_ahead = 2)
#' fc$condMean
#' @export
ms_forecast_mv <- function(object, newdata = NULL, n_ahead = 1L,
                           method = c("analytic", "simulate"),
                           n_sim = 500L, level = 0.95) {
  if (!S7::S7_inherits(object, MS_MV_Model)) {
    cli::cli_abort("`object` must be an S7 object of class {.cls MS_MV_Model}.")
  }
  method <- match.arg(method)
  if (!is.numeric(n_ahead) || length(n_ahead) != 1L || n_ahead < 1) {
    cli::cli_abort("`n_ahead` must be a positive integer.")
  }
  n_ahead <- as.integer(n_ahead)
  nEq <- object@nEq
  k <- object@k
  Coeff <- object@Coeff
  cur_prob_init <- as.numeric(object@filtProb[object@sizeModel$nr, ])

  # Dynamic MS-VAR forecasting when newdata is NULL
  if (is.null(newdata)) {
    if (!isTRUE(object@sizeModel$is_var)) {
      cli::cli_abort("`newdata` is required unless `object` was fitted with {.fn ms_var_fit}.")
    }
    n_lag <- object@sizeModel$n_lag
    has_int <- isTRUE(object@sizeModel$intercept)
    dep_tail <- object@dep[(nrow(object@dep) - n_lag + 1L):nrow(object@dep), , drop = FALSE]

    build_var_x <- function(hist_mat) {
      # hist_mat has n_lag rows ordered oldest -> newest; lag 1 is row n_lag
      lags <- numeric(0)
      for (l in seq_len(n_lag)) {
        lags <- c(lags, hist_mat[n_lag - l + 1L, ])
      }
      if (has_int) c(1, lags) else lags
    }

    if (method == "simulate") {
      n_sim <- as.integer(n_sim)
      chol_list <- lapply(Coeff$covMat, chol)
      draws <- array(0, dim = c(n_ahead, nEq, n_sim))
      state_counts <- matrix(0, nrow = n_ahead, ncol = k)

      for (s in seq_len(n_sim)) {
        hist_s <- dep_tail
        cur_state <- sample.int(k, size = 1L, prob = cur_prob_init)
        for (h in seq_len(n_ahead)) {
          cur_state <- sample.int(k, size = 1L, prob = Coeff$P[, cur_state])
          state_counts[h, cur_state] <- state_counts[h, cur_state] + 1
          x_h <- build_var_x(hist_s)
          y_h <- numeric(nEq)
          eps_h <- as.numeric(stats::rnorm(nEq) %*% chol_list[[cur_state]])
          for (eq in seq_len(nEq)) {
            S_eq <- object@sizeModel$S[[eq]]
            s_idx <- which(S_eq == 1)
            ns_idx <- which(S_eq == 0)
            nS_part <- if (length(ns_idx) > 0L) sum(x_h[ns_idx] * as.numeric(Coeff$indep_nS[[eq]])) else 0
            s_part <- if (length(s_idx) > 0L) sum(x_h[s_idx] * as.numeric(Coeff$indep_S[[eq]][, cur_state])) else 0
            y_h[eq] <- nS_part + s_part + eps_h[eq]
          }
          draws[h, , s] <- y_h
          if (n_lag > 1L) {
            hist_s <- rbind(hist_s[-1L, , drop = FALSE], y_h)
          } else {
            hist_s[1L, ] <- y_h
          }
        }
      }

      alpha <- (1 - level) / 2
      condMean <- matrix(0, nrow = n_ahead, ncol = nEq)
      condStd <- matrix(0, nrow = n_ahead, ncol = nEq)
      lower <- matrix(0, nrow = n_ahead, ncol = nEq)
      upper <- matrix(0, nrow = n_ahead, ncol = nEq)
      condCov <- vector("list", n_ahead)
      for (h in seq_len(n_ahead)) {
        M_h <- t(draws[h, , ]) # n_sim x nEq
        condMean[h, ] <- colMeans(M_h)
        cov_h <- stats::cov(M_h)
        condCov[[h]] <- cov_h
        condStd[h, ] <- sqrt(pmax(diag(cov_h), 0))
        lower[h, ] <- apply(M_h, 2L, stats::quantile, probs = alpha)
        upper[h, ] <- apply(M_h, 2L, stats::quantile, probs = 1 - alpha)
      }
      colnames(condMean) <- colnames(condStd) <- colnames(lower) <- colnames(upper) <- object@sizeModel$eq_names
      return(list(
        condMean = condMean,
        condStd = condStd,
        condCov = condCov,
        stateProb = state_counts / n_sim,
        lower = lower,
        upper = upper
      ))
    }

    # Analytic recursive MS-VAR forecast
    condMean <- matrix(0, nrow = n_ahead, ncol = nEq)
    condStd <- matrix(0, nrow = n_ahead, ncol = nEq)
    condCov <- vector("list", n_ahead)
    stateProb <- matrix(0, nrow = n_ahead, ncol = k)
    cur_prob <- cur_prob_init
    hist_cur <- dep_tail

    for (h in seq_len(n_ahead)) {
      cur_prob <- as.numeric(Coeff$P %*% cur_prob)
      stateProb[h, ] <- cur_prob
      x_h <- build_var_x(hist_cur)

      state_mu <- matrix(0, nrow = k, ncol = nEq)
      for (eq in seq_len(nEq)) {
        S_eq <- object@sizeModel$S[[eq]]
        s_idx <- which(S_eq == 1)
        ns_idx <- which(S_eq == 0)
        nS_part <- if (length(ns_idx) > 0L) sum(x_h[ns_idx] * as.numeric(Coeff$indep_nS[[eq]])) else 0
        for (j in seq_len(k)) {
          s_part <- if (length(s_idx) > 0L) sum(x_h[s_idx] * as.numeric(Coeff$indep_S[[eq]][, j])) else 0
          state_mu[j, eq] <- nS_part + s_part
        }
      }

      mu_bar <- as.numeric(cur_prob %*% state_mu)
      condMean[h, ] <- mu_bar

      cov_h <- matrix(0, nrow = nEq, ncol = nEq)
      for (j in seq_len(k)) {
        d_j <- state_mu[j, ] - mu_bar
        cov_h <- cov_h + cur_prob[j] * (Coeff$covMat[[j]] + tcrossprod(d_j))
      }
      condCov[[h]] <- cov_h
      condStd[h, ] <- sqrt(pmax(diag(cov_h), 0))

      if (n_lag > 1L) {
        hist_cur <- rbind(hist_cur[-1L, , drop = FALSE], mu_bar)
      } else {
        hist_cur[1L, ] <- mu_bar
      }
    }
    colnames(condMean) <- colnames(condStd) <- object@sizeModel$eq_names
    return(list(condMean = condMean, condStd = condStd, condCov = condCov, stateProb = stateProb))
  }

  # Exogenous newdata forecast
  if (!is.list(newdata)) {
    newdata <- rep(list(as.matrix(newdata)), nEq)
  } else {
    newdata <- lapply(newdata, as.matrix)
  }
  if (length(newdata) != nEq) {
    cli::cli_abort("`newdata` list length ({length(newdata)}) must equal `nEq` ({nEq}).")
  }

  if (nrow(newdata[[1L]]) > 1L && n_ahead == 1L) {
    n_ahead <- nrow(newdata[[1L]])
  }
  for (eq in seq_len(nEq)) {
    if (nrow(newdata[[eq]]) == 1L && n_ahead > 1L) {
      newdata[[eq]] <- newdata[[eq]][rep(1L, n_ahead), , drop = FALSE]
    }
    if (nrow(newdata[[eq]]) != n_ahead) {
      cli::cli_abort("`nrow(newdata[[{eq}]])` must be 1 or equal to `n_ahead` ({n_ahead}).")
    }
  }

  condMean <- matrix(0, nrow = n_ahead, ncol = nEq)
  condStd <- matrix(0, nrow = n_ahead, ncol = nEq)
  condCov <- vector("list", n_ahead)
  stateProb <- matrix(0, nrow = n_ahead, ncol = k)

  cur_prob <- cur_prob_init

  for (h in seq_len(n_ahead)) {
    cur_prob <- as.numeric(Coeff$P %*% cur_prob)
    stateProb[h, ] <- cur_prob

    state_mu <- matrix(0, nrow = k, ncol = nEq)
    for (eq in seq_len(nEq)) {
      S_eq <- object@sizeModel$S[[eq]]
      s_idx <- which(S_eq == 1)
      ns_idx <- which(S_eq == 0)
      x_h <- newdata[[eq]][h, , drop = FALSE]
      nS_part <- if (length(ns_idx) > 0L) as.numeric(x_h[, ns_idx, drop = FALSE] %*% Coeff$indep_nS[[eq]]) else 0
      for (j in seq_len(k)) {
        s_part <- if (length(s_idx) > 0L) as.numeric(x_h[, s_idx, drop = FALSE] %*% Coeff$indep_S[[eq]][, j]) else 0
        state_mu[j, eq] <- nS_part + s_part
      }
    }

    mu_bar <- as.numeric(cur_prob %*% state_mu)
    condMean[h, ] <- mu_bar

    cov_h <- matrix(0, nrow = nEq, ncol = nEq)
    for (j in seq_len(k)) {
      d_j <- state_mu[j, ] - mu_bar
      cov_h <- cov_h + cur_prob[j] * (Coeff$covMat[[j]] + tcrossprod(d_j))
    }
    condCov[[h]] <- cov_h
    condStd[h, ] <- sqrt(pmax(diag(cov_h), 0))
  }

  list(condMean = condMean, condStd = condStd, condCov = condCov, stateProb = stateProb)
}
