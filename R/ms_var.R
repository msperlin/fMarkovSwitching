#' Fit a Markov Switching Autoregressive or VAR Model (MS-AR / MS-VAR)
#'
#' Convenience wrapper that constructs lagged design matrices for a univariate
#' Markov switching autoregressive model (MS-AR, when `dep` has 1 column) or a
#' multivariate Markov switching vector autoregression (MS-VAR, when `dep` has
#' 2 or more columns). Supports Krolzig-style switching specifications
#' (intercept-only MSI, autoregressive-only MSA, or all coefficients switching),
#' homoskedastic or heteroskedastic regimes, and dynamic multi-step forecasting
#' via [ms_forecast()] / `predict()`.
#'
#' @param dep Numeric vector or matrix (`nr x nEq`) of endogenous time series.
#' @param n_lag Positive integer number of autoregressive lags (`>= 1`).
#' @param k Integer number of regimes (`>= 2`).
#' @param intercept Logical; include an intercept in each equation? Default `TRUE`.
#' @param type Character specifying the autoregressive regime-switching form for
#'   univariate MS-AR models: `"MSI"` (default, Markov-Switching Intercept /
#'   Krolzig specification) or `"MSM"` (Hamilton 1989 exact Markov-Switching
#'   Mean specification \eqn{y_t - \mu_{S_t} = \sum_{l=1}^p \phi_l (y_{t-l} - \mu_{S_{t-l}}) + \sigma_{S_t}\varepsilon_t},
#'   estimated via exact \eqn{k^{p+1}} state-space expansion).
#' @param switching Character specifying which mean coefficients switch across
#'   regimes: `"all"` (default, intercept and AR lags switch), `"intercept"`
#'   (MSI-AR / MSI-VAR: only intercept switches), `"ar"` (MSA-AR / MSA-VAR:
#'   only AR lags switch), or a custom `0`/`1` numeric vector of length
#'   `intercept + n_lag * ncol(dep)`.
#' @param switching_sigma Logical; for univariate MS-AR, should error variance
#'   switch across regimes? Default `TRUE`.
#' @param switching_dist Logical; for univariate MS-AR with `"t"`, `"GED"`,
#'   `"st"`, or `"sGED"` errors, should the tail/shape (and skewness) parameters
#'   switch across regimes? Default `TRUE`.
#' @param const_coeff Optional named list of fixed parameter constraints
#'   (`indep_nS`, `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) for univariate
#'   MS-AR models, where `NA` entries are estimated and numeric entries are held
#'   fixed.
#' @param diag_cov Logical; for MS-VAR (`nEq >= 2`), estimate diagonal (`TRUE`)
#'   or full (`FALSE`) regime covariance matrices.
#' @param dist Error distribution for univariate MS-AR (`"Normal"`, `"t"`, `"GED"`,
#'   `"sNormal"`, `"st"`, `"sGED"`) or multivariate MS-VAR (`"Normal"` or `"t"`).
#' @param tvtp_indep Optional numeric matrix (`nrow(dep) x n_z` or `(nrow(dep) - n_lag) x n_z`)
#'   of covariates driving Time-Varying Transition Probabilities (TVTP).
#' @param init_prob Initial state probability specification (`"ergodic"`,
#'   `"uniform"`, `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`,
#'   `"nlminb"`, `"EM"`, or `"EM-BFGS"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps (length `nrow(dep)`
#'   or `nrow(dep) - n_lag`). Automatically extracted for `ts`/`zoo`/`xts` inputs.
#' @param parallel Logical; parallelize multi-start optimization on Unix
#'   (capped at 2 cores per CRAN policy)? Default `FALSE`.
#' @param progress Logical; show `cli` progress bar during multi-start?
#' @param control Optional list of optimizer control parameters.
#'
#' @return An [MS_Model] (when `dep` is univariate) or an [MS_MV_Model] (when
#'   `dep` is multivariate).
#' @seealso [ms_fit()], [ms_fit_mv()], [ms_forecast()], [ms_irf()], [ms_filter()]
#' @export
#' @examples
#' data(gnp_hamilton)
#' gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
#' fit_ar <- ms_var_fit(gnp_growth, n_lag = 1, k = 2, intercept = TRUE)
#' summary(fit_ar)
ms_var_fit <- function(dep, n_lag = 1L, k = 2L, intercept = TRUE,
                       type = c("MSI", "MSM"),
                       switching = "all",
                       switching_sigma = TRUE,
                       switching_dist = TRUE,
                       const_coeff = NULL,
                       diag_cov = FALSE,
                       dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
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
  type <- match.arg(type)
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  validate_finite_numeric(dep, "dep")
  if (!is.numeric(n_lag) || length(n_lag) != 1L || n_lag < 1) {
    cli::cli_abort("{.arg n_lag} must be a positive integer >= 1.")
  }
  n_lag <- as.integer(n_lag)
  nr <- nrow(dep)
  nEq <- ncol(dep)
  if (nr <= n_lag + 2L) {
    cli::cli_abort("{.arg dep} has too few observations ({nr}) for {.arg n_lag} = {n_lag}.")
  }

  dep_trimmed <- dep[(n_lag + 1L):nr, , drop = FALSE]
  nr_eff <- nrow(dep_trimmed)

  if (is.null(time_index)) {
    ti_full <- extract_time_index(x = dep_orig, nr = nr)
    time_index_eff <- if (!is.null(ti_full)) ti_full[(n_lag + 1L):nr] else NULL
  } else if (length(time_index) == nr) {
    time_index_eff <- time_index[(n_lag + 1L):nr]
  } else if (length(time_index) == nr_eff) {
    time_index_eff <- time_index
  } else {
    cli::cli_abort("{.code length(time_index)} ({length(time_index)}) must equal {nr} or {nr_eff}.")
  }

  lag_blocks <- vector("list", n_lag)
  lag_names <- character(0)
  base_names <- if (!is.null(colnames(dep))) colnames(dep) else sprintf("y%d", seq_len(nEq))
  for (l in seq_len(n_lag)) {
    lag_blocks[[l]] <- dep[(n_lag + 1L - l):(nr - l), , drop = FALSE]
    lag_names <- c(lag_names, sprintf("%s_lag%d", base_names, l))
  }
  X_lags <- do.call(cbind, lag_blocks)
  colnames(X_lags) <- lag_names

  if (isTRUE(intercept)) {
    X <- cbind("(Intercept)" = rep(1, nr_eff), X_lags)
  } else {
    X <- X_lags
  }

  n_cols <- ncol(X)
  if (is.character(switching) && length(switching) == 1L) {
    switching <- match.arg(switching, c("all", "intercept", "ar"))
    if (switching == "all") {
      S_vec <- rep(1L, n_cols)
    } else if (switching == "intercept") {
      if (!isTRUE(intercept)) {
        cli::cli_abort("{.arg switching} = {.val intercept} requires {.arg intercept} = {.val TRUE}.")
      }
      S_vec <- c(1L, rep(0L, n_cols - 1L))
    } else {
      # "ar"
      if (isTRUE(intercept)) {
        S_vec <- c(0L, rep(1L, n_cols - 1L))
      } else {
        S_vec <- rep(1L, n_cols)
      }
    }
  } else if (is.numeric(switching)) {
    if (length(switching) != n_cols) {
      cli::cli_abort("Numeric {.arg switching} vector must have length {n_cols}.")
    }
    S_vec <- as.integer(switching)
  } else {
    cli::cli_abort("{.arg switching} must be {.val all}, {.val intercept}, {.val ar}, or a {.code 0}/{.code 1} vector.")
  }

  tvtp_eff <- NULL
  if (!is.null(tvtp_indep)) {
    tvtp_indep <- as.matrix(tvtp_indep)
    if (nrow(tvtp_indep) == nr) {
      tvtp_eff <- tvtp_indep[(n_lag + 1L):nr, , drop = FALSE]
    } else if (nrow(tvtp_indep) == nr_eff) {
      tvtp_eff <- tvtp_indep
    } else {
      cli::cli_abort("{.code nrow(tvtp_indep)} ({nrow(tvtp_indep)}) must equal {nr} or {nr_eff}.")
    }
  }

  if (type == "MSM") {
    if (nEq > 1L) {
      cli::cli_abort("{.arg type} = {.val MSM} is currently supported for univariate MS-AR models ({.code ncol(dep) == 1}).")
    }
    if (!is.null(tvtp_indep)) {
      cli::cli_abort("{.arg type} = {.val MSM} does not currently support {.arg tvtp_indep}.")
    }
    fit <- ms_msm_ar_fit(
      dep = dep_trimmed[, 1L],
      X_lags = X_lags,
      n_lag = n_lag,
      k = k,
      dist = dist,
      switching_sigma = switching_sigma,
      switching_dist = switching_dist,
      const_coeff = const_coeff,
      init_prob = init_prob,
      std_method = std_method,
      optimizer = optimizer,
      n_starts = n_starts,
      sort_regimes = sort_regimes,
      time_index = time_index_eff,
      parallel = parallel,
      progress = progress,
      control = control
    )
    fit@call <- match.call()
    return(fit)
  }

  if (nEq == 1L) {
    fit <- ms_fit_matrix(
      dep = dep_trimmed,
      indep = X,
      S = S_vec,
      k = k,
      dist = dist,
      switching_sigma = switching_sigma,
      switching_dist = switching_dist,
      const_coeff = const_coeff,
      tvtp_indep = tvtp_eff,
      init_prob = init_prob,
      std_method = std_method,
      optimizer = optimizer,
      n_starts = n_starts,
      sort_regimes = sort_regimes,
      time_index = time_index_eff,
      parallel = parallel,
      progress = progress,
      control = control
    )
    fit@sizeModel$n_lag <- n_lag
    fit@sizeModel$is_var <- TRUE
    fit@sizeModel$ar_type <- "MSI"
    fit@sizeModel$intercept <- isTRUE(intercept)
    fit@call <- match.call()
    return(fit)
  }

  if (!(dist %in% c("Normal", "t"))) {
    cli::cli_abort("Multivariate MS-VAR supports {.arg dist} = {.val Normal} or {.val t}.")
  }
  if (!is.null(const_coeff) || !isTRUE(switching_dist)) {
    cli::cli_warn("{.arg const_coeff} and {.arg switching_dist} are only supported for univariate MS-AR models and are ignored for MS-VAR.")
  }

  fit <- ms_fit_mv(
    dep = dep_trimmed,
    indep = X,
    S = S_vec,
    k = k,
    diag_cov = diag_cov,
    dist = dist,
    tvtp_indep = tvtp_eff,
    init_prob = init_prob,
    std_method = std_method,
    optimizer = optimizer,
    n_starts = n_starts,
    sort_regimes = sort_regimes,
    time_index = time_index_eff,
    parallel = parallel,
    progress = progress,
    control = control
  )
  fit@sizeModel$n_lag <- n_lag
  fit@sizeModel$is_var <- TRUE
  fit@sizeModel$ar_type <- "MSI"
  fit@sizeModel$intercept <- isTRUE(intercept)
  fit@call <- match.call()
  fit
}

# ---- Internal exact Hamilton (1989) MSM(k)-AR(p) estimator ----

msm_build_state_table <- function(k, p) {
  M <- as.integer(k^(p + 1L))
  # Each row m (1..M) holds (s_0, s_1, ..., s_p) in 1..k where s_l = S_{t-l}
  grid <- as.matrix(expand.grid(rep(list(seq_len(k)), p + 1L)))
  colnames(grid) <- paste0("lag", 0:p)
  # Precompute transition mapping: for each target state m_to, which source states m_from can reach it
  # m_to = (s_0, s_1, ..., s_p) reachable from m_from = (s_1, ..., s_p, s_{p+1})
  powers <- as.integer(k^(0:p))
  from_map <- matrix(0L, nrow = M, ncol = k)
  for (m_to in seq_len(M)) {
    s_to <- grid[m_to, ]
    base_idx <- sum((s_to[2:(p + 1L)] - 1L) * powers[1:p])
    for (s_old in seq_len(k)) {
      from_map[m_to, s_old] <- base_idx + (s_old - 1L) * powers[p + 1L] + 1L
    }
  }
  list(M = M, grid = grid, from_map = from_map)
}

msm_expand_P <- function(P, st_tbl, k) {
  M <- st_tbl$M
  grid <- st_tbl$grid
  from_map <- st_tbl$from_map
  P_exp <- matrix(0, nrow = M, ncol = M)
  for (m_to in seq_len(M)) {
    s0 <- grid[m_to, 1L]
    s1 <- grid[m_to, 2L]
    p_val <- P[s0, s1]
    for (c_idx in seq_len(k)) {
      P_exp[m_to, from_map[m_to, c_idx]] <- p_val
    }
  }
  P_exp
}

msm_expand_init_prob <- function(P, st_tbl, init_prob, p) {
  ip_base <- resolve_init_prob(init_prob, P)
  M <- st_tbl$M
  grid <- st_tbl$grid
  ip_exp <- numeric(M)
  for (m in seq_len(M)) {
    s <- grid[m, ]
    prob <- ip_base[s[p + 1L]]
    for (l in p:1L) {
      prob <- prob * P[s[l], s[l + 1L]]
    }
    ip_exp[m] <- prob
  }
  tot <- sum(ip_exp)
  if (!is.finite(tot) || tot <= 0) rep(1 / M, M) else ip_exp / tot
}

msm_marginalize <- function(prob_exp, st_tbl, k) {
  nr <- nrow(prob_exp)
  out <- matrix(0, nrow = nr, ncol = k)
  s0 <- st_tbl$grid[, 1L]
  for (j in seq_len(k)) {
    cols <- which(s0 == j)
    out[, j] <- rowSums(prob_exp[, cols, drop = FALSE])
  }
  out
}

ms_msm_ar_fit <- function(dep, X_lags, n_lag, k, dist, switching_sigma,
                          switching_dist = TRUE, const_coeff = NULL,
                          init_prob, std_method, optimizer, n_starts,
                          sort_regimes, time_index, parallel, progress, control) {
  k <- as.integer(k)
  p <- as.integer(n_lag)
  nr <- length(dep)
  M <- as.integer(k^(p + 1L))
  if (M > 512L) {
    cli::cli_abort(
      "MSM({k})-AR({p}) requires {M} expanded states (limit is 512). Use {.arg type} = {.val MSI} or smaller {.arg k}/{.arg n_lag}."
    )
  }

  st_tbl <- msm_build_state_table(k, p)
  s0_idx <- as.integer(st_tbl$grid[, 1L])
  s1_idx <- as.integer(st_tbl$grid[, 2L])
  s_lag_idx <- st_tbl$grid[, 2:(p + 1L), drop = FALSE]
  from_map <- st_tbl$from_map
  use_sparse <- exists("hamilton_filter_sparse_cpp", mode = "function")

  # Parameter specification: indep_nS = phi (p), indep_S = mu (1 x k), sigma (k or 1), dist params, P
  spec <- build_param_spec(
    k = k, n_S = 1L, n_nS = p, dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    const_coeff = const_coeff,
    n_z = 0L
  )

  # Initialize from OLS AR(p)
  ols_fit <- stats::lm.fit(cbind(1, X_lags), dep)
  ols_c <- ols_fit$coefficients
  ols_c[is.na(ols_c)] <- 0
  phi0 <- ols_c[-1L]
  mu_bar <- mean(dep, na.rm = TRUE)
  sd_y <- max(stats::sd(dep, na.rm = TRUE), 1e-4)
  mu0 <- mu_bar + sd_y * seq(-0.5, 0.5, length.out = k)
  sigma0 <- if (switching_sigma) sd_y * seq(1.1, 0.8, length.out = k) else rep(sd_y, k)
  initial_pii <- 0.85
  P0_free <- rep((1 - initial_pii) / (k - 1), k * (k - 1L))
  P0_free[seq(1L, k * (k - 1L), by = k)] <- initial_pii
  bdist <- base_sym_dist(dist)
  dp0 <- if (bdist == "t") rep(10, k) else if (bdist == "GED") rep(0.5, k) else numeric(0)
  sk0 <- if (is_skew_dist(dist)) rep(1, k) else numeric(0)

  param0 <- c(sigma0, phi0, mu0, dp0, sk0, P0_free)
  theta0 <- pack_free_unconstrained(param0, spec)

  msm_eval <- function(theta_free, type = c("optim", "filtering", "log_ft")) {
    type <- match.arg(type)
    raw_p <- unpack_free_unconstrained(theta_free, spec)
    Coeff <- unpack_raw_params(raw_p, k = k, n_S = 1L, n_nS = p, dist = dist, n_z = 0L)
    mu_vec <- as.numeric(Coeff$indep_S[1L, ])
    phi_vec <- as.numeric(Coeff$indep_nS[, 1L])
    sig_vec <- as.numeric(Coeff$sigma[1L, ])

    ar_part <- as.numeric(X_lags %*% phi_vec)
    # State-dependent intercept for each expanded state m = (s0, s1, ..., sp):
    # c_m = mu[s0] - sum_{l=1}^p phi[l] * mu[s_l]
    c_m <- mu_vec[s0_idx]
    for (l in seq_len(p)) {
      c_m <- c_m - phi_vec[l] * mu_vec[s_lag_idx[, l]]
    }
    cond_mean_exp <- outer(ar_part, c_m, "+") # nr x M
    sig_exp <- sig_vec[s0_idx]
    dp_exp <- if (bdist == "t") {
      as.numeric(Coeff$v[1L, s0_idx])
    } else if (bdist == "GED") {
      as.numeric(Coeff$K[1L, s0_idx])
    } else {
      rep(0, M)
    }
    sk_exp <- if (is_skew_dist(dist)) as.numeric(Coeff$skew[1L, s0_idx]) else rep(1, M)

    ll_mat <- univariate_log_densities_cpp(
      dep = dep,
      cond_mean = cond_mean_exp,
      sigma = sig_exp,
      dist_param = dp_exp,
      dist = dist,
      skew = sk_exp
    )
    ip_exp <- msm_expand_init_prob(Coeff$P, st_tbl, init_prob, p)

    if (use_sparse) {
      hf <- hamilton_filter_sparse_cpp(
        log_dens = ll_mat,
        P = Coeff$P,
        from_map = from_map,
        s_cur = s0_idx,
        s_prev = s1_idx,
        init_prob = ip_exp
      )
    } else {
      P_exp <- msm_expand_P(Coeff$P, st_tbl, k)
      hf <- .Call(`_markovswitch_hamilton_filter_c`, ll_mat, P_exp, ip_exp)
    }
    if (type == "optim") {
      return(hf$ll)
    }
    if (type == "log_ft") {
      return(hf$log_ft)
    }

    if (use_sparse) {
      P_exp <- msm_expand_P(Coeff$P, st_tbl, k)
    }
    fp_exp <- if (!is.null(hf$filt_prob)) hf$filt_prob else hf$filtProb
    pp_exp <- if (!is.null(hf$pred_prob)) hf$pred_prob else hf$predProb
    smooth_exp <- kim_smoother_cpp(fp_exp, pp_exp, P_exp)
    filt_k <- msm_marginalize(fp_exp, st_tbl, k)
    pred_k <- msm_marginalize(pp_exp, st_tbl, k)
    smooth_k <- msm_marginalize(smooth_exp, st_tbl, k)

    var_k <- regime_innovation_var(Coeff, dist)
    var_exp <- var_k[s0_idx]
    filt_mom <- mixture_moments(fp_exp, cond_mean_exp, var_exp)

    list(
      LL = hf$ll,
      log_ft = hf$log_ft,
      filtProb = filt_k,
      predProb = pred_k,
      smoothProb = smooth_k,
      condMean = filt_mom$mean,
      condStd = filt_mom$std,
      Coeff = Coeff
    )
  }

  opt_eff <- if (optimizer %in% c("EM", "EM-BFGS")) "BFGS" else optimizer
  neg_ll <- function(th) -msm_eval(th, type = "optim")

  starts_list <- vector("list", n_starts)
  starts_list[[1L]] <- theta0
  if (n_starts > 1L) {
    for (s_idx in 2:n_starts) {
      starts_list[[s_idx]] <- theta0 + stats::rnorm(length(theta0), mean = 0, sd = 0.25)
    }
  }

  candidates <- run_multistart(
    n_starts = n_starts,
    worker_fn = function(i) tryCatch(run_optimizer(starts_list[[i]], neg_ll, optimizer = opt_eff, control = control), error = function(e) NULL),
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
    cli::cli_abort("MSM-AR optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "MSM-AR optimization did not report full convergence ({.arg convergence} = {best_opt$convergence}). Consider increasing {.arg n_starts} or adjusting {.arg control}."
    )
  }

  theta_hat <- best_opt$par
  param_hat <- unpack_free_unconstrained(theta_hat, spec)
  res_filt <- msm_eval(theta_hat, type = "filtering")

  vcov_unc <- compute_unconstrained_vcov(
    theta_hat,
    function(th) msm_eval(th, type = "optim"),
    function(th) msm_eval(th, type = "log_ft"),
    std_method = std_method
  )
  se_disp <- delta_method_se(vcov_unc, theta_hat, function(th) unpack_display_params(th, spec))
  Coeff_Std <- unpack_display_se(se_disp, spec)

  X_full <- cbind("(Mean)" = rep(1, nr), X_lags)
  S_full <- c(1L, rep(0L, p))
  stateDur <- 1 / (1 - diag(res_filt$Coeff$P))

  fit_obj <- MS_Model(
    filtProb = res_filt$filtProb,
    smoothProb = res_filt$smoothProb,
    predProb = res_filt$predProb,
    Coeff = res_filt$Coeff,
    condMean = res_filt$condMean,
    condStd = res_filt$condStd,
    Coeff_Std = Coeff_Std,
    LL = res_filt$LL,
    k = k,
    paramVec = param_hat,
    stateDur = stateDur,
    nParameter = spec$n_free,
    sizeModel = list(
      n_nS = p,
      n_S = 1L,
      nr = nr,
      nIndep = p + 1L,
      S_S = 1L,
      S_nS = seq_len(p) + 1L,
      S = as.numeric(S_full),
      switching_sigma = switching_sigma,
      switching_dist = switching_dist,
      has_tvtp = FALSE,
      n_z = 0L,
      n_lag = p,
      is_var = TRUE,
      ar_type = "MSM",
      intercept = TRUE
    ),
    distrib = dist,
    dep = matrix(dep, ncol = 1L),
    indep = X_full,
    vcov = vcov_unc,
    convergence = best_opt$convergence,
    std_method = std_method,
    optimizer = opt_eff,
    init_prob = init_prob,
    time_index = time_index
  )

  if (!identical(sort_regimes, FALSE)) {
    by_arg <- if (isTRUE(sort_regimes)) "indep_S" else as.character(sort_regimes)
    fit_obj <- ms_order_regimes(fit_obj, by = by_arg)
  }

  fit_obj
}
