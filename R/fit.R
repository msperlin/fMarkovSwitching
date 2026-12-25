# Internal helpers for Delta-method parameter covariance, optimization, and input validation

validate_finite_numeric <- function(x, name) {
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg {name}} must be numeric.")
  }
  if (anyNA(x) || any(!is.finite(x))) {
    cli::cli_abort("{.arg {name}} must not contain {.val NA}, {.val NaN}, or infinite values.")
  }
}

# Allow NA in dependent series (handled natively by the Hamilton filter),
# while still rejecting NaN/Inf and requiring enough finite observations.
validate_dep_numeric <- function(x, name = "dep") {
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg {name}} must be numeric.")
  }
  non_na <- x[!is.na(x)]
  if (any(is.nan(x)) || any(is.infinite(non_na))) {
    cli::cli_abort("{.arg {name}} must not contain {.val NaN} or infinite values.")
  }
  if (length(non_na) < 3L) {
    cli::cli_abort("{.arg {name}} must contain at least 3 non-missing finite observations.")
  }
}

# Extract a time index from a ts/zoo/xts object or a Date/POSIXt column in a data.frame
extract_time_index <- function(x = NULL, data = NULL, nr = NULL) {
  if (!is.null(x)) {
    if (stats::is.ts(x)) {
      return(as.numeric(stats::time(x)))
    }
    idx <- attr(x, "index", exact = TRUE)
    if (!is.null(idx) && (is.null(nr) || length(idx) == nr)) {
      if (inherits(x, "xts") || inherits(x, "zoo")) {
        if (inherits(idx, c("Date", "POSIXct", "POSIXlt"))) {
          return(idx)
        }
        tclass <- attr(idx, "tclass", exact = TRUE)
        if (!is.null(tclass) && any(tclass %in% c("Date", "POSIXct"))) {
          return(if ("Date" %in% tclass) as.Date(as.POSIXct(idx, origin = "1970-01-01", tz = "UTC"))
                 else as.POSIXct(idx, origin = "1970-01-01", tz = "UTC"))
        }
        return(as.numeric(idx))
      }
    }
  }
  if (is.data.frame(data)) {
    is_dt <- vapply(data, function(col) inherits(col, c("Date", "POSIXct", "POSIXlt")), logical(1))
    if (sum(is_dt) == 1L) {
      return(data[[which(is_dt)[1L]]])
    }
  }
  NULL
}

# Compute numerical Jacobian of map_fn(theta) at theta_hat via central differences
numerical_jacobian <- function(theta_hat, map_fn, eps = 1e-5) {
  base_val <- map_fn(theta_hat)
  m <- length(base_val)
  p <- length(theta_hat)
  J <- matrix(0, nrow = m, ncol = p)
  for (j in seq_len(p)) {
    h <- max(abs(theta_hat[j]) * eps, eps)
    th_p <- theta_hat
    th_m <- theta_hat
    th_p[j] <- th_p[j] + h
    th_m[j] <- th_m[j] - h
    J[, j] <- (map_fn(th_p) - map_fn(th_m)) / (2 * h)
  }
  J
}

# Compute unconstrained parameter covariance via Hessian, OPG (BHHH), or QML Sandwich
compute_unconstrained_vcov <- function(theta_hat, unc_ll_fn, unc_log_ft_fn,
                                       std_method = c("hessian", "opg", "sandwich"),
                                       unc_grad_fn = NULL) {
  std_method <- match.arg(std_method)
  n_free <- length(theta_hat)

  inv_neg_hess <- NULL
  if (std_method %in% c("hessian", "sandwich")) {
    hess <- tryCatch(stats::optimHess(theta_hat, unc_ll_fn, gr = unc_grad_fn), error = function(e) NULL)
    if (!is.null(hess) && all(is.finite(hess))) {
      inv_res <- try(solve(-hess), silent = TRUE)
      if (!inherits(inv_res, "try-error") && all(is.finite(inv_res))) {
        inv_neg_hess <- 0.5 * (inv_res + t(inv_res))
      }
    }
    if (std_method == "hessian") {
      return(inv_neg_hess)
    }
  }

  # Outer Product of Gradients (OPG / BHHH) over all t = 1..nr
  eps <- 1e-5
  base_ft <- unc_log_ft_fn(theta_hat)
  nr_eff <- length(base_ft)
  G <- matrix(0, nrow = nr_eff, ncol = n_free)
  for (j in seq_len(n_free)) {
    h <- max(abs(theta_hat[j]) * eps, eps)
    p_plus <- theta_hat
    p_minus <- theta_hat
    p_plus[j] <- p_plus[j] + h
    p_minus[j] <- p_minus[j] - h
    ft_plus <- unc_log_ft_fn(p_plus)
    ft_minus <- unc_log_ft_fn(p_minus)
    G[, j] <- (ft_plus - ft_minus) / (2 * h)
  }

  opg <- crossprod(G)
  if (std_method == "sandwich") {
    if (is.null(inv_neg_hess)) {
      return(NULL)
    }
    sand <- inv_neg_hess %*% opg %*% inv_neg_hess
    if (all(is.finite(sand))) {
      return(0.5 * (sand + t(sand)))
    }
    return(NULL)
  }

  inv_res <- try(solve(opg), silent = TRUE)
  if (!inherits(inv_res, "try-error") && all(is.finite(inv_res))) {
    return(0.5 * (inv_res + t(inv_res)))
  }
  NULL
}

# Apply Delta method from unconstrained vcov to display parameters
delta_method_se <- function(vcov_unc, theta_hat, display_fn) {
  n_disp <- length(display_fn(theta_hat))
  if (is.null(vcov_unc)) {
    return(rep(NaN, n_disp))
  }
  J <- numerical_jacobian(theta_hat, display_fn)
  vcov_disp <- J %*% vcov_unc %*% t(J)
  diag_v <- diag(vcov_disp)
  se <- rep(NaN, length(diag_v))
  ok <- is.finite(diag_v) & diag_v >= 0
  se[ok] <- sqrt(diag_v[ok])
  # Zero out numerical noise for fixed parameters (zero Jacobian row)
  zero_rows <- rowSums(abs(J)) == 0
  se[zero_rows] <- 0
  se
}

# Internal helper to run chosen optimizer
run_optimizer <- function(theta0, fn,
                          optimizer = c("BFGS", "Nelder-Mead", "nlminb"),
                          control = list(),
                          gr = NULL) {
  optimizer <- match.arg(optimizer)
  if (optimizer == "nlminb") {
    ctrl <- utils::modifyList(list(iter.max = 1000L, eval.max = 2000L), control)
    res <- stats::nlminb(start = theta0, objective = fn, gradient = gr, control = ctrl)
    return(list(par = res$par, value = res$objective, convergence = res$convergence))
  }

  opt_ctrl <- utils::modifyList(list(maxit = 2000L, reltol = 1e-8), control)
  gr_use <- if (optimizer == "BFGS") gr else NULL
  res <- stats::optim(par = theta0, fn = fn, gr = gr_use, method = optimizer, control = opt_ctrl)
  if (optimizer == "BFGS" && res$convergence != 0L) {
    res2 <- stats::optim(par = res$par, fn = fn, method = "Nelder-Mead",
                         control = list(maxit = 2000L))
    if (res2$value < res$value) {
      res <- res2
    }
  }
  list(par = res$par, value = res$value, convergence = res$convergence)
}

# Helper for sequential or parallel multi-start execution with optional cli progress bar
run_multistart <- function(n_starts, worker_fn, parallel = FALSE, progress = FALSE) {
  if (n_starts <= 1L) {
    return(list(worker_fn(1L)))
  }

  use_parallel <- isTRUE(parallel) &&
    .Platform$OS.type != "windows" &&
    requireNamespace("parallel", quietly = TRUE)

  if (use_parallel) {
    detected <- parallel::detectCores(logical = FALSE)
    if (is.na(detected) || detected < 2L) {
      detected <- 1L
    }
    n_cores <- max(1L, min(n_starts, detected - 1L, 2L))
    return(parallel::mclapply(seq_len(n_starts), worker_fn, mc.cores = n_cores))
  }

  pb_id <- NULL
  if (isTRUE(progress)) {
    pb_id <- cli::cli_progress_bar("Running multi-start optimization", total = n_starts)
    on.exit(cli::cli_progress_done(id = pb_id), add = TRUE)
  }

  results <- vector("list", n_starts)
  for (i in seq_len(n_starts)) {
    results[[i]] <- worker_fn(i)
    if (!is.null(pb_id)) {
      cli::cli_progress_update(id = pb_id)
    }
  }
  results
}

#' Fit a Markov Switching Regression Model (Matrix Interface)
#'
#' Estimates a univariate Markov switching regression model by maximum
#' likelihood using unconstrained reparameterization, C-accelerated Hamilton
#' filtering, and backward Kim smoothing. Supports constant or Time-Varying
#' Transition Probabilities (TVTP), EM warm-starts, multi-start optimization,
#' and Delta-method standard errors.
#'
#' @param dep Numeric vector or 1-column matrix of dependent observations.
#' @param indep Numeric matrix of explanatory variables (`nr x nIndep`).
#' @param S Numeric/integer indicator vector of length `ncol(indep)` with `1`
#'   for switching variables and `0` for non-switching variables.
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should the error standard deviation `sigma`
#'   switch across regimes? Default `TRUE`. Set to `FALSE` for homoskedastic
#'   regimes (e.g., Hamilton 1989).
#' @param switching_dist Logical; for `"t"`, `"GED"`, `"sNormal"`, `"st"`, and
#'   `"sGED"`, should the tail/shape and skewness parameters (`v`, `K`, `skew`)
#'   switch across regimes? Default `TRUE`.
#' @param const_coeff Optional named list of fixed parameter constraints
#'   (`indep_nS`, `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) where `NA` entries
#'   are estimated and numeric entries are held fixed.
#' @param tvtp_indep Optional numeric matrix (`nr x n_z`) of covariates driving
#'   Time-Varying Transition Probabilities (TVTP) via a multinomial logit link.
#' @param init_prob Initial state probability specification: `"ergodic"`
#'   (default, stationary distribution of `P`), `"uniform"`, `"first"`, or a
#'   numeric probability vector of length `k`.
#' @param std_method Standard error estimator: `"hessian"` (second partial
#'   derivatives, default), `"opg"` (Outer Product of Gradients / BHHH), or
#'   `"sandwich"` (Huber-White QML sandwich estimator \eqn{H^{-1} J H^{-1}}).
#' @param optimizer Optimization algorithm: `"BFGS"` (default), `"Nelder-Mead"`,
#'   `"nlminb"`, `"EM"` (closed-form Baum-Welch for unconstrained Normal models),
#'   or `"EM-BFGS"` (EM warm-start followed by BFGS polish).
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param start Optional warm-start specification: either a previously fitted
#'   [MS_Model] object or an unconstrained numeric parameter vector of length
#'   `n_free`.
#' @param sort_regimes Optional regime ordering after estimation: `FALSE`
#'   (default, keep optimizer order), or one of `"sigma"`, `"indep_S"`,
#'   `"duration"` (see [ms_order_regimes()]).
#' @param time_index Optional vector of length `nrow(dep)` giving observation
#'   timestamps (`Date`, `POSIXt`, or numeric). Automatically extracted when
#'   `dep` is a `ts`, `zoo`, or `xts` object.
#' @param parallel Logical; run multi-start optimization in parallel on Unix
#'   systems when `n_starts > 1` (capped at 2 cores per CRAN policy)? Default
#'   `FALSE`.
#' @param progress Logical; display a `cli` progress bar during multi-start
#'   optimization? Default `FALSE`.
#' @param control Optional list of control parameters passed to the optimizer.
#'
#' @return An S7 object of class [MS_Model].
#' @keywords internal
ms_fit_matrix <- function(dep, indep, S, k = 2L, dist = "Normal",
                          switching_sigma = TRUE,
                          switching_dist = TRUE,
                          const_coeff = NULL,
                          tvtp_indep = NULL,
                          init_prob = "ergodic",
                          std_method = c("hessian", "opg", "sandwich"),
                          optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
                          n_starts = 1L,
                          start = NULL,
                          sort_regimes = FALSE,
                          time_index = NULL,
                          parallel = FALSE,
                          progress = FALSE,
                          control = list()) {
  dep_orig <- dep
  dep <- as.matrix(dep)
  indep <- as.matrix(indep)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)

  valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
  if (!is.character(dist) || length(dist) != 1L || !(dist %in% valid_dists)) {
    cli::cli_abort("{.arg dist} must be one of {.val {valid_dists}}.")
  }
  validate_dep_numeric(dep, "dep")
  validate_finite_numeric(indep, "indep")
  if (ncol(dep) > 1L) {
    cli::cli_abort("{.arg dep} must be a vector or single-column matrix, not a {ncol(dep)}-column matrix.")
  }
  if (nrow(dep) != nrow(indep)) {
    cli::cli_abort("The number of rows in {.arg dep} ({nrow(dep)}) must equal the number of rows in {.arg indep} ({nrow(indep)}).")
  }
  if (!is.numeric(k) || length(k) != 1L || k < 2 || sum(S) == 0) {
    cli::cli_abort("{.arg k} must be an integer >= 2 and {.arg S} must contain at least one {.val 1}.")
  }
  if (ncol(indep) != length(S)) {
    cli::cli_abort("The number of columns in {.arg indep} ({ncol(indep)}) must match the length of {.arg S} ({length(S)}).")
  }
  if (!all(S %in% c(0, 1))) {
    cli::cli_abort("{.arg S} must contain only {.code 0} and {.code 1} values.")
  }
  if (!is.numeric(n_starts) || length(n_starts) != 1L || n_starts < 1) {
    cli::cli_abort("{.arg n_starts} must be a positive integer.")
  }

  nr <- nrow(dep)
  if (is.null(time_index)) {
    time_index <- extract_time_index(x = dep_orig, nr = nr)
  } else if (length(time_index) != nr) {
    cli::cli_abort("{.code length(time_index)} ({length(time_index)}) must equal {.code nrow(dep)} ({nr}).")
  }
  n_z <- 0L
  z_names <- NULL
  if (!is.null(tvtp_indep)) {
    tvtp_indep <- as.matrix(tvtp_indep)
    validate_finite_numeric(tvtp_indep, "tvtp_indep")
    if (nrow(tvtp_indep) != nr) {
      cli::cli_abort("{.code nrow(tvtp_indep)} ({nrow(tvtp_indep)}) must equal {.code nrow(dep)} ({nr}).")
    }
    n_z <- ncol(tvtp_indep)
    z_names <- colnames(tvtp_indep)
    if (is.null(z_names)) {
      z_names <- sprintf("z%d", seq_len(n_z))
      colnames(tvtp_indep) <- z_names
    }
  }

  k <- as.integer(k)
  n_starts <- as.integer(n_starts)
  nIndep <- ncol(indep)
  n_S <- as.integer(sum(S == 1))
  n_nS <- as.integer(nIndep - n_S)
  S_S <- which(S == 1)
  S_nS <- which(S == 0)

  indep_S <- indep[, S_S, drop = FALSE]
  indep_nS <- indep[, S_nS, drop = FALSE]
  only_S <- (n_nS == 0L)

  spec <- build_param_spec(
    k = k, n_S = n_S, n_nS = n_nS, dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    const_coeff = const_coeff,
    n_z = n_z,
    z_names = z_names
  )

  obs_ok <- is.finite(dep[, 1L])
  dep_ok <- dep[obs_ok, 1L]
  OLS_indep_nS <- if (!only_S) {
    unname(stats::lm.fit(indep_nS[obs_ok, , drop = FALSE], dep_ok)$coefficients)
  } else {
    numeric(0)
  }
  OLS_indep_nS[is.na(OLS_indep_nS)] <- 0

  OLS_indep_S <- unname(stats::lm.fit(indep_S[obs_ok, , drop = FALSE], dep_ok)$coefficients)
  OLS_indep_S[is.na(OLS_indep_S)] <- 0

  param0_indep_S <- OLS_indep_S
  for (i in 2:k) {
    param0_indep_S <- c(param0_indep_S, OLS_indep_S / i)
  }

  initial_pii <- 0.9
  if (n_z > 0L) {
    # Initialize TVTP logits: intercept gives ~0.9 persistence, slope covariates start at 0
    P0 <- matrix((1 - initial_pii) / (k - 1), nrow = k, ncol = k)
    diag(P0) <- initial_pii
    gamma0 <- numeric(0)
    for (j in seq_len(k)) {
      eta_j <- log(P0[1:(k - 1L), j] / P0[k, j])
      for (i in seq_len(k - 1L)) {
        g_ij <- rep(0, n_z)
        g_ij[1L] <- eta_j[i]
        gamma0 <- c(gamma0, g_ij)
      }
    }
    param0_trans <- gamma0
  } else {
    param0_P <- rep((1 - initial_pii) / (k - 1), k * (k - 1L))
    my_seq <- seq(1L, k * (k - 1L), by = k)
    param0_P[my_seq] <- initial_pii
    param0_trans <- param0_P
  }

  sd_dep <- max(stats::sd(dep_ok), 1e-4)
  sigma0 <- if (switching_sigma) sd_dep * seq(1.2, 0.8, length.out = k) else rep(sd_dep, k)

  bdist <- base_sym_dist(dist)
  dp0 <- if (bdist == "t") rep(10, k) else if (bdist == "GED") rep(0.5, k) else numeric(0)
  sk0 <- if (is_skew_dist(dist)) rep(1, k) else numeric(0)
  param0 <- c(sigma0, OLS_indep_nS, param0_indep_S, dp0, sk0, param0_trans)

  theta0 <- pack_free_unconstrained(param0, spec)
  if (!is.null(start)) {
    if (S7::S7_inherits(start, MS_Model)) {
      if (length(start@paramVec) == length(param0)) {
        th_ws <- tryCatch(pack_free_unconstrained(start@paramVec, spec), error = function(e) NULL)
        if (!is.null(th_ws) && length(th_ws) == spec$n_free && all(is.finite(th_ws))) {
          theta0 <- th_ws
        }
      } else {
        cli::cli_warn("{.arg start} model parameter length does not match current specification; using default initialization.")
      }
    } else if (is.numeric(start)) {
      validate_finite_numeric(start, "start")
      if (length(start) == spec$n_free) {
        theta0 <- as.numeric(start)
      } else if (length(start) == length(param0)) {
        theta0 <- pack_free_unconstrained(as.numeric(start), spec)
      } else {
        cli::cli_abort("{.arg start} must have length {spec$n_free} (unconstrained) or {length(param0)} (raw).")
      }
    } else {
      cli::cli_abort("{.arg start} must be an {.cls MS_Model} or a numeric vector.")
    }
  }

  neg_ll_unc <- function(theta_free) {
    raw_p <- unpack_free_unconstrained(theta_free, spec)
    -ms_loglik(raw_p, dep = dep, indep_S = indep_S, indep_nS = indep_nS,
               k = k, S = S, dist = dist, type = "optim",
               init_prob = init_prob, tvtp_indep = tvtp_indep)
  }

  pos_grad_unc <- NULL
  neg_grad_unc <- NULL
  cand_grad_uni <- function(theta_free) {
    univariate_grad_unc(
      theta_free = theta_free, dep = dep, indep_S = indep_S,
      indep_nS = indep_nS, spec = spec, init_prob = init_prob,
      tvtp_indep = tvtp_indep
    )
  }
  probe_g <- tryCatch(cand_grad_uni(theta0), error = function(e) NULL)
  if (!is.null(probe_g) && length(probe_g) == spec$n_free && all(is.finite(probe_g))) {
    pos_grad_unc <- cand_grad_uni
    neg_grad_unc <- function(theta_free) -pos_grad_unc(theta_free)
  }

  can_use_em <- (dist == "Normal" && is.null(const_coeff) && n_z == 0L)
  if (optimizer == "EM" && !can_use_em) {
    cli::cli_warn("{.arg optimizer} = {.val EM} is only supported for unconstrained Normal models without TVTP; falling back to {.val BFGS}.")
    optimizer_eff <- "BFGS"
  } else {
    optimizer_eff <- optimizer
  }

  # Pre-generate perturbed starts sequentially for deterministic reproducibility under set.seed()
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
      raw_start <- unpack_free_unconstrained(th_start, spec)
      em_maxit <- if (!is.null(control$maxit)) as.integer(control$maxit) else 500L
      em_tol <- if (!is.null(control$reltol)) control$reltol else 1e-6
      em_res <- em_univariate_normal(
        dep, indep_S, indep_nS, k, raw_start,
        switching_sigma = switching_sigma, init_prob = init_prob,
        maxit = em_maxit, tol = em_tol
      )
      th_em <- pack_free_unconstrained(em_res$param, spec)
      return(list(par = th_em, value = -em_res$ll, convergence = em_res$convergence))
    }

    if (optimizer_eff == "EM-BFGS") {
      if (can_use_em) {
        raw_start <- unpack_free_unconstrained(th_start, spec)
        em_warm <- tryCatch(
          em_univariate_normal(
            dep, indep_S, indep_nS, k, raw_start,
            switching_sigma = switching_sigma, init_prob = init_prob,
            maxit = 30L, tol = 1e-4
          ),
          error = function(e) NULL
        )
        if (!is.null(em_warm) && is.finite(em_warm$ll)) {
          th_start <- pack_free_unconstrained(em_warm$param, spec)
        }
      }
      return(run_optimizer(th_start, neg_ll_unc, optimizer = "BFGS", control = control, gr = neg_grad_unc))
    }

    run_optimizer(th_start, neg_ll_unc, optimizer = optimizer_eff, control = control, gr = neg_grad_unc)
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
    cli::cli_abort("Optimization failed to produce a finite log-likelihood.")
  }
  if (!identical(as.integer(best_opt$convergence), 0L)) {
    cli::cli_warn(
      "Optimization did not report full convergence ({.arg convergence} = {best_opt$convergence}). Consider increasing {.arg n_starts}, trying {.val EM-BFGS}, or adjusting {.arg control}."
    )
  }

  theta_hat <- best_opt$par
  param_hat <- unpack_free_unconstrained(theta_hat, spec)
  ll_hat <- -best_opt$value

  specOut <- ms_loglik(
    param = param_hat,
    dep = dep,
    indep_S = indep_S,
    indep_nS = indep_nS,
    k = k,
    S = S,
    dist = dist,
    type = "filtering",
    init_prob = init_prob,
    tvtp_indep = tvtp_indep
  )

  # Standard errors via unconstrained Hessian/OPG + Delta method
  unc_ll_fn <- function(th) {
    raw_p <- unpack_free_unconstrained(th, spec)
    ms_loglik(raw_p, dep = dep, indep_S = indep_S, indep_nS = indep_nS,
              k = k, S = S, dist = dist, type = "optim",
              init_prob = init_prob, tvtp_indep = tvtp_indep)
  }
  # Lightweight log_ft path skipping mixture moments and P_arr averaging
  unc_log_ft_fn <- function(th) {
    raw_p <- unpack_free_unconstrained(th, spec)
    Coeff_t <- unpack_raw_params(raw_p, k = k, n_S = n_S, n_nS = n_nS, dist = dist, n_z = n_z)
    dens_t <- compute_log_densities(dep, indep_S, indep_nS, Coeff_t, k, dist)
    if (n_z > 0L) {
      P_arr_t <- tvtp_build_P_array(Coeff_t$tvtp_gamma, tvtp_indep, k)
      hamilton_filter_tvtp_cpp(dens_t$log_lik, P_arr_t, init_prob = init_prob)$log_ft
    } else {
      hamilton_filter_cpp(dens_t$log_lik, Coeff_t$P, init_prob = init_prob)$log_ft
    }
  }

  vcov_unc <- compute_unconstrained_vcov(
    theta_hat, unc_ll_fn, unc_log_ft_fn,
    std_method = std_method, unc_grad_fn = pos_grad_unc
  )
  display_fn <- function(th) unpack_display_params(th, spec)
  se_disp <- delta_method_se(vcov_unc, theta_hat, display_fn)
  Coeff_Std <- unpack_display_se(se_disp, spec)

  # Keep @vcov in unconstrained space (n_free x n_free)
  vcov_raw <- vcov_unc

  stateDur <- 1 / (1 - diag(specOut$Coeff$P))
  smoothProb <- if (n_z > 0L) {
    kim_smoother_tvtp_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P_t)
  } else {
    kim_smoother_cpp(specOut$filtProb, specOut$predProb, specOut$Coeff$P)
  }

  sizeModel <- list(
    n_nS = n_nS,
    n_S = n_S,
    nr = nr,
    nIndep = nIndep,
    S_S = S_S,
    S_nS = S_nS,
    S = as.numeric(S),
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    has_tvtp = (n_z > 0L),
    n_z = n_z
  )

  fit_obj <- MS_Model(
    filtProb = specOut$filtProb,
    smoothProb = smoothProb,
    predProb = specOut$predProb,
    Coeff = specOut$Coeff,
    condMean = specOut$condMean,
    condStd = specOut$condStd,
    Coeff_Std = Coeff_Std,
    LL = ll_hat,
    k = k,
    paramVec = param_hat,
    stateDur = stateDur,
    nParameter = spec$n_free,
    sizeModel = sizeModel,
    distrib = dist,
    dep = dep,
    indep = indep,
    vcov = vcov_raw,
    convergence = best_opt$convergence,
    std_method = std_method,
    optimizer = optimizer_eff,
    init_prob = init_prob,
    tvtp_indep = tvtp_indep,
    time_index = time_index,
    call = match.call()
  )

  if (!identical(sort_regimes, FALSE)) {
    by_arg <- if (isTRUE(sort_regimes)) "sigma" else as.character(sort_regimes)
    fit_obj <- ms_order_regimes(fit_obj, by = by_arg)
  }

  fit_obj
}

#' Fit a Markov Switching Regression Model (Formula Interface)
#'
#' Estimates a univariate Markov switching regression model specified using a
#' standard R [stats::formula] and data frame.
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables referenced in `formula`.
#' @param switching Optional specification of which predictors switch across
#'   regimes. May be `NULL` (all predictors switch), a one-sided formula such as
#'   `~ 1` or `~ x1`, or a numeric/logical `0`/`1` vector matching
#'   `ncol(model.matrix(formula))`.
#' @param tvtp Optional one-sided formula (e.g., `~ z1 + z2`) specifying
#'   covariates for Time-Varying Transition Probabilities (TVTP).
#' @param k Integer number of regimes (`>= 2`).
#' @param dist Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, or `"sGED"`.
#' @param switching_sigma Logical; should `sigma` switch across regimes? Default `TRUE`.
#' @param switching_dist Logical; should `v` / `K` / `skew` switch across regimes? Default `TRUE`.
#' @param const_coeff Optional named list of fixed parameter constraints
#'   (`indep_nS`, `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) where `NA` entries
#'   are estimated and numeric entries are held fixed.
#' @param init_prob Initial state probability specification (`"ergodic"`, `"uniform"`,
#'   `"first"`, or numeric vector of length `k`).
#' @param std_method Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.
#' @param optimizer Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, `"nlminb"`,
#'   `"EM"`, or `"EM-BFGS"`.
#' @param n_starts Integer number of optimization starting points (default `1L`).
#' @param start Optional warm-start specification: either a previously fitted
#'   [MS_Model] object or an unconstrained numeric parameter vector of length
#'   `n_free`.
#' @param sort_regimes Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`,
#'   `"indep_S"`, or `"duration"`).
#' @param time_index Optional vector of observation timestamps. If `NULL`, a
#'   unique `Date` or `POSIXt` column in `data` is detected automatically.
#' @param parallel Logical; parallelize multi-start optimization on Unix
#'   (capped at 2 cores per CRAN policy)? Default `FALSE`.
#' @param progress Logical; show `cli` progress bar for multi-start optimization?
#' @param control Optional list of control parameters passed to the optimizer.
#'
#' @return An S7 object of class [MS_Model].
#' @seealso [ms_fit_mv()], [ms_var_fit()], [ms_forecast()], [ms_filter()],
#'   [ms_select()], [ms_order_regimes()], [MS_Model]
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = dep[1:200], x1 = indep[1:200, 2], x2 = indep[1:200, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)
#' summary(fit)
ms_fit <- function(formula, data, switching = NULL, tvtp = NULL, k = 2L,
                   dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
                   switching_sigma = TRUE,
                   switching_dist = TRUE,
                   const_coeff = NULL,
                   init_prob = "ergodic",
                   std_method = c("hessian", "opg", "sandwich"),
                   optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
                   n_starts = 1L,
                   start = NULL,
                   sort_regimes = FALSE,
                   time_index = NULL,
                   parallel = FALSE,
                   progress = FALSE,
                   control = list()) {
  dist <- match.arg(dist)
  std_method <- match.arg(std_method)
  optimizer <- match.arg(optimizer)
  if (!inherits(formula, "formula")) {
    cli::cli_abort("{.arg formula} must be an R {.cls formula} object.")
  }
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a {.cls data.frame}.")
  }
  if (!is.null(tvtp) && !inherits(tvtp, "formula")) {
    cli::cli_abort("{.arg tvtp} must be a one-sided R {.cls formula} object.")
  }

  # Keep rows with finite predictors/TVTP covariates; allow NA in response for Hamilton filter
  rhs_vars <- all.vars(formula[-2L])
  tvtp_vars <- if (!is.null(tvtp)) all.vars(tvtp) else character(0)
  pred_vars <- unique(c(rhs_vars, tvtp_vars))
  keep_rows <- if (length(pred_vars) > 0L) {
    stats::complete.cases(data[, pred_vars, drop = FALSE])
  } else {
    rep(TRUE, nrow(data))
  }
  n_dropped <- sum(!keep_rows)
  if (n_dropped > 0L) {
    cli::cli_warn(
      "Dropped {n_dropped} row{?s} with missing predictor or TVTP covariate values."
    )
  }
  data_clean <- data[keep_rows, , drop = FALSE]

  mf <- stats::model.frame(formula, data = data_clean, na.action = stats::na.pass)
  dep <- stats::model.response(mf)
  X <- stats::model.matrix(formula, data = mf)

  Z_tvtp <- if (!is.null(tvtp)) {
    stats::model.matrix(tvtp, data = data_clean)
  } else {
    NULL
  }

  if (is.null(time_index)) {
    time_index <- extract_time_index(data = data_clean, nr = nrow(data_clean))
  } else if (length(time_index) == nrow(data)) {
    time_index <- time_index[keep_rows]
  }

  if (is.null(switching)) {
    S <- rep(1L, ncol(X))
    sw_formula <- NULL
  } else if (inherits(switching, "formula")) {
    X_sw <- stats::model.matrix(switching, data = mf)
    S <- as.integer(colnames(X) %in% colnames(X_sw))
    if (sum(S) == 0L) {
      cli::cli_abort("None of the terms in {.arg switching} matched columns of {.code model.matrix(formula)}.")
    }
    sw_formula <- switching
  } else {
    S <- as.integer(switching)
    sw_formula <- NULL
  }

  fit <- ms_fit_matrix(
    dep = dep,
    indep = X,
    S = S,
    k = k,
    dist = dist,
    switching_sigma = switching_sigma,
    switching_dist = switching_dist,
    const_coeff = const_coeff,
    tvtp_indep = Z_tvtp,
    init_prob = init_prob,
    std_method = std_method,
    optimizer = optimizer,
    n_starts = n_starts,
    start = start,
    sort_regimes = sort_regimes,
    time_index = time_index,
    parallel = parallel,
    progress = progress,
    control = control
  )

  fit@formula <- formula
  fit@switching_formula <- sw_formula
  fit@tvtp_formula <- tvtp
  fit@call <- match.call()
  fit
}
