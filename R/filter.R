#' Filter New Observations Using a Frozen Markov Switching Model
#'
#' Runs the Hamilton filter, backward Kim smoother, and Viterbi decoder on new
#' data while holding all estimated parameters of `object` fixed. Useful for
#' real-time regime tracking, out-of-sample regime classification, and rolling
#' evaluation without re-estimating the model.
#'
#' @param object A fitted [MS_Model] or [MS_MV_Model] object.
#' @param newdata For formula-fitted [MS_Model] objects, a `data.frame`
#'   containing both the response and predictor columns (and TVTP covariates if
#'   applicable). Otherwise, a numeric matrix (or list of matrices for
#'   [MS_MV_Model]) of explanatory variables.
#' @param dep Optional numeric vector/matrix of new dependent observations (may
#'   contain `NA` for univariate [MS_Model]). Ignored when `newdata` is a
#'   `data.frame` with a response column for a formula-fitted [MS_Model].
#' @param tvtp_newdata Optional matrix or data frame of TVTP covariates for
#'   TVTP models when not already included in `newdata`.
#' @param init_prob Initial state probability specification for the new sample:
#'   - `"last"` (default): continue the Markov chain from the last in-sample
#'     filtered probability `object@filtProb[nr, ]` propagated one step through
#'     `P`
#'   - `"ergodic"`, `"uniform"`, `"first"`, or a numeric probability vector of
#'     length `k`.
#' @param time_index Optional vector of observation timestamps for the new data.
#'
#' @return An S3 object of class `"ms_filter"` containing `LL`, `log_ft`,
#'   `filtProb`, `predProb`, `smoothProb`, `viterbi`, `condMean`, `condStd`,
#'   `predMean`, `predStd`, `stateMean`, `dep`, `k`, `distrib`, and `time_index`.
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
#' fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
#' oos <- ms_filter(fit, newdata = df[201:250, ])
#' print(oos)
ms_filter <- function(object, newdata, dep = NULL, tvtp_newdata = NULL,
                      init_prob = "last", time_index = NULL) {
  is_uni <- S7::S7_inherits(object, MS_Model)
  is_mv <- S7::S7_inherits(object, MS_MV_Model)
  if (!is_uni && !is_mv) {
    cli::cli_abort("`object` must be an {.cls MS_Model} or {.cls MS_MV_Model}.")
  }

  k <- as.integer(object@k)
  Coeff <- object@Coeff
  last_filt <- as.numeric(object@filtProb[object@sizeModel$nr, ])

  if (is_uni) {
    Z_new <- NULL
    if (is.data.frame(newdata) && !is.null(object@formula)) {
      rhs_vars <- all.vars(object@formula[-2L])
      tvtp_vars <- if (!is.null(object@tvtp_formula)) all.vars(object@tvtp_formula) else character(0)
      pred_vars <- unique(c(rhs_vars, tvtp_vars))
      keep_rows <- if (length(pred_vars) > 0L) {
        stats::complete.cases(newdata[, pred_vars, drop = FALSE])
      } else {
        rep(TRUE, nrow(newdata))
      }
      nd_clean <- newdata[keep_rows, , drop = FALSE]
      mf <- stats::model.frame(object@formula, data = nd_clean, na.action = stats::na.pass)
      y_new <- as.numeric(stats::model.response(mf))
      X_new <- stats::model.matrix(object@formula, data = mf)
      if (!is.null(object@tvtp_formula)) {
        Z_new <- if (!is.null(tvtp_newdata)) {
          if (is.data.frame(tvtp_newdata)) stats::model.matrix(object@tvtp_formula, data = tvtp_newdata)
          else as.matrix(tvtp_newdata)
        } else {
          stats::model.matrix(object@tvtp_formula, data = nd_clean)
        }
      }
      if (is.null(time_index)) {
        time_index <- extract_time_index(data = nd_clean, nr = nrow(nd_clean))
      }
    } else {
      if (is.null(dep)) {
        cli::cli_abort("`dep` must be supplied when `newdata` is not a formula-compatible data frame.")
      }
      dep_orig <- dep
      y_new <- as.numeric(dep)
      X_new <- as.matrix(newdata)
      if (is.null(time_index)) {
        time_index <- extract_time_index(x = dep_orig, nr = length(y_new))
      }
      if (isTRUE(object@sizeModel$has_tvtp)) {
        if (is.null(tvtp_newdata)) {
          cli::cli_abort("`tvtp_newdata` is required for TVTP models.")
        }
        Z_new <- as.matrix(tvtp_newdata)
      }
    }

    nr_new <- length(y_new)
    if (nrow(X_new) != nr_new) {
      cli::cli_abort("`nrow(newdata)` ({nrow(X_new)}) must equal `length(dep)` ({nr_new}).")
    }
    if (ncol(X_new) != object@sizeModel$nIndep) {
      cli::cli_abort("`ncol(newdata)` ({ncol(X_new)}) must match model predictors ({object@sizeModel$nIndep}).")
    }

    S <- object@sizeModel$S
    indep_S <- X_new[, which(S == 1), drop = FALSE]
    indep_nS <- X_new[, which(S == 0), drop = FALSE]

    dens <- compute_log_densities(y_new, indep_S, indep_nS, Coeff, k, object@distrib)

    if (isTRUE(object@sizeModel$has_tvtp)) {
      gamma_vec <- unlist(lapply(Coeff$tvtp, as.numeric), use.names = FALSE)
      P_arr <- tvtp_build_P_array(gamma_vec, Z_new, k)
      ip <- if (identical(init_prob, "last")) {
        as.numeric(P_arr[, , 1L] %*% last_filt)
      } else {
        init_prob
      }
      filt <- hamilton_filter_tvtp_cpp(dens$log_lik, P_arr, init_prob = ip)
      smooth <- kim_smoother_tvtp_cpp(filt$filt_prob, filt$pred_prob, P_arr)
      vit <- viterbi_tvtp_cpp(dens$log_lik, P_arr, init_prob = ip)
    } else {
      ip <- if (identical(init_prob, "last")) {
        as.numeric(Coeff$P %*% last_filt)
      } else {
        init_prob
      }
      filt <- hamilton_filter_cpp(dens$log_lik, Coeff$P, init_prob = ip)
      smooth <- kim_smoother_cpp(filt$filt_prob, filt$pred_prob, Coeff$P)
      vit <- viterbi_cpp(dens$log_lik, Coeff$P, init_prob = ip)
    }

    var_vec <- regime_innovation_var(Coeff, object@distrib)
    filt_mom <- mixture_moments(filt$filt_prob, dens$condMean, var_vec)
    pred_mom <- mixture_moments(filt$pred_prob, dens$condMean, var_vec)

    return(structure(
      list(
        LL = filt$ll,
        log_ft = filt$log_ft,
        filtProb = filt$filt_prob,
        predProb = filt$pred_prob,
        smoothProb = smooth,
        viterbi = vit,
        condMean = filt_mom$mean,
        condStd = filt_mom$std,
        predMean = pred_mom$mean,
        predStd = pred_mom$std,
        stateMean = dens$condMean,
        dep = matrix(y_new, ncol = 1L),
        k = k,
        distrib = object@distrib,
        time_index = time_index
      ),
      class = "ms_filter"
    ))
  }

  # Multivariate MS_MV_Model filtering
  if (is.null(dep)) {
    cli::cli_abort("`dep` matrix is required when filtering an {.cls MS_MV_Model}.")
  }
  dep_orig <- dep
  Y_new <- as.matrix(dep)
  nEq <- as.integer(object@nEq)
  nr_new <- nrow(Y_new)
  if (ncol(Y_new) != nEq) {
    cli::cli_abort("`ncol(dep)` ({ncol(Y_new)}) must equal `nEq` ({nEq}).")
  }
  if (is.null(time_index)) {
    time_index <- extract_time_index(x = dep_orig, nr = nr_new)
  }

  X_list <- if (!is.list(newdata)) rep(list(as.matrix(newdata)), nEq) else lapply(newdata, as.matrix)
  S_list <- object@sizeModel$S
  is_t <- identical(object@distrib, "t")
  has_tvtp <- isTRUE(object@sizeModel$has_tvtp)

  Z_new <- NULL
  if (has_tvtp) {
    if (is.null(tvtp_newdata)) {
      cli::cli_abort("`tvtp_newdata` is required for multivariate TVTP models.")
    }
    Z_new <- as.matrix(tvtp_newdata)
    if (nrow(Z_new) != nr_new) {
      cli::cli_abort("`nrow(tvtp_newdata)` ({nrow(Z_new)}) must equal `nrow(dep)` ({nr_new}).")
    }
    if (ncol(Z_new) != object@sizeModel$n_z) {
      cli::cli_abort("`ncol(tvtp_newdata)` ({ncol(Z_new)}) must equal `n_z` ({object@sizeModel$n_z}).")
    }
  }

  cond_means <- array(0, dim = c(nr_new, nEq, k))
  cond_means_list <- vector("list", k)
  log_lik <- matrix(0, nrow = nr_new, ncol = k)
  for (j in seq_len(k)) {
    mu_j <- matrix(0, nrow = nr_new, ncol = nEq)
    for (eq in seq_len(nEq)) {
      s_idx <- which(S_list[[eq]] == 1)
      ns_idx <- which(S_list[[eq]] == 0)
      mu_eq <- rep(0, nr_new)
      if (length(ns_idx) > 0L) {
        mu_eq <- mu_eq + as.numeric(X_list[[eq]][, ns_idx, drop = FALSE] %*% Coeff$indep_nS[[eq]])
      }
      if (length(s_idx) > 0L) {
        mu_eq <- mu_eq + as.numeric(X_list[[eq]][, s_idx, drop = FALSE] %*% Coeff$indep_S[[eq]][, j])
      }
      mu_j[, eq] <- mu_eq
    }
    cond_means[, , j] <- mu_j
    cond_means_list[[j]] <- mu_j
    E_j <- Y_new - mu_j
    R_chol <- chol(Coeff$covMat[[j]])
    log_lik[, j] <- if (is_t) {
      mvt_log_density_cpp(E_j, R_chol, Coeff$v[1L, j])
    } else {
      mvn_log_density_cpp(E_j, R_chol)
    }
  }

  if (has_tvtp) {
    gamma_vec <- unlist(lapply(Coeff$tvtp, as.numeric), use.names = FALSE)
    P_arr <- tvtp_build_P_array(gamma_vec, Z_new, k)
    ip <- if (identical(init_prob, "last")) {
      as.numeric(P_arr[, , 1L] %*% last_filt)
    } else {
      init_prob
    }
    filt <- hamilton_filter_tvtp_cpp(log_lik, P_arr, init_prob = ip)
    smooth <- kim_smoother_tvtp_cpp(filt$filt_prob, filt$pred_prob, P_arr)
    vit <- viterbi_tvtp_cpp(log_lik, P_arr, init_prob = ip)
  } else {
    ip <- if (identical(init_prob, "last")) {
      as.numeric(Coeff$P %*% last_filt)
    } else {
      init_prob
    }
    filt <- hamilton_filter_cpp(log_lik, Coeff$P, init_prob = ip)
    smooth <- kim_smoother_cpp(filt$filt_prob, filt$pred_prob, Coeff$P)
    vit <- viterbi_cpp(log_lik, Coeff$P, init_prob = ip)
  }

  v_vec <- if (is_t) as.numeric(Coeff$v) else NULL
  filt_mom <- mv_mixture_moments(filt$filt_prob, cond_means_list, Coeff$covMat, nEq, v_vec = v_vec)
  pred_mom <- mv_mixture_moments(filt$pred_prob, cond_means_list, Coeff$covMat, nEq, v_vec = v_vec)

  structure(
    list(
      LL = filt$ll,
      log_ft = filt$log_ft,
      filtProb = filt$filt_prob,
      predProb = filt$pred_prob,
      smoothProb = smooth,
      viterbi = vit,
      condMean = filt_mom$mean,
      condStd = filt_mom$std,
      predMean = pred_mom$mean,
      predStd = pred_mom$std,
      stateMean = cond_means,
      dep = Y_new,
      k = k,
      distrib = if (is_t) "MVt" else "MVNormal",
      time_index = time_index
    ),
    class = "ms_filter"
  )
}

#' @export
print.ms_filter <- function(x, ...) {
  nr <- nrow(x$filtProb)
  lines <- cli::cli_fmt({
    cli::cli_h1("Out-of-Sample Markov Switching Filter ({.cls ms_filter})")
    cli::cli_bullets(c(
      "*" = "Observations: {.val {nr}} | Regimes: {.val {x$k}} | Distribution: {.val {x$distrib}}",
      "*" = "Out-of-Sample Log-Likelihood: {.val {round(x$LL, 4)}} (Mean Log Score: {.val {round(x$LL / nr, 4)}})"
    ))
  })
  cli::cat_line(lines)
  invisible(x)
}
