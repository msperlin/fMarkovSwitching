# Single-regime (k = 1) MLE helper for Normal, Student-t, GED, and skewed variants
fit_single_regime_mle <- function(y, X, dist = c("Normal", "t", "GED", "sNormal", "st", "sGED")) {
  dist <- match.arg(dist)
  ok <- is.finite(y)
  y_ok <- y[ok]
  X_ok <- X[ok, , drop = FALSE]
  n_obs <- length(y_ok)
  p_x <- ncol(X_ok)

  ols <- stats::lm.fit(X_ok, y_ok)
  beta0 <- ols$coefficients
  beta0[is.na(beta0)] <- 0
  res0 <- y_ok - as.numeric(X_ok %*% beta0)
  sig0 <- max(sqrt(mean(res0^2)), 1e-4)

  if (dist == "Normal") {
    ll <- sum(stats::dnorm(res0, mean = 0, sd = sig0, log = TRUE))
    n_par <- p_x + 1L
    return(list(LL = ll, nParameter = n_par, nobs = n_obs, k = 1L, distrib = dist,
                coef = beta0, sigma = sig0, convergence = 0L))
  }

  bdist <- base_sym_dist(dist)
  is_sk <- is_skew_dist(dist)
  has_dp <- bdist %in% c("t", "GED")

  start_par <- c(beta0, log(sig0))
  if (bdist == "t") start_par <- c(start_par, log(9))
  if (bdist == "GED") start_par <- c(start_par, log(0.5))
  if (is_sk) start_par <- c(start_par, 0)

  neg_ll <- function(th) {
    pos <- p_x
    b <- th[seq_len(p_x)]
    pos <- pos + 1L
    sig <- exp(min(max(th[pos], -20), 20))
    dp <- 0
    if (bdist == "t") {
      pos <- pos + 1L
      dp <- 1 + exp(min(max(th[pos], -12), 12))
    } else if (bdist == "GED") {
      pos <- pos + 1L
      dp <- exp(min(max(th[pos], -8), 8))
    }
    sk <- 1
    if (is_sk) {
      pos <- pos + 1L
      sk <- exp(min(max(th[pos], -4), 4))
    }
    cm <- matrix(as.numeric(X_ok %*% b), ncol = 1L)
    ll_mat <- univariate_log_densities_cpp(y_ok, cm, sig, dp, dist, skew = sk)
    val <- -sum(ll_mat[, 1L])
    if (!is.finite(val)) 1e12 else val
  }

  opt <- stats::optim(start_par, neg_ll, method = "BFGS")
  pos <- p_x
  b_hat <- opt$par[seq_len(p_x)]
  pos <- pos + 1L
  sig_hat <- exp(min(max(opt$par[pos], -20), 20))
  out <- list(
    LL = -opt$value,
    nParameter = length(start_par),
    nobs = n_obs,
    k = 1L,
    distrib = dist,
    coef = b_hat,
    sigma = sig_hat,
    convergence = opt$convergence
  )
  if (bdist == "t") {
    pos <- pos + 1L
    out$v <- 1 + exp(min(max(opt$par[pos], -12), 12))
  } else if (bdist == "GED") {
    pos <- pos + 1L
    out$K <- exp(min(max(opt$par[pos], -8), 8))
  }
  if (is_sk) {
    pos <- pos + 1L
    out$skew <- exp(min(max(opt$par[pos], -4), 4))
  }
  out
}

# Integrated Completed Likelihood (ICL) = BIC - 2 * sum(p * log(p))
compute_icl <- function(bic, smooth_prob) {
  p_clamped <- pmax(smooth_prob, 1e-300)
  entropy <- -sum(smooth_prob * log(p_clamped))
  bic + 2 * entropy
}

#' Automated Model Selection Grid for Markov Switching Models
#'
#' Fits a grid of candidate models across numbers of regimes `k` (including the
#' single-regime `k = 1` baseline) and error distributions (`"Normal"`, `"t"`,
#' `"GED"`, `"sNormal"`, `"st"`, `"sGED"`), and ranks them by information
#' criteria: AIC, BIC, HQIC (Hannan-Quinn), and ICL (Integrated Completed
#' Likelihood, which penalizes BIC by the smoothed classification entropy).
#'
#' @param formula A two-sided model formula of the form `y ~ x1 + x2`.
#' @param data A data frame containing the variables in `formula`.
#' @param switching Optional switching specification passed to [ms_fit()].
#' @param tvtp Optional one-sided TVTP formula passed to [ms_fit()].
#' @param k Integer vector of candidate regime counts (default `1:3`).
#' @param dist Character vector of candidate error distributions (default
#'   `c("Normal", "t")`). Supports `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
#'   `"st"`, and `"sGED"`.
#' @param criterion Ranking criterion used to select `$best`: `"BIC"`
#'   (default), `"ICL"`, `"AIC"`, or `"HQIC"`.
#' @param ... Additional arguments forwarded to [ms_fit()] (such as
#'   `switching_sigma`, `optimizer`, `n_starts`, `sort_regimes`).
#'
#' @return An S3 list of class `"ms_select"` with:
#'   - `table`: data frame of all candidate models sorted by `criterion`
#'   - `best`: the winning fitted model object (`MS_Model` or single-regime list)
#'   - `fits`: named list of all fitted models
#'   - `criterion`: the ranking criterion used
#' @export
#' @examples
#' data(dep)
#' data(indep)
#' df <- data.frame(y = dep[1:150], x1 = indep[1:150, 2], x2 = indep[1:150, 3])
#' sel <- ms_select(y ~ x1 + x2, data = df, switching = ~ 1, k = 1:2, dist = "Normal")
#' print(sel)
ms_select <- function(formula, data, switching = NULL, tvtp = NULL,
                      k = 1:3, dist = c("Normal", "t"),
                      criterion = c("BIC", "ICL", "AIC", "HQIC"),
                      ...) {
  criterion <- match.arg(criterion)
  if (!inherits(formula, "formula")) {
    cli::cli_abort("`formula` must be an R {.cls formula} object.")
  }
  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a {.cls data.frame}.")
  }
  k <- sort(unique(as.integer(k)))
  if (any(k < 1L)) {
    cli::cli_abort("All values in `k` must be >= 1.")
  }
  valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
  if (!all(dist %in% valid_dists)) {
    cli::cli_abort("`dist` entries must be among {.val {valid_dists}}.")
  }

  # Prepare matrix for k = 1 baseline if requested
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  y_vec <- as.numeric(stats::model.response(mf))
  X_mat <- stats::model.matrix(formula, data = mf)

  grid <- expand.grid(k = k, dist = dist, stringsAsFactors = FALSE)
  n_mod <- nrow(grid)
  fits <- vector("list", n_mod)
  rows <- vector("list", n_mod)

  for (idx in seq_len(n_mod)) {
    ki <- grid$k[idx]
    di <- grid$dist[idx]
    mname <- sprintf("k%d_%s", ki, di)

    if (ki == 1L) {
      f1 <- tryCatch(fit_single_regime_mle(y_vec, X_mat, dist = di), error = function(e) NULL)
      fits[[idx]] <- f1
      if (!is.null(f1)) {
        n_obs <- f1$nobs
        p <- f1$nParameter
        ll <- f1$LL
        aic <- -2 * ll + 2 * p
        bic <- -2 * ll + p * log(n_obs)
        hqic <- -2 * ll + 2 * p * log(log(max(n_obs, 3)))
        rows[[idx]] <- data.frame(
          model = mname, k = 1L, dist = di, n_params = p,
          logLik = ll, AIC = aic, BIC = bic, HQIC = hqic,
          ICL = bic, RCM = 0, convergence = f1$convergence,
          stringsAsFactors = FALSE
        )
      }
    } else {
      fk <- tryCatch(
        ms_fit(formula = formula, data = data, switching = switching,
               tvtp = tvtp, k = ki, dist = di, ...),
        error = function(e) NULL
      )
      fits[[idx]] <- fk
      if (!is.null(fk)) {
        n_obs <- stats::nobs(fk)
        p <- fk@nParameter
        ll <- fk@LL
        aic <- -2 * ll + 2 * p
        bic <- -2 * ll + p * log(n_obs)
        hqic <- -2 * ll + 2 * p * log(log(max(n_obs, 3)))
        icl <- compute_icl(bic, fk@smoothProb)
        rcm <- ms_rcm(fk)
        rows[[idx]] <- data.frame(
          model = mname, k = ki, dist = di, n_params = p,
          logLik = ll, AIC = aic, BIC = bic, HQIC = hqic,
          ICL = icl, RCM = rcm, convergence = fk@convergence,
          stringsAsFactors = FALSE
        )
      }
    }
    names(fits)[idx] <- mname
  }

  ok_rows <- Filter(Negate(is.null), rows)
  if (length(ok_rows) == 0L) {
    cli::cli_abort("All candidate models in {.fn ms_select} failed to converge.")
  }

  tbl <- do.call(rbind, ok_rows)
  ord <- order(tbl[[criterion]])
  tbl <- tbl[ord, , drop = FALSE]
  rownames(tbl) <- NULL

  best_name <- tbl$model[1L]

  structure(
    list(
      table = tbl,
      best = fits[[best_name]],
      fits = fits,
      criterion = criterion
    ),
    class = "ms_select"
  )
}

#' @export
print.ms_select <- function(x, ...) {
  lines <- cli::cli_fmt({
    cli::cli_h1("Markov Switching Model Selection (Ranked by {x$criterion})")
    df_p <- x$table
    num_cols <- c("logLik", "AIC", "BIC", "HQIC", "ICL", "RCM")
    for (cn in num_cols) {
      df_p[[cn]] <- round(df_p[[cn]], 2)
    }
    cli::cli_verbatim(utils::capture.output(print(df_p, row.names = FALSE)))
  })
  cli::cat_line(lines)
  invisible(x)
}
