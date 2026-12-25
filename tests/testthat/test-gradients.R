# Analytical vs central finite-difference gradient checks for all univariate & MV specs

test_that("univariate analytical gradients match central finite differences for all 6 distributions (constant P and TVTP)", {
  data(dep)
  data(indep)
  y <- dep[1:80]
  X <- indep[1:80, ]
  Z <- cbind(1, as.numeric(scale(X[, 2])))

  check_uni_grad <- function(dist, S = c(1, 0, 0), k = 2L,
                             sw_sig = TRUE, sw_dist = TRUE,
                             init_prob = "ergodic", tvtp = NULL, na_idx = NULL) {
    y_use <- y
    if (!is.null(na_idx)) y_use[na_idx] <- NA_real_
    n_S <- sum(S == 1)
    n_nS <- sum(S == 0)
    indep_S <- X[, which(S == 1), drop = FALSE]
    indep_nS <- X[, which(S == 0), drop = FALSE]
    n_z <- if (is.null(tvtp)) 0L else ncol(tvtp)
    spec <- build_param_spec(k, n_S, n_nS, dist, switching_sigma = sw_sig,
                             switching_dist = sw_dist, n_z = n_z)
    set.seed(17)
    th <- rnorm(spec$n_free, 0, 0.25)
    ll_fn <- function(t) {
      rp <- unpack_free_unconstrained(t, spec)
      ms_loglik(rp, dep = y_use, indep_S = indep_S, indep_nS = indep_nS,
                k = k, S = S, dist = dist, type = "optim",
                init_prob = init_prob, tvtp_indep = tvtp)
    }
    g_an <- univariate_grad_unc(th, y_use, indep_S, indep_nS, spec,
                                init_prob = init_prob, tvtp_indep = tvtp)
    eps <- 1e-6
    g_num <- vapply(seq_along(th), function(j) {
      tp <- th; tm <- th
      tp[j] <- tp[j] + eps; tm[j] <- tm[j] - eps
      (ll_fn(tp) - ll_fn(tm)) / (2 * eps)
    }, numeric(1))
    expect_lt(max(abs(g_an - g_num)), 1e-4)
  }

  for (d in c("Normal", "t", "GED", "sNormal", "st", "sGED")) {
    check_uni_grad(d)
    check_uni_grad(d, tvtp = Z)
  }
  check_uni_grad("st", sw_sig = FALSE, sw_dist = FALSE, na_idx = c(12L, 35L))
  check_uni_grad("sGED", k = 3L, S = c(1, 1, 0), init_prob = "uniform")
})

test_that("multivariate analytical gradients match central finite differences (Normal & t, diag & full, constant P & TVTP)", {
  set.seed(55)
  nr <- 60L
  nEq <- 2L
  Y <- matrix(rnorm(nr * nEq), nrow = nr, ncol = nEq)
  X1 <- cbind(1, rnorm(nr))
  X2 <- cbind(1, rnorm(nr))
  indep_S_list <- list(X1[, 1, drop = FALSE], X2[, 1, drop = FALSE])
  indep_nS_list <- list(X1[, 2, drop = FALSE], X2[, 2, drop = FALSE])
  n_S <- c(1L, 1L)
  n_nS <- c(1L, 1L)
  Z <- cbind(1, rnorm(nr))

  check_mv_grad <- function(dist, diag_cov, tvtp = NULL, k = 2L) {
    n_z <- if (is.null(tvtp)) 0L else ncol(tvtp)
    n_cov_j <- if (diag_cov) nEq else as.integer(nEq * (nEq + 1L) / 2L)
    n_v <- if (dist == "t") k else 0L
    n_p <- if (n_z > 0L) k * (k - 1L) * n_z else k * (k - 1L)
    n_tot <- sum(n_nS) + k * sum(n_S) + k * n_cov_j + n_v + n_p

    set.seed(23)
    th <- rnorm(n_tot, 0, 0.2)
    ll_fn <- function(t) {
      mv_loglik_core(t, Y, indep_S_list, indep_nS_list,
                     k = k, nEq = nEq, n_S = n_S, n_nS = n_nS,
                     diag_cov = diag_cov, dist = dist,
                     tvtp_indep = tvtp, init_prob = "ergodic",
                     type = "optim")
    }
    g_an <- mv_grad_unc(th, Y, indep_S_list, indep_nS_list,
                        k = k, nEq = nEq, n_S = n_S, n_nS = n_nS,
                        diag_cov = diag_cov, dist = dist,
                        tvtp_indep = tvtp, init_prob = "ergodic")
    eps <- 1e-6
    g_num <- vapply(seq_along(th), function(j) {
      tp <- th; tm <- th
      tp[j] <- tp[j] + eps; tm[j] <- tm[j] - eps
      (ll_fn(tp) - ll_fn(tm)) / (2 * eps)
    }, numeric(1))
    expect_lt(max(abs(g_an - g_num)), 1e-4)
  }

  for (d in c("Normal", "t")) {
    for (dc in c(TRUE, FALSE)) {
      check_mv_grad(d, dc, tvtp = NULL)
      check_mv_grad(d, dc, tvtp = Z)
    }
  }
  check_mv_grad("Normal", diag_cov = FALSE, tvtp = NULL, k = 3L)
})
