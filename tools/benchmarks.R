#!/usr/bin/env Rscript
# Reproducible computational performance & cross-package speed benchmarks
# for markovswitch. Run from the package root with:
#   Rscript tools/benchmarks.R
#
# Requires CRAN packages MSwM, depmixS4, MSGARCH, and mhsmm for Sections 3–4.

library(markovswitch)

cat("=== Hardware & Session Metadata ===\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
if (file.exists("/proc/cpuinfo")) {
  cpu <- grep("^model name", readLines("/proc/cpuinfo", warn = FALSE), value = TRUE)[1L]
  if (!is.na(cpu)) cat("CPU:", sub("^model name\\s*:\\s*", "", cpu), "\n")
}
print(sessionInfo())
cat("\n")

# ---------------------------------------------------------------------------
# 1. Pure-C Core vs. Pure-R Hamilton Filter
# ---------------------------------------------------------------------------
cat("=== 1. Hamilton Filter: Pure C vs. Pure R ===\n")
hamilton_filter_r <- function(log_lik, P, init_prob) {
  nr <- nrow(log_lik)
  k <- ncol(log_lik)
  filt <- matrix(0, nr, k)
  ll <- 0
  for (t in seq_len(nr)) {
    p_pred <- if (t == 1L) init_prob else as.numeric(P %*% filt[t - 1L, ])
    lw <- log(pmax(p_pred, 1e-300)) + log_lik[t, ]
    m <- max(lw)
    lse <- m + log(sum(exp(lw - m)))
    ll <- ll + lse
    filt[t, ] <- exp(lw - lse)
  }
  ll
}

set.seed(42)
rows_c <- list()
for (T_len in c(500L, 2000L, 10000L, 50000L)) {
  for (k in c(2L, 3L)) {
    ll_mat <- matrix(rnorm(T_len * k, -1, 0.5), nrow = T_len, ncol = k)
    P <- matrix((1 - 0.9) / (k - 1), k, k)
    diag(P) <- 0.9
    ip <- rep(1 / k, k)

    reps_c <- if (T_len <= 2000L) 200L else 20L
    reps_r <- if (T_len <= 2000L) 10L else 3L
    t_c <- system.time(
      for (i in seq_len(reps_c)) markovswitch:::hamilton_filter_cpp(ll_mat, P, ip)
    )[["elapsed"]] * 1000 / reps_c
    t_r <- system.time(
      for (i in seq_len(reps_r)) hamilton_filter_r(ll_mat, P, ip)
    )[["elapsed"]] * 1000 / reps_r

    rows_c[[length(rows_c) + 1L]] <- data.frame(
      T = T_len, k = k,
      C_ms = round(t_c, 3), PureR_ms = round(t_r, 2),
      Speedup = sprintf("%.0fx", t_r / t_c)
    )
  }
}
print(do.call(rbind, rows_c), row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 2. Optimizers Inside markovswitch
# ---------------------------------------------------------------------------
cat("=== 2. Optimizers Inside markovswitch ===\n")
set.seed(101)
for (T_len in c(500L, 2000L, 10000L)) {
  for (k in c(2L, 3L)) {
    P <- matrix((1 - 0.92) / (k - 1), k, k)
    diag(P) <- 0.92
    coeff <- list(
      P = P, S = c(1, 0),
      nS_param = matrix(0.4, 1, 1),
      S_param = matrix(seq(-1, 1, length.out = k), 1, k),
      sigma = matrix(seq(0.3, 1.2, length.out = k), 1, k)
    )
    sim <- ms_simulate(nr = T_len, coeff = coeff, k = k, dist = "Normal")
    df <- data.frame(y = as.numeric(sim@dep), x1 = sim@indep[, 2])
    for (opt in c("EM", "EM-BFGS", "BFGS")) {
      ms <- median(replicate(3L, system.time(
        ms_fit(y ~ x1, data = df, switching = ~ 1, k = k, optimizer = opt)
      )[["elapsed"]])) * 1000
      cat(sprintf("T=%5d, k=%d, %-7s: %6.1f ms\n", T_len, k, opt, ms))
    }
  }
}
cat("\n=== 2b. Specialized Models on Bundled Empirical Datasets ===\n")
data(gnp_hamilton, package = "markovswitch")
data(us_macro, package = "markovswitch")
gnp_growth <- 100 * diff(log(gnp_hamilton))
macro_mat <- cbind(
  gdp_growth = 100 * diff(log(us_macro$gdp)),
  d_unrate = diff(us_macro$unrate)
)
t_msm <- median(replicate(3L, system.time(
  ms_var_fit(gnp_growth, n_lag = 4L, k = 2L, type = "MSM")
)[["elapsed"]])) * 1000
t_var <- median(replicate(3L, system.time(
  ms_var_fit(macro_mat, n_lag = 1L, k = 2L)
)[["elapsed"]])) * 1000
cat(sprintf("Hamilton (1989) exact MSM(2)-AR(4) (T=%d): %.0f ms\n", length(gnp_growth) - 4L, t_msm))
cat(sprintf("Bivariate MS-VAR(1) full cov (T=%d):       %.0f ms\n\n", nrow(macro_mat) - 1L, t_var))

# ---------------------------------------------------------------------------
# 3. Cross-Package Speed Comparison on CRAN (Univariate)
# ---------------------------------------------------------------------------
pkgs <- c("MSwM", "depmixS4", "MSGARCH")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing_pkgs) > 0L) {
  cat("Skipping Section 3 (missing packages:", paste(missing_pkgs, collapse = ", "), ")\n")
} else {
  cat("=== 3. Cross-Package Speed Comparison ===\n")
  bench_one <- function(T_len, k, reps = 3L) {
    set.seed(42 + k)
    P <- matrix((1 - 0.92) / (k - 1), k, k)
    diag(P) <- 0.92
    coeff <- list(
      P = P, S = c(1),
      nS_param = matrix(numeric(0), 0, 1),
      S_param = matrix(seq(-2.0, 2.0, length.out = k), 1, k),
      sigma = matrix(seq(0.4, 1.6, length.out = k), 1, k)
    )
    sim <- ms_simulate(nr = T_len, coeff = coeff, k = k, dist = "Normal")
    df <- data.frame(y = as.numeric(sim@dep))
    lm0 <- lm(y ~ 1, data = df)

    t_em <- median(replicate(reps, system.time(
      ms_fit(y ~ 1, data = df, k = k, dist = "Normal", optimizer = "EM")
    )[["elapsed"]])) * 1000

    t_bfgs <- median(replicate(reps, system.time(
      ms_fit(y ~ 1, data = df, k = k, dist = "Normal", optimizer = "BFGS")
    )[["elapsed"]])) * 1000

    t_dep <- tryCatch(
      median(replicate(reps, system.time({
        set.seed(1)
        depmixS4::fit(depmixS4::depmix(y ~ 1, data = df, nstates = k), verbose = FALSE)
      })[["elapsed"]])) * 1000,
      error = function(e) NA_real_
    )

    reps_slow <- if (T_len >= 10000L && k >= 3L) 1L else reps
    t_mswm <- tryCatch(
      median(replicate(reps_slow, system.time(
        suppressWarnings(MSwM::msmFit(
          lm0, k = k, sw = c(TRUE, TRUE),
          control = list(parallelization = FALSE)
        ))
      )[["elapsed"]])) * 1000,
      error = function(e) NA_real_
    )

    spec_g <- MSGARCH::CreateSpec(
      variance.spec = list(model = "sGARCH"),
      distribution.spec = list(distribution = "norm"),
      switch.spec = list(K = k)
    )
    t_msg <- tryCatch(
      median(replicate(reps_slow, system.time(
        MSGARCH::FitML(spec = spec_g, data = df$y)
      )[["elapsed"]])) * 1000,
      error = function(e) NA_real_
    )

    cat(sprintf("  k=%d, T=%5d | EM=%5.0f | BFGS=%5.0f | depmix=%5.0f | MSwM=%6.0f | MSGARCH=%6.0f\n",
                k, T_len, t_em, t_bfgs, t_dep, t_mswm, t_msg))
    flush.console()

    data.frame(
      k = k, T = T_len,
      markovswitch_EM = t_em, markovswitch_BFGS = t_bfgs,
      depmixS4 = t_dep, MSwM = t_mswm, MSGARCH = t_msg
    )
  }

  grid <- expand.grid(T_len = c(500L, 2000L, 10000L), k = c(2L, 3L, 4L))
  res <- do.call(rbind, Map(bench_one, grid$T_len, grid$k))
  print(res, row.names = FALSE)
}

# ---------------------------------------------------------------------------
# 4. Cross-Package Speed Comparison on CRAN (Multivariate MS)
# ---------------------------------------------------------------------------
mv_pkgs <- c("depmixS4", "mhsmm")
missing_mv <- mv_pkgs[!vapply(mv_pkgs, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing_mv) > 0L) {
  cat("\nSkipping Section 4 (missing packages:", paste(missing_mv, collapse = ", "), ")\n")
} else {
  cat("\n=== 4. Multivariate MS Cross-Package Speed Comparison ===\n")
  bench_mv_one <- function(T_len, k, nEq, reps = 3L) {
    set.seed(200 + 10 * nEq + k)
    P <- matrix((1 - 0.92) / (k - 1), k, k)
    diag(P) <- 0.92
    # Simulate correlated k-regime multivariate Normal series
    st <- integer(T_len)
    st[1L] <- 1L
    for (t in 2:T_len) st[t] <- sample.int(k, 1L, prob = P[, st[t - 1L]])
    Y <- matrix(0, T_len, nEq)
    for (j in seq_len(k)) {
      idx <- which(st == j)
      if (length(idx) == 0L) next
      mu_j <- seq(-1.5, 1.5, length.out = k)[j] + seq(-0.4, 0.4, length.out = nEq)
      sd_j <- seq(0.4, 1.4, length.out = k)[j]
      rho_j <- 0.2 + 0.25 * (j - 1) / max(k - 1, 1)
      Sig_j <- sd_j^2 * (diag(1 - rho_j, nEq) + matrix(rho_j, nEq, nEq))
      L_j <- chol(Sig_j)
      Y[idx, ] <- matrix(rnorm(length(idx) * nEq), length(idx), nEq) %*% L_j +
        matrix(mu_j, length(idx), nEq, byrow = TRUE)
    }
    colnames(Y) <- paste0("y", seq_len(nEq))
    df <- as.data.frame(Y)
    indep <- matrix(1, T_len, 1L)
    S_vec <- 1L

    t_em_diag <- median(replicate(reps, system.time(
      ms_fit_mv(Y, indep, S = S_vec, k = k, diag_cov = TRUE, optimizer = "EM")
    )[["elapsed"]])) * 1000

    t_bfgs_diag <- median(replicate(reps, system.time(
      ms_fit_mv(Y, indep, S = S_vec, k = k, diag_cov = TRUE, optimizer = "BFGS")
    )[["elapsed"]])) * 1000

    t_em_full <- median(replicate(reps, system.time(
      ms_fit_mv(Y, indep, S = S_vec, k = k, diag_cov = FALSE, optimizer = "EM")
    )[["elapsed"]])) * 1000

    t_bfgs_full <- median(replicate(reps, system.time(
      ms_fit_mv(Y, indep, S = S_vec, k = k, diag_cov = FALSE, optimizer = "BFGS")
    )[["elapsed"]])) * 1000

    forms <- lapply(colnames(Y), function(nm) stats::as.formula(paste(nm, "~ 1")))
    fams <- rep(list(stats::gaussian()), nEq)
    reps_dep <- if (T_len >= 10000L && k >= 3L) 1L else reps
    t_dep <- tryCatch(
      median(replicate(reps_dep, system.time({
        set.seed(1)
        depmixS4::fit(
          depmixS4::depmix(forms, data = df, nstates = k, family = fams),
          verbose = FALSE
        )
      })[["elapsed"]])) * 1000,
      error = function(e) NA_real_
    )

    # mhsmm full-covariance MVN HMM
    km <- stats::kmeans(Y, centers = k, nstart = 5L)
    b_init <- list(
      mu = lapply(seq_len(k), function(j) as.numeric(km$centers[j, ])),
      sigma = lapply(seq_len(k), function(j) stats::cov(Y[km$cluster == j, , drop = FALSE]))
    )
    P_init <- matrix((1 - 0.85) / (k - 1), k, k); diag(P_init) <- 0.85
    init_hmm <- mhsmm::hmmspec(
      init = rep(1 / k, k), trans = P_init, parms.emis = b_init,
      dens.emis = mhsmm::dmvnorm.hsmm
    )
    train_hmm <- list(x = Y, N = T_len)
    t_mhsmm <- tryCatch(
      median(replicate(reps, system.time(
        mhsmm::hmmfit(train_hmm, init_hmm, mstep = mhsmm::mstep.mvnorm)
      )[["elapsed"]])) * 1000,
      error = function(e) NA_real_
    )

    cat(sprintf("  p=%d, k=%d, T=%5d | diag: EM=%4.0f BFGS=%4.0f depmix=%5.0f | full: EM=%4.0f BFGS=%4.0f mhsmm=%5.0f\n",
                nEq, k, T_len, t_em_diag, t_bfgs_diag, t_dep, t_em_full, t_bfgs_full, t_mhsmm))
    flush.console()

    data.frame(
      nEq = nEq, k = k, T = T_len,
      ms_EM_diag = t_em_diag, ms_BFGS_diag = t_bfgs_diag, depmixS4_diag = t_dep,
      ms_EM_full = t_em_full, ms_BFGS_full = t_bfgs_full, mhsmm_full = t_mhsmm
    )
  }

  mv_grid <- expand.grid(T_len = c(500L, 2000L, 10000L), k = c(2L, 3L), nEq = c(2L, 3L))
  mv_res <- do.call(rbind, Map(bench_mv_one, mv_grid$T_len, mv_grid$k, mv_grid$nEq))
  print(mv_res, row.names = FALSE)
}
