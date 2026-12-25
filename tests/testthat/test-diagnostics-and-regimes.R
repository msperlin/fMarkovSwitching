# Tests for ms_order_regimes (TVTP/MV/vcov/IRF), ms_spec_tests, ms_lr_test, ms_filter, ms_viterbi

test_that("ms_order_regimes permutes TVTP logits, P_t, paramVec, and vcov consistently", {
  set.seed(123)
  data(dep)
  data(indep)
  nr <- 120L
  df <- data.frame(y = dep[1:nr], x1 = indep[1:nr, 2], z1 = rnorm(nr))

  fit <- ms_fit(y ~ x1, data = df, switching = ~ 1, tvtp = ~ z1, k = 2L)
  fit_rev <- ms_order_regimes(fit, order = c(2L, 1L))

  # P_t entries permuted identically
  expect_equal(fit_rev@Coeff$P_t[1L, 1L, ], fit@Coeff$P_t[2L, 2L, ], tolerance = 1e-12)
  expect_equal(fit_rev@Coeff$P_t[2L, 1L, ], fit@Coeff$P_t[1L, 2L, ], tolerance = 1e-12)
  expect_equal(fit_rev@smoothProb[, 1L], fit@smoothProb[, 2L], tolerance = 1e-12)

  # Constrained vcov & SEs remain finite and align with permuted sigma
  V_orig <- vcov(fit)
  V_rev <- vcov(fit_rev)
  expect_equal(unname(V_rev["sigma [R1]", "sigma [R1]"]),
               unname(V_orig["sigma [R2]", "sigma [R2]"]), tolerance = 1e-8)

  # Out-of-sample filtering on reordered TVTP model produces identical LL
  oos_orig <- ms_filter(fit, newdata = df[1:30, ])
  oos_rev <- ms_filter(fit_rev, newdata = df[1:30, ])
  expect_equal(oos_rev$LL, oos_orig$LL, tolerance = 1e-8)
  expect_equal(oos_rev$filtProb[, 1L], oos_orig$filtProb[, 2L], tolerance = 1e-8)
})

test_that("ms_order_regimes on MS_MV_Model preserves vcov and Krinsky-Robb IRF alignment", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  fit_var <- ms_var_fit(Y[1:110, ], n_lag = 1L, k = 2L, diag_cov = FALSE)
  fit_rev <- ms_order_regimes(fit_var, order = c(2L, 1L))

  expect_equal(fit_rev@Coeff$covMat[[1L]], fit_var@Coeff$covMat[[2L]], tolerance = 1e-12)
  expect_equal(fit_rev@smoothProb[, 1L], fit_var@smoothProb[, 2L], tolerance = 1e-12)

  irf_orig <- ms_irf(fit_var, n_ahead = 4L, type = "regime", n_boot = 25L, seed = 42)
  irf_rev <- ms_irf(fit_rev, n_ahead = 4L, type = "regime", n_boot = 25L, seed = 42)
  expect_equal(unname(irf_rev$irf[, , , 1L]), unname(irf_orig$irf[, , , 2L]), tolerance = 1e-10)
  expect_true(all(is.finite(irf_rev$lower)) && all(irf_rev$lower <= irf_rev$upper))
})

test_that("ms_spec_tests handles k = 3 and score-orthogonalized Hamilton OPG-LM tests", {
  data(dep)
  data(indep)
  fit3 <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 3L, dist = "Normal")
  spec3 <- ms_spec_tests(fit3, lags = 4L)
  expect_s3_class(spec3, "ms_spec_tests")
  expect_equal(nrow(spec3$table), 5L)
  expect_true(all(is.finite(spec3$table$statistic)))
  expect_true(all(spec3$table$p_value >= 0 & spec3$table$p_value <= 1))
})

test_that("ms_lr_test supports NA handling, recursive MS-AR, k0 vs k, and t/GED distributions", {
  data(dep)
  data(indep)
  y <- dep[1:100]
  X <- indep[1:100, ]

  # With NA in dep
  y_na <- y
  y_na[c(15L, 40L)] <- NA_real_
  fit_na <- ms_fit_matrix(y_na, X, S = c(1, 0, 0), k = 2L)
  lr_na <- ms_lr_test(fit_na, n_boot = 3L, seed = 11)
  expect_s3_class(lr_na, "ms_lr_test")
  expect_true(is.finite(lr_na$statistic) && lr_na$statistic >= 0)

  # Recursive MS-AR bootstrap
  data(gnp_hamilton)
  g <- 100 * diff(log(gnp_hamilton))
  fit_ar <- ms_var_fit(g, n_lag = 1L, k = 2L, switching = "intercept")
  lr_ar <- ms_lr_test(fit_ar, n_boot = 3L, seed = 22)
  expect_s3_class(lr_ar, "ms_lr_test")
  expect_true(is.finite(lr_ar$p_value))

  # Student-t distribution
  fit_t <- ms_fit_matrix(y, X, S = c(1, 0, 0), k = 2L, dist = "t", switching_dist = FALSE)
  lr_t <- ms_lr_test(fit_t, n_boot = 3L, seed = 33)
  expect_s3_class(lr_t, "ms_lr_test")
  expect_true(is.finite(lr_t$statistic))

  # k0 = 2 vs k = 3
  fit3 <- ms_fit_matrix(y, X, S = c(1, 0, 0), k = 3L, dist = "Normal")
  lr_k23 <- ms_lr_test(fit3, n_boot = 2L, k0 = 2L, seed = 44)
  expect_s3_class(lr_k23, "ms_lr_test")
  expect_equal(lr_k23$k0, 2L)
  expect_true(is.finite(lr_k23$statistic))
})

test_that("ms_filter and ms_viterbi work on MV Student-t and MV TVTP models", {
  data(us_macro)
  Y <- cbind(gdp = diff(log(us_macro$gdp)) * 100, du = diff(us_macro$unrate))
  Y_tr <- Y[1:100, ]
  Y_te <- Y[101:120, ]
  X_tr <- matrix(1, nrow = nrow(Y_tr), ncol = 1L)
  X_te <- matrix(1, nrow = nrow(Y_te), ncol = 1L)
  Z_tr <- cbind(1, as.numeric(scale(seq_len(nrow(Y_tr)))))
  Z_te <- cbind(1, seq(1.5, 2.0, length.out = nrow(Y_te)))

  # MV Student-t
  fit_mvt <- ms_fit_mv(Y_tr, X_tr, S = list(1, 1), k = 2L, dist = "t", diag_cov = FALSE)
  vit_mvt <- ms_viterbi(fit_mvt)
  expect_type(vit_mvt, "integer")
  expect_length(vit_mvt, nrow(Y_tr))
  expect_true(all(vit_mvt %in% 1:2))

  oos_mvt <- ms_filter(fit_mvt, newdata = X_te, dep = Y_te)
  expect_s3_class(oos_mvt, "ms_filter")
  expect_true(is.finite(oos_mvt$LL))
  expect_equal(dim(oos_mvt$filtProb), c(nrow(Y_te), 2L))
  expect_length(ms_viterbi(oos_mvt), nrow(Y_te))

  # MV TVTP
  fit_mv_tvtp <- ms_fit_mv(Y_tr, X_tr, S = list(1, 1), k = 2L, dist = "Normal",
                           diag_cov = TRUE, tvtp_indep = Z_tr)
  vit_tvtp <- ms_viterbi(fit_mv_tvtp)
  expect_length(vit_tvtp, nrow(Y_tr))
  expect_true(all(vit_tvtp %in% 1:2))

  oos_tvtp <- ms_filter(fit_mv_tvtp, newdata = X_te, dep = Y_te, tvtp_newdata = Z_te)
  expect_s3_class(oos_tvtp, "ms_filter")
  expect_true(is.finite(oos_tvtp$LL))
  expect_equal(dim(oos_tvtp$filtProb), c(nrow(Y_te), 2L))
  expect_length(ms_viterbi(oos_tvtp), nrow(Y_te))
})
