#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <math.h>
#include <stdlib.h>

/* Column-major index for an nrow x ncol R matrix */
#define MAT(x, r, c, nrow) ((x)[(r) + (c) * (nrow)])
/* 3D column-major index for a k x k x nr array */
#define ARR3(x, r, c, t, k) ((x)[(r) + (c) * (k) + (t) * (k) * (k)])

/*
 * Log-space Hamilton filter with configurable initial state probabilities
 * and full t = 0 .. nr-1 likelihood accumulation.
 */
SEXP hamilton_filter_c(SEXP log_lik_sexp, SEXP P_sexp, SEXP init_prob_sexp) {
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    int is_missing = 0;
    for (int j = 0; j < k; ++j) {
      if (ISNA(MAT(log_lik, t, j, nr))) {
        is_missing = 1;
        break;
      }
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;

    for (int j = 0; j < k; ++j) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[j];
      } else {
        for (int i = 0; i < k; ++i) {
          p_pred += MAT(P, j, i, k) * MAT(filt, t - 1, i, nr);
        }
      }
      if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, j, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing) {
        lw[j] = log(p_pred) + MAT(log_lik, t, j, nr);
        if (lw[j] > max_lw) {
          max_lw = lw[j];
        }
      }
    }

    if (is_missing) {
      log_ft_vec[t] = 0.0;
      for (int j = 0; j < k; ++j) {
        MAT(filt, t, j, nr) = MAT(pred, t, j, nr) / pred_sum;
      }
      continue;
    }

    if (!R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int j = 0; j < k; ++j) {
          MAT(filt, tt, j, nr) = 1.0 / (double)k;
          if (tt > t) {
            MAT(pred, tt, j, nr) = 1.0 / (double)k;
          }
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
      sum_exp += exp(lw[j] - max_lw);
    }

    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int j = 0; j < k; ++j) {
      MAT(filt, t, j, nr) = exp(lw[j] - log_ft);
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Log-space Hamilton filter for Time-Varying Transition Probabilities (TVTP).
 * P_arr is a k x k x nr array where P_arr[j, i, t] = P(S_t = j | S_{t-1} = i).
 */
SEXP hamilton_filter_tvtp_c(SEXP log_lik_sexp, SEXP P_arr_sexp, SEXP init_prob_sexp) {
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P_arr = REAL(P_arr_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    int is_missing = 0;
    for (int j = 0; j < k; ++j) {
      if (ISNA(MAT(log_lik, t, j, nr))) {
        is_missing = 1;
        break;
      }
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;

    for (int j = 0; j < k; ++j) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[j];
      } else {
        for (int i = 0; i < k; ++i) {
          p_pred += ARR3(P_arr, j, i, t, k) * MAT(filt, t - 1, i, nr);
        }
      }
      if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, j, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing) {
        lw[j] = log(p_pred) + MAT(log_lik, t, j, nr);
        if (lw[j] > max_lw) {
          max_lw = lw[j];
        }
      }
    }

    if (is_missing) {
      log_ft_vec[t] = 0.0;
      for (int j = 0; j < k; ++j) {
        MAT(filt, t, j, nr) = MAT(pred, t, j, nr) / pred_sum;
      }
      continue;
    }

    if (!R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int j = 0; j < k; ++j) {
          MAT(filt, tt, j, nr) = 1.0 / (double)k;
          if (tt > t) {
            MAT(pred, tt, j, nr) = 1.0 / (double)k;
          }
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
      sum_exp += exp(lw[j] - max_lw);
    }

    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int j = 0; j < k; ++j) {
      MAT(filt, t, j, nr) = exp(lw[j] - log_ft);
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Backward Kim (1994) smoother for constant transition matrix P.
 */
SEXP kim_smoother_c(SEXP filt_sexp, SEXP pred_sexp, SEXP P_sexp) {
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *P = REAL(P_sexp);

  SEXP smooth_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *smooth = REAL(smooth_sexp);

  for (int j = 0; j < k; ++j) {
    MAT(smooth, nr - 1, j, nr) = MAT(filt, nr - 1, j, nr);
  }

  for (int t = nr - 2; t >= 0; --t) {
    double row_sum = 0.0;
    for (int j1 = 0; j1 < k; ++j1) {
      double acc = 0.0;
      for (int j2 = 0; j2 < k; ++j2) {
        const double denom = MAT(pred, t + 1, j2, nr);
        if (denom > 0.0) {
          acc += MAT(smooth, t + 1, j2, nr) * MAT(P, j2, j1, k) / denom;
        }
      }
      const double val = MAT(filt, t, j1, nr) * acc;
      MAT(smooth, t, j1, nr) = val;
      row_sum += val;
    }
    if (row_sum > 0.0) {
      for (int j1 = 0; j1 < k; ++j1) {
        MAT(smooth, t, j1, nr) /= row_sum;
      }
    }
  }

  UNPROTECT(1);
  return smooth_sexp;
}

/*
 * Backward Kim (1994) smoother for time-varying transition matrices P_arr (k x k x nr).
 */
SEXP kim_smoother_tvtp_c(SEXP filt_sexp, SEXP pred_sexp, SEXP P_arr_sexp) {
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *P_arr = REAL(P_arr_sexp);

  SEXP smooth_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *smooth = REAL(smooth_sexp);

  for (int j = 0; j < k; ++j) {
    MAT(smooth, nr - 1, j, nr) = MAT(filt, nr - 1, j, nr);
  }

  for (int t = nr - 2; t >= 0; --t) {
    double row_sum = 0.0;
    for (int j1 = 0; j1 < k; ++j1) {
      double acc = 0.0;
      for (int j2 = 0; j2 < k; ++j2) {
        const double denom = MAT(pred, t + 1, j2, nr);
        if (denom > 0.0) {
          acc += MAT(smooth, t + 1, j2, nr) * ARR3(P_arr, j2, j1, t + 1, k) / denom;
        }
      }
      const double val = MAT(filt, t, j1, nr) * acc;
      MAT(smooth, t, j1, nr) = val;
      row_sum += val;
    }
    if (row_sum > 0.0) {
      for (int j1 = 0; j1 < k; ++j1) {
        MAT(smooth, t, j1, nr) /= row_sum;
      }
    }
  }

  UNPROTECT(1);
  return smooth_sexp;
}

/*
 * Pairwise joint smoothed probabilities summed over t = 1..nr-1 for EM M-step.
 * Returns k x k matrix J where J[j2, j1] = sum_{t=1}^{nr-1} P(S_t = j2, S_{t-1} = j1 | Y_T).
 */
SEXP kim_joint_sum_c(SEXP filt_sexp, SEXP pred_sexp, SEXP smooth_sexp, SEXP P_sexp) {
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *smooth = REAL(smooth_sexp);
  const double *P = REAL(P_sexp);

  SEXP joint_sexp = PROTECT(allocMatrix(REALSXP, k, k));
  double *joint = REAL(joint_sexp);
  for (int idx = 0; idx < k * k; ++idx) {
    joint[idx] = 0.0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j2 = 0; j2 < k; ++j2) {
      const double denom = MAT(pred, t, j2, nr);
      if (denom > 0.0) {
        const double factor = MAT(smooth, t, j2, nr) / denom;
        for (int j1 = 0; j1 < k; ++j1) {
          MAT(joint, j2, j1, k) += factor * MAT(P, j2, j1, k) * MAT(filt, t - 1, j1, nr);
        }
      }
    }
  }

  UNPROTECT(1);
  return joint_sexp;
}

/*
 * Simulate Markov chain one-hot state matrix using initial probabilities init_prob.
 */
SEXP simulate_states_c(SEXP nr_sexp, SEXP P_sexp, SEXP u_sexp, SEXP init_prob_sexp) {
  const int nr = asInteger(nr_sexp);
  const int k = nrows(P_sexp);
  const double *P = REAL(P_sexp);
  const double *u = REAL(u_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP states_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *states = REAL(states_sexp);

  for (int idx = 0; idx < nr * k; ++idx) {
    states[idx] = 0.0;
  }

  int cur = k - 1;
  {
    const double r0 = u[0];
    double cum0 = 0.0;
    for (int j = 0; j < k; ++j) {
      cum0 += init_prob[j];
      if (r0 <= cum0) {
        cur = j;
        break;
      }
    }
  }
  MAT(states, 0, cur, nr) = 1.0;

  for (int t = 1; t < nr; ++t) {
    const double r = u[t];
    double cum = 0.0;
    int next_state = k - 1;
    for (int j = 0; j < k; ++j) {
      cum += MAT(P, j, cur, k);
      if (r <= cum) {
        next_state = j;
        break;
      }
    }
    MAT(states, t, next_state, nr) = 1.0;
    cur = next_state;
  }

  UNPROTECT(1);
  return states_sexp;
}

/*
 * Fast Multivariate Normal log-density evaluation given residual matrix E (nr x nEq)
 * and upper-triangular Cholesky factor R_chol (nEq x nEq, where Sigma = R_chol' R_chol).
 */
SEXP mvn_log_density_c(SEXP E_sexp, SEXP R_chol_sexp) {
  const int nr = nrows(E_sexp);
  const int p = ncols(E_sexp);
  const double *E = REAL(E_sexp);
  const double *R = REAL(R_chol_sexp);

  SEXP out_sexp = PROTECT(allocVector(REALSXP, nr));
  double *out = REAL(out_sexp);

  double log_det = 0.0;
  for (int i = 0; i < p; ++i) {
    const double d = MAT(R, i, i, p);
    if (d <= 0.0 || !R_FINITE(d)) {
      for (int t = 0; t < nr; ++t) out[t] = -1e6;
      UNPROTECT(1);
      return out_sexp;
    }
    log_det += log(d);
  }
  const double const_term = -0.5 * ((double)p * log(2.0 * M_PI) + 2.0 * log_det);

  double *z = (double *)R_alloc((size_t)p, sizeof(double));
  for (int t = 0; t < nr; ++t) {
    double quad = 0.0;
    /* Forward solve R' z = e_t (R is upper triangular, so R' is lower triangular) */
    for (int i = 0; i < p; ++i) {
      double acc = MAT(E, t, i, nr);
      for (int j = 0; j < i; ++j) {
        acc -= MAT(R, j, i, p) * z[j];
      }
      z[i] = acc / MAT(R, i, i, p);
      quad += z[i] * z[i];
    }
    out[t] = const_term - 0.5 * quad;
  }

  UNPROTECT(1);
  return out_sexp;
}

/*
 * Fast Multivariate Student-t log-density evaluation given residual matrix E (nr x nEq),
 * upper-triangular Cholesky factor R_chol (Sigma = R_chol' R_chol), and scalar df > 0.
 */
SEXP mvt_log_density_c(SEXP E_sexp, SEXP R_chol_sexp, SEXP df_sexp) {
  const int nr = nrows(E_sexp);
  const int p = ncols(E_sexp);
  const double *E = REAL(E_sexp);
  const double *R = REAL(R_chol_sexp);
  const double v = asReal(df_sexp);

  SEXP out_sexp = PROTECT(allocVector(REALSXP, nr));
  double *out = REAL(out_sexp);

  if (!R_FINITE(v) || v <= 0.0) {
    for (int t = 0; t < nr; ++t) out[t] = -1e6;
    UNPROTECT(1);
    return out_sexp;
  }

  double log_det = 0.0;
  for (int i = 0; i < p; ++i) {
    const double d = MAT(R, i, i, p);
    if (d <= 0.0 || !R_FINITE(d)) {
      for (int t = 0; t < nr; ++t) out[t] = -1e6;
      UNPROTECT(1);
      return out_sexp;
    }
    log_det += log(d);
  }

  const double half_vp = 0.5 * (v + (double)p);
  const double const_term = lgammafn(half_vp) - lgammafn(0.5 * v)
    - 0.5 * (double)p * log(M_PI * v) - log_det;

  double *z = (double *)R_alloc((size_t)p, sizeof(double));
  for (int t = 0; t < nr; ++t) {
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      double acc = MAT(E, t, i, nr);
      for (int j = 0; j < i; ++j) {
        acc -= MAT(R, j, i, p) * z[j];
      }
      z[i] = acc / MAT(R, i, i, p);
      quad += z[i] * z[i];
    }
    out[t] = const_term - half_vp * log1p(quad / v);
  }

  UNPROTECT(1);
  return out_sexp;
}

/*
 * Log-space Viterbi algorithm for constant transition matrix P.
 * Returns 1-indexed integer vector of most likely state path.
 */
SEXP viterbi_c(SEXP log_lik_sexp, SEXP P_sexp, SEXP init_prob_sexp) {
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  const double eps_prob = 1e-300;
  double *delta_prev = (double *)R_alloc((size_t)k, sizeof(double));
  double *delta_curr = (double *)R_alloc((size_t)k, sizeof(double));
  double *logP = (double *)R_alloc((size_t)(k * k), sizeof(double));
  int *psi = (int *)R_alloc((size_t)(nr * k), sizeof(int));

  for (int idx = 0; idx < k * k; ++idx) {
    const double pval = P[idx] < eps_prob ? eps_prob : P[idx];
    logP[idx] = log(pval);
  }

  for (int j = 0; j < k; ++j) {
    const double ip = init_prob[j] < eps_prob ? eps_prob : init_prob[j];
    const double emit = ISNA(MAT(log_lik, 0, j, nr)) ? 0.0 : MAT(log_lik, 0, j, nr);
    delta_prev[j] = log(ip) + emit;
    MAT(psi, 0, j, nr) = 0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j = 0; j < k; ++j) {
      double best_val = R_NegInf;
      int best_i = 0;
      for (int i = 0; i < k; ++i) {
        const double cand = delta_prev[i] + MAT(logP, j, i, k);
        if (cand > best_val) {
          best_val = cand;
          best_i = i;
        }
      }
      const double emit = ISNA(MAT(log_lik, t, j, nr)) ? 0.0 : MAT(log_lik, t, j, nr);
      delta_curr[j] = best_val + emit;
      MAT(psi, t, j, nr) = best_i;
    }
    for (int j = 0; j < k; ++j) {
      delta_prev[j] = delta_curr[j];
    }
  }

  SEXP path_sexp = PROTECT(allocVector(INTSXP, nr));
  int *path = INTEGER(path_sexp);

  int best_last = 0;
  double best_val = delta_prev[0];
  for (int j = 1; j < k; ++j) {
    if (delta_prev[j] > best_val) {
      best_val = delta_prev[j];
      best_last = j;
    }
  }
  path[nr - 1] = best_last + 1;
  for (int t = nr - 2; t >= 0; --t) {
    const int prev_s = MAT(psi, t + 1, path[t + 1] - 1, nr);
    path[t] = prev_s + 1;
  }

  UNPROTECT(1);
  return path_sexp;
}

/*
 * Log-space Viterbi algorithm for time-varying transition matrices P_arr (k x k x nr).
 */
SEXP viterbi_tvtp_c(SEXP log_lik_sexp, SEXP P_arr_sexp, SEXP init_prob_sexp) {
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P_arr = REAL(P_arr_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  const double eps_prob = 1e-300;
  double *delta_prev = (double *)R_alloc((size_t)k, sizeof(double));
  double *delta_curr = (double *)R_alloc((size_t)k, sizeof(double));
  int *psi = (int *)R_alloc((size_t)(nr * k), sizeof(int));

  for (int j = 0; j < k; ++j) {
    const double ip = init_prob[j] < eps_prob ? eps_prob : init_prob[j];
    const double emit = ISNA(MAT(log_lik, 0, j, nr)) ? 0.0 : MAT(log_lik, 0, j, nr);
    delta_prev[j] = log(ip) + emit;
    MAT(psi, 0, j, nr) = 0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j = 0; j < k; ++j) {
      double best_val = R_NegInf;
      int best_i = 0;
      for (int i = 0; i < k; ++i) {
        const double p_ji = ARR3(P_arr, j, i, t, k);
        const double lp = log(p_ji < eps_prob ? eps_prob : p_ji);
        const double cand = delta_prev[i] + lp;
        if (cand > best_val) {
          best_val = cand;
          best_i = i;
        }
      }
      const double emit = ISNA(MAT(log_lik, t, j, nr)) ? 0.0 : MAT(log_lik, t, j, nr);
      delta_curr[j] = best_val + emit;
      MAT(psi, t, j, nr) = best_i;
    }
    for (int j = 0; j < k; ++j) {
      delta_prev[j] = delta_curr[j];
    }
  }

  SEXP path_sexp = PROTECT(allocVector(INTSXP, nr));
  int *path = INTEGER(path_sexp);

  int best_last = 0;
  double best_val = delta_prev[0];
  for (int j = 1; j < k; ++j) {
    if (delta_prev[j] > best_val) {
      best_val = delta_prev[j];
      best_last = j;
    }
  }
  path[nr - 1] = best_last + 1;
  for (int t = nr - 2; t >= 0; --t) {
    const int prev_s = MAT(psi, t + 1, path[t + 1] - 1, nr);
    path[t] = prev_s + 1;
  }

  UNPROTECT(1);
  return path_sexp;
}

/*
 * Fast univariate log-density evaluation across k regimes for Normal (0), Student-t (1),
 * GED (2), and their Fernandez-Steel skewed counterparts (when skew[j] != 1.0).
 * Handles NA entries in dep by emitting NA_REAL so the Hamilton filter skips the observation update.
 */
SEXP univariate_log_densities_c(SEXP dep_sexp, SEXP cond_mean_sexp,
                                SEXP sigma_sexp, SEXP dist_param_sexp,
                                SEXP dist_code_sexp, SEXP skew_sexp) {
  const int nr = nrows(cond_mean_sexp);
  const int k = ncols(cond_mean_sexp);
  const double *dep = REAL(dep_sexp);
  const double *cm = REAL(cond_mean_sexp);
  const double *sigma = REAL(sigma_sexp);
  const double *dparam = REAL(dist_param_sexp);
  const double *skew = REAL(skew_sexp);
  const int dcode = asInteger(dist_code_sexp);

  SEXP ll_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *ll = REAL(ll_sexp);
  const double log_sqrt_2pi = 0.5 * log(2.0 * M_PI);
  const double log2_val = log(2.0);

  for (int j = 0; j < k; ++j) {
    const double sig = sigma[j];
    const double log_sig = log(sig);
    const double xi = skew[j];
    const int is_skew = (xi != 1.0);
    const double log_skew_norm = is_skew ? log(2.0 / (xi + 1.0 / xi)) : 0.0;
    const double inv_xi = is_skew ? (1.0 / xi) : 1.0;

    if (dcode == 0) {
      const double c0 = -log_sqrt_2pi - log_sig + log_skew_norm;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = c0 - 0.5 * z * z;
        }
      }
    } else if (dcode == 1) {
      const double df_j = dparam[j];
      const double c1 = -log_sig + log_skew_norm;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = dt(z, df_j, 1) + c1;
        }
      }
    } else {
      const double K_j = dparam[j];
      const double inv_K = 1.0 / K_j;
      const double c_ged = -(K_j + 1.0) * log2_val - log_sig - lgammafn(K_j + 1.0) + log_skew_norm;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = c_ged - 0.5 * pow(fabs(z), inv_K);
        }
      }
    }
  }

  UNPROTECT(1);
  return ll_sexp;
}

static const R_CallMethodDef CallEntries[] = {
  {"_fMarkovSwitching_hamilton_filter_c",        (DL_FUNC) &hamilton_filter_c,        3},
  {"_fMarkovSwitching_hamilton_filter_tvtp_c",   (DL_FUNC) &hamilton_filter_tvtp_c,   3},
  {"_fMarkovSwitching_kim_smoother_c",           (DL_FUNC) &kim_smoother_c,           3},
  {"_fMarkovSwitching_kim_smoother_tvtp_c",      (DL_FUNC) &kim_smoother_tvtp_c,      3},
  {"_fMarkovSwitching_kim_joint_sum_c",          (DL_FUNC) &kim_joint_sum_c,          4},
  {"_fMarkovSwitching_simulate_states_c",        (DL_FUNC) &simulate_states_c,        4},
  {"_fMarkovSwitching_mvn_log_density_c",        (DL_FUNC) &mvn_log_density_c,        2},
  {"_fMarkovSwitching_mvt_log_density_c",        (DL_FUNC) &mvt_log_density_c,        3},
  {"_fMarkovSwitching_viterbi_c",                (DL_FUNC) &viterbi_c,                3},
  {"_fMarkovSwitching_viterbi_tvtp_c",           (DL_FUNC) &viterbi_tvtp_c,           3},
  {"_fMarkovSwitching_univariate_log_densities_c", (DL_FUNC) &univariate_log_densities_c, 6},
  {NULL, NULL, 0}
};

void attribute_visible R_init_fMarkovSwitching(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
