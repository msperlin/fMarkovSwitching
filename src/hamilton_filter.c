#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <math.h>
#include <stdlib.h>

/* Column-major index for an nrow x ncol R matrix */
#define MAT(x, r, c, nrow) ((x)[(r) + (c) * (nrow)])

SEXP hamilton_filter_c(SEXP log_lik_sexp, SEXP P_sexp) {
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  const double init_p = 1.0 / (double)k;
  log_ft_vec[0] = 0.0;
  for (int j = 0; j < k; ++j) {
    MAT(filt, 0, j, nr) = init_p;
    MAT(pred, 0, j, nr) = init_p;
  }

  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 1; t < nr; ++t) {
    double max_lw = R_NegInf;

    for (int j = 0; j < k; ++j) {
      double p_pred = 0.0;
      for (int i = 0; i < k; ++i) {
        p_pred += MAT(P, j, i, k) * MAT(filt, t - 1, i, nr);
      }
      if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, j, nr) = p_pred;
      lw[j] = log(p_pred) + MAT(log_lik, t, j, nr);
      if (lw[j] > max_lw) {
        max_lw = lw[j];
      }
    }

    if (!R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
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

SEXP simulate_states_c(SEXP nr_sexp, SEXP P_sexp, SEXP u_sexp) {
  const int nr = asInteger(nr_sexp);
  const int k = nrows(P_sexp);
  const double *P = REAL(P_sexp);
  const double *u = REAL(u_sexp);

  SEXP states_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *states = REAL(states_sexp);

  for (int idx = 0; idx < nr * k; ++idx) {
    states[idx] = 0.0;
  }

  int cur = 0;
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

static const R_CallMethodDef CallEntries[] = {
  {"_fMarkovSwitching_hamilton_filter_c", (DL_FUNC) &hamilton_filter_c, 2},
  {"_fMarkovSwitching_kim_smoother_c",    (DL_FUNC) &kim_smoother_c,    3},
  {"_fMarkovSwitching_simulate_states_c", (DL_FUNC) &simulate_states_c, 3},
  {NULL, NULL, 0}
};

void attribute_visible R_init_fMarkovSwitching(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
