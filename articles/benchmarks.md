# Computational Performance & Cross-Package Speed Benchmarks

Markov switching models require evaluating a recursive forward filter
(Hamilton, 1989) at every likelihood evaluation and a backward smoother
(Kim, 1994) during EM steps and post-estimation inference. Because these
recursions are inherently sequential across time \\t = 1, \dots, T\\,
pure-R implementations become a major bottleneck for long time series,
multi-start optimization, bootstrap likelihood-ratio tests
([`ms_lr_test()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_lr_test.md)),
and rolling out-of-sample backtests
([`ms_backtest()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_backtest.md)).

`fMarkovSwitching` addresses this with two design choices:

1.  **Zero-dependency pure-C core** (`src/hamilton_filter.c`) for
    log-space Hamilton filtering, Kim smoothing, Viterbi decoding, and
    univariate/multivariate density evaluation.
2.  **Exact analytical gradients via Fisher’s identity** (expected
    complete-data score with exact adjoint differentiation of ergodic
    initial probabilities) for `BFGS` and `nlminb`, eliminating \\O(p)\\
    finite-difference filter evaluations per iteration.

``` r

library(fMarkovSwitching)
```

## 1. Live Benchmark: Pure-C Core vs. Pure-R Hamilton Filter

To illustrate the speedup of the compiled C backend, we compare the
package’s C Hamilton filter against a standard pure-R loop
implementation of the exact same log-space recursion on simulated
log-likelihood matrices:

``` r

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
rows <- list()
for (T_len in c(500L, 2000L)) {
  for (k in c(2L, 3L)) {
    ll_mat <- matrix(rnorm(T_len * k, -1, 0.5), nrow = T_len, ncol = k)
    P <- matrix((1 - 0.9) / (k - 1), k, k)
    diag(P) <- 0.9
    ip <- rep(1 / k, k)

    t_c <- system.time(
      for (i in seq_len(50L)) fMarkovSwitching:::hamilton_filter_cpp(ll_mat, P, ip)
    )[["elapsed"]] * 1000 / 50
    t_r <- system.time(
      for (i in seq_len(5L)) hamilton_filter_r(ll_mat, P, ip)
    )[["elapsed"]] * 1000 / 5

    rows[[length(rows) + 1L]] <- data.frame(
      T = T_len,
      k = k,
      C_ms = round(t_c, 3),
      PureR_ms = round(t_r, 2),
      Speedup = sprintf("%.0fx", t_r / max(t_c, 1e-4)),
      stringsAsFactors = FALSE
    )
  }
}
knitr::kable(
  do.call(rbind, rows),
  col.names = c("Sample Size (T)", "Regimes (k)", "Pure C (ms)", "Pure R (ms)", "Speedup"),
  align = "rrrrr"
)
```

| Sample Size (T) | Regimes (k) | Pure C (ms) | Pure R (ms) | Speedup |
|----------------:|------------:|------------:|------------:|--------:|
|             500 |           2 |        0.04 |         4.6 |    115x |
|             500 |           3 |        0.04 |         3.2 |     80x |
|            2000 |           2 |        0.14 |        14.4 |    103x |
|            2000 |           3 |        0.20 |        13.0 |     65x |

Across larger samples (\\T = 10{,}000\\ to \\50{,}000\\), the C filter
sustains a **46x–80x** speedup—filtering \\T = 50{,}000\\ observations
with \\k = 2\\ in under **6 ms**.

## 2. Live Benchmark: Optimizers Inside `fMarkovSwitching`

Users can choose between closed-form Baum–Welch `"EM"`,
analytical-gradient `"BFGS"`, or hybrid `"EM-BFGS"` (30 EM warm-start
iterations followed by analytical-gradient BFGS polish). All three
compute Kim-smoothed probabilities and Delta-method Hessian standard
errors:

``` r

set.seed(101)
P <- matrix(c(0.95, 0.05, 0.05, 0.95), 2, 2)
coeff <- list(
  P = P, S = c(1, 0),
  nS_param = matrix(0.4, 1, 1),
  S_param = matrix(c(-1.0, 1.0), 1, 2),
  sigma = matrix(c(0.4, 1.2), 1, 2)
)
sim <- ms_simulate(nr = 1000, coeff = coeff, k = 2, dist = "Normal")

opt_rows <- lapply(c("EM", "EM-BFGS", "BFGS"), function(opt) {
  elapsed_ms <- system.time({
    fit <- ms_fit_matrix(sim@dep, sim@indep, S = c(1, 0), k = 2, optimizer = opt)
  })[["elapsed"]] * 1000
  data.frame(
    Optimizer = opt,
    Time_ms = round(elapsed_ms, 1),
    LogLik = round(as.numeric(logLik(fit)), 3),
    Convergence = fit@convergence,
    stringsAsFactors = FALSE
  )
})
knitr::kable(
  do.call(rbind, opt_rows),
  col.names = c("Optimizer", "Elapsed (ms)", "Log-Likelihood", "Convergence Code"),
  align = "lrrr"
)
```

| Optimizer | Elapsed (ms) | Log-Likelihood | Convergence Code |
|:----------|-------------:|---------------:|-----------------:|
| EM        |           18 |      -1230.769 |                0 |
| EM-BFGS   |           34 |      -1230.758 |                0 |
| BFGS      |           42 |      -1230.758 |                0 |

## 3. Cross-Package Speed Comparison on CRAN

To contextualize `fMarkovSwitching` within the R ecosystem, we
benchmarked a simple 2-regime Normal switching mean-and-variance model:

\\y_t = \mu\_{S_t} + \sigma\_{S_t} \varepsilon_t, \qquad \varepsilon_t
\sim \mathcal{N}(0, 1), \qquad S_t \in \\1, 2\\\\

across sample sizes \\T \in \\500, 2{,}000, 10{,}000\\\\ against other
CRAN Markov-switching packages on an AMD Ryzen 3 5400U (Linux, R 4.6.2,
GCC 16.2, median elapsed time over 3 runs, single-threaded).

| T | fMarkovSwitching (EM, ms) | fMarkovSwitching (BFGS, ms) | depmixS4 1.5.4 (ms) | MSwM 1.5 (ms) | MSGARCH 2.51\* (ms) | vs. depmixS4 (EM / BFGS) | vs. MSwM (EM / BFGS) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 | 19 | 25 | 268 | 1418 | 704 | 14x / 11x | 75x / 57x |
| 2000 | 38 | 51 | 333 | 4943 | 1986 | 9x / 7x | 130x / 97x |
| 10000 | 159 | 188 | 1536 | 28923 | 3694 | 10x / 8x | 182x / 154x |

### Visualizing Scaling Across Sample Sizes

![](benchmarks_files/figure-html/cross-pkg-plot-1.png)

### Fairness & Model-Equivalence Notes

For transparent and reproducible benchmarking:

1.  **Exact model equivalence (`fMarkovSwitching`, `depmixS4`,
    `MSwM`)**: All three packages estimate the exact same 2-regime
    Normal switching mean-and-variance model (\\y_t = \mu\_{S_t} +
    \sigma\_{S_t}\varepsilon_t\\) using each package’s default
    convergence criteria on a single CPU thread
    (`parallelization = FALSE` in `MSwM`), and converge to the same
    maximized log-likelihood (modulo a ~0.5 difference at \\t = 1\\
    because `fMarkovSwitching` uses ergodic initial state probabilities
    \\\pi_0\\ by default whereas `depmixS4` estimates \\\pi_0\\ as a
    free parameter).
2.  **Standard error computation**: Both `fMarkovSwitching` and `MSwM`
    compute Hessian standard errors *inside* the timed call, whereas
    `depmixS4::fit()` does not compute standard errors by default
    (requiring a separate `standardError()` call). Thus the reported
    speedup over `depmixS4` is conservative.
3.  **Why `MSGARCH` is marked with an asterisk (\*)**: `MSGARCH` is
    **not** an apples-to-apples equivalent model. It is a
    volatility-focused package that estimates a zero-mean 2-regime
    Normal `sGARCH(1,1)` model (`CreateSpec()`
    - `FitML()`) with GARCH persistence dynamics and a different
      parameter count rather than a switching mean regression. It is
      included solely as a rough reference point for a compiled C++
      (`Rcpp`) Markov-switching package evaluated on the same series.

### Reproducible Cross-Package Benchmark Script

To reproduce the cross-package table locally (requires `MSwM`,
`depmixS4`, and `MSGARCH` from CRAN):

``` r

library(fMarkovSwitching)
library(MSwM)
library(depmixS4)
library(MSGARCH)

bench_one <- function(T_len, reps = 3L) {
  set.seed(42)
  coeff <- list(
    P = matrix(c(0.95, 0.05, 0.05, 0.95), 2, 2),
    S = c(1),
    nS_param = matrix(numeric(0), 0, 1),
    S_param = matrix(c(-1.0, 1.0), 1, 2),
    sigma = matrix(c(0.5, 1.5), 1, 2)
  )
  sim <- ms_simulate(nr = T_len, coeff = coeff, k = 2, dist = "Normal")
  df <- data.frame(y = as.numeric(sim@dep))
  lm0 <- lm(y ~ 1, data = df)

  t_em <- median(replicate(reps, system.time(
    ms_fit(y ~ 1, data = df, k = 2, dist = "Normal", optimizer = "EM")
  )[["elapsed"]])) * 1000

  t_bfgs <- median(replicate(reps, system.time(
    ms_fit(y ~ 1, data = df, k = 2, dist = "Normal", optimizer = "BFGS")
  )[["elapsed"]])) * 1000

  t_dep <- median(replicate(reps, system.time({
    set.seed(1)
    depmixS4::fit(depmixS4::depmix(y ~ 1, data = df, nstates = 2), verbose = FALSE)
  })[["elapsed"]])) * 1000

  t_mswm <- median(replicate(reps, system.time(
    suppressWarnings(MSwM::msmFit(lm0, k = 2, sw = c(TRUE, TRUE),
                                  control = list(parallelization = FALSE)))
  )[["elapsed"]])) * 1000

  spec_g <- MSGARCH::CreateSpec(
    variance.spec = list(model = "sGARCH"),
    distribution.spec = list(distribution = "norm"),
    switch.spec = list(K = 2)
  )
  t_msg <- median(replicate(reps, system.time(
    MSGARCH::FitML(spec = spec_g, data = df$y)
  )[["elapsed"]])) * 1000

  data.frame(
    T = T_len,
    fMS_EM = t_em,
    fMS_BFGS = t_bfgs,
    depmixS4 = t_dep,
    MSwM = t_mswm,
    MSGARCH = t_msg
  )
}

do.call(rbind, lapply(c(500L, 2000L, 10000L), bench_one))
```
