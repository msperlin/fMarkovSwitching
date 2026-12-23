# Computational Performance & Cross-Package Speed Benchmarks

Markov switching models require evaluating a recursive forward filter
(Hamilton, 1989) at every likelihood evaluation and a backward smoother
(Kim, 1994) during EM steps and post-estimation inference. Because these
recursions are inherently sequential across time \\t = 1, \dots, T\\,
pure-R implementations become a major bottleneck for long time series,
multi-start optimization, bootstrap likelihood-ratio tests
([`ms_lr_test()`](https://msperlin.github.io/markovswitch/reference/ms_lr_test.md)),
and rolling out-of-sample backtests
([`ms_backtest()`](https://msperlin.github.io/markovswitch/reference/ms_backtest.md)).

`markovswitch` addresses this with two design choices:

1.  **Zero-dependency pure-C core** (`src/hamilton_filter.c`) for
    log-space Hamilton filtering, Kim smoothing, Viterbi decoding, and
    univariate/multivariate density evaluation.
2.  **Exact analytical gradients via Fisher’s identity** (expected
    complete-data score with exact adjoint differentiation of ergodic
    initial probabilities) for `BFGS` and `nlminb`, eliminating \\O(p)\\
    finite-difference filter evaluations per iteration.

*Note: All benchmark timings below are pre-computed on an AMD Ryzen 3
5400U (Linux, R 4.6.2, GCC 16.2) and stored directly in the vignette so
that CRAN builds remain fast and deterministic. Every code chunk is
self-contained and can be executed locally to reproduce the results on
your own hardware.*

## 1. Pure-C Core vs. Pure-R Hamilton Filter

To illustrate the speedup of the compiled C backend, we compare the
package’s C Hamilton filter against a standard pure-R loop
implementation of the exact same log-space recursion on simulated
log-likelihood matrices across \\T \in \\500, 2{,}000, 10{,}000,
50{,}000\\\\ and \\k \in \\2, 3\\\\:

``` r

library(markovswitch)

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

    rows[[length(rows) + 1L]] <- data.frame(
      T = T_len, k = k,
      C_ms = round(t_c, 3), PureR_ms = round(t_r, 2),
      Speedup = sprintf("%.0fx", t_r / t_c)
    )
  }
}
do.call(rbind, rows)
```

| Sample Size (T) | Regimes (k) | Pure C (ms) | Pure R (ms) | Speedup |
|----------------:|------------:|------------:|------------:|--------:|
|             500 |           2 |        0.06 |        4.80 |     80x |
|             500 |           3 |        0.09 |        4.30 |     48x |
|            2000 |           2 |        0.24 |       17.50 |     74x |
|            2000 |           3 |        0.36 |       16.90 |     47x |
|           10000 |           2 |        1.25 |       75.67 |     61x |
|           10000 |           3 |        1.65 |       76.33 |     46x |
|           50000 |           2 |        5.75 |      379.00 |     66x |
|           50000 |           3 |        8.20 |      381.00 |     46x |

The C filter sustains a **46x–80x** speedup across all sample sizes,
filtering \\T = 50{,}000\\ observations with \\k = 2\\ in **5.75 ms**.

## 2. Optimizers Inside `markovswitch`

Users can choose between closed-form Baum–Welch `"EM"`,
analytical-gradient `"BFGS"`, or hybrid `"EM-BFGS"` (30 EM warm-start
iterations followed by analytical-gradient BFGS polish). All three
compute Kim-smoothed probabilities and Delta-method Hessian standard
errors:

``` r

set.seed(101)
for (T_len in c(500L, 2000L, 10000L)) {
  for (k in c(2L, 3L)) {
    P <- matrix((1 - 0.92) / (k - 1), k, k); diag(P) <- 0.92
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
```

| Sample Size (T) | Regimes (k) | EM (ms) | EM-BFGS (ms) | BFGS analytic grad (ms) |
|----------------:|------------:|--------:|-------------:|------------------------:|
|             500 |           2 |      15 |           34 |                      41 |
|             500 |           3 |      32 |           68 |                      63 |
|            2000 |           2 |      23 |           53 |                      81 |
|            2000 |           3 |      56 |          109 |                     156 |
|           10000 |           2 |      79 |          201 |                     200 |
|           10000 |           3 |     182 |          401 |                     737 |

## 3. Cross-Package Speed Comparison on CRAN

To contextualize `markovswitch` within the R ecosystem, we benchmarked a
simple \\k\\-regime Normal switching mean-and-variance model:

\\y_t = \mu\_{S_t} + \sigma\_{S_t} \varepsilon_t, \qquad \varepsilon_t
\sim \mathcal{N}(0, 1), \qquad S_t \in \\1, \dots, k\\\\

across regimes \\k \in \\2, 3, 4\\\\ and sample sizes \\T \in \\500,
2{,}000, 10{,}000\\\\ against other CRAN Markov-switching packages on an
AMD Ryzen 3 5400U (Linux, R 4.6.2, GCC 16.2, median elapsed time over 3
runs, single-threaded; single run for `MSwM`/`MSGARCH` at \\T =
10{,}000, k \ge 3\\).

| k | T | markovswitch (EM, ms) | markovswitch (BFGS, ms) | depmixS4 1.5.4 (ms) | MSwM 1.5 (ms) | MSGARCH 2.51\* (ms) | vs. depmixS4 (EM / BFGS) | vs. MSwM (EM / BFGS) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 500 | 19 | 25 | 268 | 1418 | 704 | 14x / 11x | 75x / 57x |
| 2 | 2000 | 38 | 51 | 333 | 4943 | 1986 | 9x / 7x | 130x / 97x |
| 2 | 10000 | 159 | 188 | 1536 | 28923 | 3694 | 10x / 8x | 182x / 154x |
| 3 | 500 | 41 | 84 | 909 | 1959 | 1935 | 22x / 11x | 48x / 23x |
| 3 | 2000 | 64 | 152 | 1670 | 6833 | 4353 | 26x / 11x | 107x / 45x |
| 3 | 10000 | 289 | 509 | 6832 | 36122 | 15279 | 24x / 13x | 125x / 71x |
| 4 | 500 | 92 | 106 | 717 | 2811 | — | 8x / 7x | 31x / 27x |
| 4 | 2000 | 269 | 290 | 1737 | 10587 | — | 6x / 6x | 39x / 37x |
| 4 | 10000 | 953 | 1774 | 8782 | 52788 | 40231 | 9x / 5x | 55x / 30x |

### Visualizing Scaling Across Regimes and Sample Sizes

![](benchmarks_files/figure-html/cross-pkg-plot-1.png)

### Fairness & Model-Equivalence Notes

For transparent and reproducible benchmarking:

1.  **Exact model equivalence (`markovswitch`, `depmixS4`, `MSwM`)**:
    All three packages estimate the exact same \\k\\-regime Normal
    switching mean-and-variance model (\\y_t = \mu\_{S_t} +
    \sigma\_{S_t}\varepsilon_t\\) using each package’s default
    convergence criteria on a single CPU thread
    (`parallelization = FALSE` in `MSwM`), and converge to the same
    maximized log-likelihood (modulo a ~0.5 difference at \\t = 1\\
    because `markovswitch` uses ergodic initial state probabilities
    \\\pi_0\\ by default whereas `depmixS4` estimates \\\pi_0\\ as a
    free parameter).
2.  **Standard error computation**: Both `markovswitch` and `MSwM`
    compute Hessian standard errors *inside* the timed call, whereas
    `depmixS4::fit()` does not compute standard errors by default
    (requiring a separate `standardError()` call). Thus the reported
    speedup over `depmixS4` is conservative.
3.  **Why `MSGARCH` is marked with an asterisk (\*)**: `MSGARCH` is
    **not** an apples-to-apples equivalent model. It is a
    volatility-focused package that estimates a zero-mean \\k\\-regime
    Normal `sGARCH(1,1)` model (`CreateSpec()`
    - `FitML()`) with GARCH persistence dynamics and a different
      parameter count rather than a switching mean regression. It is
      included solely as a rough reference point for a compiled C++
      (`Rcpp`) Markov-switching package evaluated on the same series.
      For \\k = 4\\ at \\T = 500\\ and \\T = 2{,}000\\,
      `MSGARCH::FitML()` threw an optimizer convergence error (shown as
      `---` in the table).

### Reproducible Cross-Package Benchmark Script

To reproduce the cross-package table locally (requires `MSwM`,
`depmixS4`, and `MSGARCH` from CRAN):

``` r

library(markovswitch)
library(MSwM)
library(depmixS4)
library(MSGARCH)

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

  t_dep <- median(replicate(reps, system.time({
    set.seed(1)
    depmixS4::fit(depmixS4::depmix(y ~ 1, data = df, nstates = k), verbose = FALSE)
  })[["elapsed"]])) * 1000

  reps_slow <- if (T_len >= 10000L && k >= 3L) 1L else reps
  t_mswm <- median(replicate(reps_slow, system.time(
    suppressWarnings(MSwM::msmFit(lm0, k = k, sw = c(TRUE, TRUE),
                                  control = list(parallelization = FALSE)))
  )[["elapsed"]])) * 1000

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

  data.frame(
    k = k, T = T_len,
    fMS_EM = t_em, fMS_BFGS = t_bfgs,
    depmixS4 = t_dep, MSwM = t_mswm, MSGARCH = t_msg
  )
}

grid <- expand.grid(T_len = c(500L, 2000L, 10000L), k = c(2L, 3L, 4L))
do.call(rbind, Map(bench_one, grid$T_len, grid$k))
```
