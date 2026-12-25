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

*Note: All benchmark timings below were pre-computed on an AMD Ryzen 3
5400U (x86_64 Linux, R 4.6.2, GCC 16.2, `markovswitch` 0.5.0, `depmixS4`
1.5-4, `MSwM` 1.5, `MSGARCH` 2.51, `mhsmm` 0.5.0, single-threaded) and
stored directly in the vignette so that CRAN builds remain fast and
deterministic. The complete reproducible runner script—which also prints
full hardware and
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html)
metadata—lives at `tools/benchmarks.R` in the package source repository
(`Rscript tools/benchmarks.R`).*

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
|             500 |           2 |        0.04 |        4.50 |    113x |
|             500 |           3 |        0.05 |        3.70 |     82x |
|            2000 |           2 |        0.15 |       14.50 |     97x |
|            2000 |           3 |        0.20 |       14.80 |     74x |
|           10000 |           2 |        0.70 |       73.00 |    104x |
|           10000 |           3 |        0.95 |       74.67 |     79x |
|           50000 |           2 |        3.95 |      368.00 |     93x |
|           50000 |           3 |        5.20 |      368.00 |     71x |

The C filter sustains a **71x–113x** speedup across all sample sizes,
filtering \\T = 50{,}000\\ observations with \\k = 2\\ in **3.95 ms**.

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
|             500 |           2 |      22 |           24 |                      23 |
|             500 |           3 |      35 |           73 |                      41 |
|            2000 |           2 |      29 |           47 |                      44 |
|            2000 |           3 |      64 |          113 |                     107 |
|           10000 |           2 |     137 |          174 |                     183 |
|           10000 |           3 |     282 |          461 |                     397 |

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
| 2 | 500 | 14 | 19 | 468 | 1418 | 410 | 33x / 25x | 101x / 75x |
| 2 | 2000 | 49 | 38 | 689 | 4939 | 1068 | 14x / 18x | 101x / 130x |
| 2 | 10000 | 73 | 223 | 4570 | — | 6441 | 63x / 20x | — |
| 3 | 500 | 26 | 62 | 526 | 1856 | 1880 | 20x / 8x | 71x / 30x |
| 3 | 2000 | 42 | 109 | 1301 | 6782 | 4263 | 31x / 12x | 161x / 62x |
| 3 | 10000 | 184 | 361 | 5934 | 37616 | 15386 | 32x / 16x | 204x / 104x |
| 4 | 500 | 54 | 74 | 705 | 2811 | — | 13x / 10x | 52x / 38x |
| 4 | 2000 | 140 | 191 | 1699 | 10483 | — | 12x / 9x | 75x / 55x |
| 4 | 10000 | 500 | 1254 | 8238 | 54429 | 40967 | 16x / 7x | 109x / 43x |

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

## 4. Multivariate MS Cross-Package Speed Comparison

To benchmark multivariate regime-switching estimation, we fit a
\\p\\-equation, \\k\\-regime Multivariate Normal Markov switching model:

\\\mathbf{y}\_t = \boldsymbol{\mu}\_{S_t} + \boldsymbol{\varepsilon}\_t,
\qquad \boldsymbol{\varepsilon}\_t \sim \mathcal{N}(\mathbf{0},
\boldsymbol{\Sigma}\_{S_t}), \qquad S_t \in \\1, \dots, k\\\\

across \\p \in \\2, 3\\\\ equations, \\k \in \\2, 3\\\\ regimes, and \\T
\in \\500, 2{,}000, 10{,}000\\\\ observations. We compare:

- **Diagonal covariance** (`diag_cov = TRUE`): `markovswitch` (`EM` and
  analytical-gradient `BFGS`) vs. `depmixS4` (`depmix()` with
  independent Gaussian responses).
- **Full covariance** (`diag_cov = FALSE`): `markovswitch` (`EM` and
  analytical-gradient `BFGS`) vs. `mhsmm`
  (`hmmfit(..., mstep = mstep.mvnorm)`).

| p | k | T | markovswitch EM (diag, ms) | markovswitch BFGS (diag, ms) | depmixS4 1.5-4 (diag, ms) | EM vs. depmixS4 | markovswitch EM (full, ms) | markovswitch BFGS (full, ms) | mhsmm 0.5.0\* (full, ms) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 500 | 18 | 54 | 31 | 1.7x | 22 | 70 | 7 |
| 2 | 2 | 2000 | 28 | 112 | 93 | 3.3x | 33 | 136 | 144 |
| 2 | 2 | 10000 | 87 | 378 | 429 | 4.9x | 98 | 473 | 86 |
| 2 | 3 | 500 | 40 | 486 | 100 | 2.5x | 47 | 135 | 20 |
| 2 | 3 | 2000 | 61 | 165 | 305 | 5.0x | 74 | 193 | 51 |
| 2 | 3 | 10000 | 238 | 619 | 1731 | 7.3x | 240 | 976 | 271 |
| 3 | 2 | 500 | 26 | 85 | 34 | 1.3x | 35 | 85 | 7 |
| 3 | 2 | 2000 | 41 | 183 | 91 | 2.2x | 55 | 163 | 18 |
| 3 | 2 | 10000 | 134 | 593 | 446 | 3.3x | 188 | 599 | 76 |
| 3 | 3 | 500 | 64 | 128 | 119 | 1.9x | 74 | 176 | 58 |
| 3 | 3 | 2000 | 100 | 265 | 245 | 2.5x | 130 | 346 | 67 |
| 3 | 3 | 10000 | 359 | 924 | 1486 | 4.1x | 438 | 1627 | 239 |

*Multivariate fairness note:* `markovswitch` performs automatic
initialization and computes Delta-method Hessian standard errors inside
the timed call, whereas neither `depmixS4::fit()` nor `mhsmm::hmmfit()`
computes standard errors by default. `mhsmm` (\*) is an intercept-only
HMM (no covariates, MS-VAR lags, TVTP, or Multivariate Student-*t*)
timed with pre-computed `kmeans` starting values.

### Hardware, `sessionInfo()` & Reproducible Benchmark Script

All timings in this vignette were recorded on:

- **CPU**: AMD Ryzen 3 5400U (single-threaded execution)
- **OS / Toolchain**: x86_64 Linux, R 4.6.2, GCC 16.2
- **Packages**: `markovswitch` 0.5.0, `depmixS4` 1.5-4, `MSwM` 1.5,
  `MSGARCH` 2.51, `mhsmm` 0.5.0

To reproduce all three benchmark tables—along with your local hardware
and [`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html)
metadata—run the standalone script shipped in the source repository
(`tools/benchmarks.R`, excluded from CRAN tarballs via `.Rbuildignore`):

``` bash
Rscript tools/benchmarks.R
```
