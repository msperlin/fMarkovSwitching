## New Submission

This is a new CRAN submission of `markovswitch` (v0.5.0), a complete ground-up
rewrite and successor to the previously archived CRAN package `fMarkovSwitching`
(v1.0). Because the API, class system, and computational core have been
completely redesigned, it is being submitted under the new name `markovswitch`:

- Removal of the defunct `Rdonlp2` dependency in favor of unconstrained
  reparameterization (`stats::optim` / `stats::nlminb`) and Baum-Welch EM.
- C-accelerated Hamilton filter, Kim smoother, Viterbi decoder, and density
  evaluation (`src/hamilton_filter.c`) with zero external C/C++ dependencies.
- S7 classes, formula and matrix interfaces, multivariate/MS-VAR support,
  TVTP, IRFs, backtesting, diagnostics, forecasting, and a comprehensive
  `testthat` suite.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Marcelo Perlin <marceloperlin@gmail.com>'
  New submission

  Expected note for a new CRAN submission.

## Test environments

* local Linux (x86_64-pc-linux-gnu), R 4.6.2 (2026-10-29)
* GitHub Actions (ubuntu-latest): R-devel, R-release, R-oldrel-1
* GitHub Actions (macos-latest): R-release
* GitHub Actions (windows-latest): R-release
* win-builder: R-devel, R-release (TODO: verify prior to CRAN upload)

## Downstream dependencies

There are currently no reverse dependencies for this package.
