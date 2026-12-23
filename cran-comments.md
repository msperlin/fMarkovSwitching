## Resubmission / Revival of Archived Package

This is a major rewrite (v2.1.0) and resubmission of the previously archived
CRAN package `fMarkovSwitching` (v1.0). The package has been modernized with:

- Removal of the defunct `Rdonlp2` dependency in favor of unconstrained
  reparameterization (`stats::optim` / `stats::nlminb`) and Baum-Welch EM.
- C-accelerated Hamilton filter, Kim smoother, Viterbi decoder, and density
  evaluation (`src/hamilton_filter.c`) with zero external C/C++ dependencies.
- S7 classes, formula and matrix interfaces, multivariate/MS-VAR support,
  TVTP, diagnostics, forecasting, and a comprehensive `testthat` suite.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Marcelo Perlin <marceloperlin@gmail.com>'
  New submission

  Expected note for a resubmission of a previously archived package.

## Test environments

* local Linux (x86_64-pc-linux-gnu), R 4.6.2
* GitHub Actions (ubuntu-latest): R-devel, R-release, R-oldrel-1
* GitHub Actions (macos-latest): R-release
* GitHub Actions (windows-latest): R-release

## Downstream dependencies

There are currently no reverse dependencies for this package.
