# Legacy Likelihood Function for Markov Switching Regression

Backward-compatible wrapper around
[`ms_loglik()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_loglik.md).
Supports both direct argument passing and the legacy `.GlobalEnv` lookup
used by `fMarkovSwitching` 1.0.

## Usage

``` r
MS_Regress_Lik(param, dep, indep_S, indep_nS, k, S, distIn, typeCall)
```

## Arguments

- param:

  Numeric vector of raw model parameters.

- dep:

  Optional dependent variable vector/matrix (falls back to
  `.GlobalEnv`).

- indep_S:

  Optional switching explanatory matrix (falls back to `.GlobalEnv`).

- indep_nS:

  Optional non-switching explanatory matrix (falls back to
  `.GlobalEnv`).

- k:

  Optional integer number of regimes (falls back to `.GlobalEnv`).

- S:

  Optional switching indicator vector (falls back to `.GlobalEnv`).

- distIn:

  Optional distribution `"Normal"`, `"t"`, or `"GED"` (falls back to
  `.GlobalEnv`).

- typeCall:

  Optional `"optim"` or `"filtering"` (falls back to `.GlobalEnv`).

## Value

A numeric scalar (when `typeCall = "optim"`) or a list of filtered
outputs (when `typeCall = "filtering"`).
