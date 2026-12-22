# Simulate a Multivariate Markov Switching Process

Simulates an `nEq`-equation Markov switching regression system with
Multivariate Normal innovations.

## Usage

``` r
ms_simulate_mv(nr, coeff, k = 2L, init_prob = "ergodic")
```

## Arguments

- nr:

  Positive integer number of observations.

- coeff:

  Named list containing `P` (`k x k`), `S` (list of `nEq` `0`/`1`
  vectors), `nS_param` (list of `nEq` matrices), `S_param` (list of
  `nEq` matrices with `k` columns), and `covMat` (list of `k` symmetric
  positive-definite `nEq x nEq` covariance matrices).

- k:

  Integer number of regimes (`>= 2`).

- init_prob:

  Initial state distribution: `"ergodic"` (default), `"uniform"`,
  `"first"`, or numeric probability vector of length `k`.

## Value

An S7 object of class
[MS_MV_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Simul.md).
