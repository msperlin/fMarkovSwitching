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

## Examples

``` r
set.seed(42)
coeff <- list(
  P = matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2),
  S = list(c(1, 0), c(1, 0)),
  nS_param = list(matrix(0.5, 1, 1), matrix(-0.3, 1, 1)),
  S_param = list(matrix(c(-1, 1), 1, 2), matrix(c(1, -1), 1, 2)),
  covMat = list(diag(c(0.25, 0.25)), diag(c(1.0, 1.0)))
)
sim <- ms_simulate_mv(nr = 150, coeff = coeff, k = 2)
sim
#> 
#> ── Simulated Multivariate Markov Switching Process (<MS_MV_Simul>) ─────────────
#> • Observations: 150 | Equations: 2 | Regimes: 2
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1     0.9     0.1
#> To R2     0.1     0.9
```
