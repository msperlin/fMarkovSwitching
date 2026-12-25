# Simulate a Markov Switching Regression Process

Simulates a univariate or multivariate Markov switching regression time
series with `k` regimes. Accepts either a parameter list (plain numeric
vectors are automatically coerced to matrices) or a fitted
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
/
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
object. Multivariate simulation is automatically selected when `coeff$S`
is a list of per-equation switching vectors, `coeff$covMat` is supplied,
or `coeff` is an
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md).

## Usage

``` r
ms_simulate(nr, coeff, k = 2L, dist = "Normal", init_prob = "ergodic")
```

## Arguments

- nr:

  Positive integer number of observations to simulate.

- coeff:

  Either a fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  /
  [MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
  object, or a named list of true model parameters. For univariate
  models:

  - `P`: `k x k` column-stochastic transition probability matrix

  - `S`: indicator vector (`1` = switching, `0` = non-switching)

  - `nS_param` (or `indep_nS`): `n_nS x 1` matrix or length-`n_nS`
    vector of non-switching coefficients (optional when all variables
    switch)

  - `S_param` (or `indep_S`): `n_S x k` matrix (or length-`k` vector
    when `n_S == 1`) of switching coefficients

  - `sigma`: `1 x k` matrix or length-`k` vector of regime scale
    parameters

  - `v`: `1 x k` matrix or vector of degrees of freedom (`dist = "t"` /
    `"st"`)

  - `K`: `1 x k` matrix or vector of GED shape parameters
    (`dist = "GED"` / `"sGED"`)

  - `skew`: `1 x k` matrix or vector of skewness parameters (skewed
    distributions)

  For multivariate models (`nEq >= 2` equations):

  - `P`: `k x k` column-stochastic transition probability matrix

  - `S`: list of `nEq` indicator vectors

  - `nS_param` (or `indep_nS`): list of `nEq` non-switching coefficient
    matrices

  - `S_param` (or `indep_S`): list of `nEq` switching coefficient
    matrices (`n_S_eq x k`)

  - `covMat`: list of `k` positive-definite `nEq x nEq` covariance
    matrices

- k:

  Integer number of regimes (`>= 2`). Automatically inferred when
  `coeff` is a fitted model object.

- dist:

  Error distribution for univariate simulation: `"Normal"`, `"t"`,
  `"GED"`, `"sNormal"`, `"st"`, or `"sGED"`. Automatically inferred when
  `coeff` is a fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).

- init_prob:

  Initial state distribution: `"ergodic"` (default, stationary
  distribution of `P`), `"uniform"`, `"first"` (always start in regime
  1), or a numeric probability vector of length `k`.

## Value

An S7 object of class `MS_Simul` (univariate) or `MS_MV_Simul`
(multivariate).

## Examples

``` r
set.seed(123)
P <- matrix(c(0.85, 0.15, 0.10, 0.90), nrow = 2, ncol = 2)
coeff <- list(
  P = P,
  S = c(1, 0, 0),
  nS_param = c(0.5, -0.2),
  S_param = c(0.2, -0.3),
  sigma = c(0.05, 0.01)
)
sim <- ms_simulate(nr = 200, coeff = coeff, k = 2, dist = "Normal")
print(sim)
#> 
#> ── Simulated Markov Switching Process (<MS_Simul>) ─────────────────────────────
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Predictors: 3 total (1 switching, 2 non-switching)
#> 
#> ── True Non-Switching Parameters ──
#> 
#> • Column 2: 0.5000
#> • Column 3: -0.2000
#> 
#> ── True Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0500
#> Regime 2
#> • Sigma: 0.0100
#> Column 1
#> • Regime 1: 0.2000
#> • Regime 2: -0.3000
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1    0.85     0.1
#> To R2    0.15     0.9
```
