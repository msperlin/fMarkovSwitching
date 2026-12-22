# Estimate a Markov Switching Regression Model (Legacy Interface)

Backward-compatible wrapper around
[`ms_fit_matrix()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_matrix.md).

## Usage

``` r
MS_Regress_Fit(dep, indep, S, k = 2, distIn = "Normal")
```

## Arguments

- dep:

  Dependent variable vector or 1-column matrix.

- indep:

  Matrix of explanatory variables.

- S:

  Switching indicator vector (`1` = switching, `0` = non-switching).

- k:

  Integer number of states (`>= 2`).

- distIn:

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

## Value

An S7 object of class
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md).

## Examples

``` r
data(dep)
data(indep)
myModel <- MS_Regress_Fit(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
print(myModel)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 446.6408 | AIC: -877.2817 | BIC: -850.8952
#> 
#> ── Non-Switching Parameters ──
#> 
#> • Column 2: 0.4311 (SE = 0.0616, p = 0.000)
#> • Column 3: 0.0160 (SE = 0.0764, p = 0.834)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0383 (SE = 0.0047, p = 0.000)
#> Regime 2
#> • Sigma: 0.0184 (SE = 0.0018, p = 0.000)
#> consVec (col 1)
#> • Regime 1: -0.0047 (SE = 0.0053, p = 0.377)
#> • Regime 2: 0.0029 (SE = 0.0020, p = 0.154)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8549  0.0742
#> To R2  0.1451  0.9258
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 6.89 periods
#> • Regime 2: 13.48 periods
```
