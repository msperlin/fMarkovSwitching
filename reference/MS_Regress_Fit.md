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
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 448.2331 | AIC: -880.4662 | BIC: -854.0797 | RCM: 46.73
#> 
#> ── Non-Switching Parameters ──
#> 
#> • Column 2: 0.4392 (SE = 0.0615, p = 0.000)
#> • Column 3: 0.0235 (SE = 0.0767, p = 0.760)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0375 (SE = 0.0045)
#> Regime 2
#> • Sigma: 0.0183 (SE = 0.0018)
#> consVec (col 1)
#> • Regime 1: -0.0047 (SE = 0.0050, p = 0.352)
#> • Regime 2: 0.0029 (SE = 0.0020, p = 0.154)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8717  0.0777
#> To R2  0.1283  0.9223
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0839  0.0422
#> To R2  0.0839  0.0422
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 7.79 periods
#> • Regime 2: 12.87 periods
```
