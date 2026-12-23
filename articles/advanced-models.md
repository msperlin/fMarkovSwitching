# Advanced Models: GED, Constraints, Hamilton (1989), Multivariate & MS-VAR

This vignette demonstrates the advanced modeling features ported from
`MS_Regress-Matlab`: the Generalized Error Distribution (`"GED"`),
non-switching variance (`switching_sigma = FALSE`), constrained
parameter estimation (`const_coeff`), OPG standard errors
(`std_method = "opg"`), selectable optimizers, multivariate MS
regressions
([`ms_fit_mv()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit_mv.md)),
and MS-VAR
([`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md)).

``` r

library(fMarkovSwitching)
```

## 1. Hamilton (1989) US GNP Model (Homoskedastic Regimes)

Using the bundled `gnp_hamilton` quarterly US real GNP dataset, we fit a
2-regime switching-mean model with **constant variance** across regimes
(`switching_sigma = FALSE`) and OPG (BHHH) standard errors:

``` r

data(gnp_hamilton)
gnp_growth <- 100 * diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
df_gnp <- data.frame(g = gnp_growth)

fit_ham <- ms_fit(
  g ~ 1,
  data = df_gnp,
  switching = ~ 1,
  k = 2,
  dist = "Normal",
  switching_sigma = FALSE,
  std_method = "opg"
)
print(fit_ham)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 135 | Regimes: 2 | Distribution: "Normal" | Parameters: 5
#> • Log-Likelihood: -192.1707 | AIC: 394.3413 | BIC: 408.8677 | RCM: 29.57
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.8394 (SE = 0.0840)
#> Regime 2
#> • Sigma: 0.8394 (SE = 0.0840)
#> (Intercept) (col 1)
#> • Regime 1: 1.1248 (SE = 0.1107, p = 0.000)
#> • Regime 2: -0.4430 (SE = 0.2485, p = 0.077)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1   0.907  0.3041
#> To R2   0.093  0.6959
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0595  0.1523
#> To R2  0.0595  0.1523
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 10.76 periods
#> • Regime 2: 3.29 periods
```

## 2. Generalized Error Distribution (`GED`) & Constrained Estimation

We can fit a model with GED innovations (`K = 0.5` corresponds to
Normal; `K > 0.5` yields heavier tails) and fix specific coefficients
via `const_coeff`:

``` r

data(dep)
data(indep)

fit_ged <- ms_fit_matrix(
  dep = dep[1:150],
  indep = indep[1:150, 1, drop = FALSE],
  S = 1,
  k = 2,
  dist = "GED",
  optimizer = "nlminb"
)
summary(fit_ged)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ! Optimization ended with convergence code 1
#> • Observations: 150 | Regimes: 2 | Distribution: "GED"
#> • Parameters: 8 | Log-Likelihood: 305.5287
#> • AIC: -595.0574 | BIC: -570.9723
#> • Expected regime durations: R1 = 2.57, R2 = 13.36 periods

# Constrained estimation: fix Regime 1 transition column to (0.95, 0.05)
const <- list(
  P = matrix(c(0.95, 0.05, NA, NA), nrow = 2, ncol = 2)
)
fit_const <- ms_fit_matrix(
  dep = dep[1:150],
  indep = indep[1:150, ],
  S = c(1, 0, 0),
  k = 2,
  const_coeff = const
)
fit_const@Coeff$P
#>      [,1]       [,2]
#> [1,] 0.95 0.07819497
#> [2,] 0.05 0.92180503
```

## 3. Multivariate Markov Switching Regression & MS-VAR

``` r

set.seed(42)
P <- matrix(c(0.90, 0.10, 0.10, 0.90), nrow = 2, ncol = 2)
coeff_mv <- list(
  P = P,
  S = list(c(1), c(1)),
  nS_param = list(matrix(numeric(0), 0, 1), matrix(numeric(0), 0, 1)),
  S_param = list(matrix(c(0.4, -0.4), 1, 2), matrix(c(-0.3, 0.3), 1, 2)),
  covMat = list(
    matrix(c(0.04, 0.01, 0.01, 0.04), 2, 2),
    matrix(c(0.25, 0.05, 0.05, 0.25), 2, 2)
  )
)

sim_mv <- ms_simulate_mv(nr = 150, coeff = coeff_mv, k = 2)
fit_mv <- ms_fit_mv(sim_mv@dep, sim_mv@indep, S = coeff_mv$S, k = 2, diag_cov = FALSE)
print(fit_mv)
#> 
#> ── Multivariate Markov Switching Regression Model (<MS_MV_Model>) ──────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 150 | Equations: 2 | Regimes: 2 | Covariance: "Full"
#> • Parameters: 12 | Log-Likelihood: -109.0039 | AIC: 242.0077 | BIC: 278.1354 |
#>   RCM: 6.17
#> 
#> ── Regression Coefficients ──
#> 
#> Equation 1
#> • Column 1 [R1]: -0.5056 (SE = 0.0572, p = 0.000)
#> • Column 1 [R2]: 0.3754 (SE = 0.0228, p = 0.000)
#> Equation 2
#> • Column 1 [R1]: 0.2937 (SE = 0.0534, p = 0.000)
#> • Column 1 [R2]: -0.3242 (SE = 0.0177, p = 0.000)
#> 
#> ── Regime Covariance Matrices ──
#> 
#> Regime 1
#>         [,1]    [,2]
#> [1,] 0.25424 0.04811
#> [2,] 0.04811 0.20977
#> Regime 2
#>         [,1]    [,2]
#> [1,] 0.03139 0.00587
#> [2,] 0.00587 0.02572
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.9311  0.1079
#> To R2  0.0689  0.8921
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0296  0.0412
#> To R2  0.0296  0.0412
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 14.52 periods
#> • Regime 2: 9.27 periods

# MS-VAR(1) on the simulated bivariate system
fit_var <- ms_var_fit(sim_mv@dep, n_lag = 1, k = 2, intercept = TRUE, diag_cov = TRUE)
summary(fit_var)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 149 | Regimes: 2 | Distribution: "MVNormal"
#> • Parameters: 18 | Log-Likelihood: -224.4233
#> • AIC: 484.8467 | BIC: 538.9177
#> • Expected regime durations: R1 = 32.21, R2 = 27.34 periods
```
