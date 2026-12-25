# Advanced Models: GED, Skewed Errors, TVTP, Constraints, Multivariate & MS-VAR

This vignette demonstrates advanced modeling features in `markovswitch`:
homoskedastic regimes (`switching_sigma = FALSE`), the Generalized Error
Distribution (`"GED"`), Fernández–Steel skewed distributions
(`"sNormal"`, `"st"`, `"sGED"`), Time-Varying Transition Probabilities
(`tvtp = ~ ...`), constrained parameter estimation (`const_coeff`),
multivariate Normal and Student-*t* MS regressions
([`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md)),
and MS-VAR
([`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)).

``` r

library(markovswitch)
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
#> Call: `ms_fit(formula = g ~ 1, data = df_gnp, switching = ~1, k = 2, dist =
#> "Normal", switching_sigma = FALSE, std_method = "opg")`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 135 | Regimes: 2 | Distribution: "Normal" | Parameters: 5
#> • Log-Likelihood: -192.1707 | AIC: 394.3413 | BIC: 408.8677 | RCM: 29.57
#> • Expected regime durations: R1 = 10.76, R2 = 3.29 periods
#> Use `summary()` for parameter estimates, standard errors, and transition
#> matrix.
```

## 2. Generalized Error Distribution (`GED`) & Constrained Estimation

We can fit a model with GED innovations (`K = 0.5` corresponds to
Normal; `K > 0.5` yields heavier tails) and fix specific coefficients
via `const_coeff`:

``` r

data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])

fit_ged <- ms_fit(
  y ~ 1,
  data = df[1:150, ],
  k = 2,
  dist = "GED",
  optimizer = "nlminb"
)
#> Warning: Optimization did not report full convergence (`convergence` = 1). Consider
#> increasing `n_starts`, trying "EM-BFGS", or adjusting `control`.
summary(fit_ged)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ 1, data = df[1:150, ], k = 2, dist = "GED",
#> optimizer = "nlminb")`
#> ! Optimization ended with convergence code 1
#> • Observations: 150 | Regimes: 2 | Distribution: "GED" | Parameters: 8
#> • Log-Likelihood: 305.5282 | AIC: -595.0565 | BIC: -570.9714 | RCM: 29.95
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.1044 (SE = 0.0000)
#> • GED shape (K): 0.0003 (fixed)
#> Regime 2
#> • Sigma: 0.0243 (SE = 0.0061)
#> • GED shape (K): 0.5254 (SE = 0.1479)
#> (Intercept) (col 1)
#> • Regime 1: -0.0002 (SE = NA)
#> • Regime 2: 0.0009 (SE = 0.0014, p = 0.512)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.6115  0.0741
#> To R2  0.3885  0.9259
#> Standard errors of P:
#>       From R1 From R2
#> To R1   0.155   0.034
#> To R2   0.155   0.034
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 2.57 periods
#> • Regime 2: 13.50 periods

# Constrained estimation: fix Regime 1 transition column to (0.95, 0.05)
const <- list(
  P = matrix(c(0.95, 0.05, NA, NA), nrow = 2, ncol = 2)
)
fit_const <- ms_fit(
  y ~ x1 + x2,
  data = df[1:150, ],
  switching = ~ 1,
  k = 2,
  const_coeff = const
)
ms_transition(fit_const)
#>       From R1    From R2
#> To R1    0.95 0.07819497
#> To R2    0.05 0.92180503
```

## 3. Skewed Innovations (`sNormal`, `st`, `sGED`)

Financial returns frequently exhibit asymmetric tails even within a
given volatility regime. `markovswitch` supports mean-zero
Fernández–Steel skewed versions of the Normal (`"sNormal"`), Student-*t*
(`"st"`), and GED (`"sGED"`) distributions, where skewness parameter
\\\xi_j \> 0\\ satisfies \\\xi_j = 1\\ for symmetry, \\\xi_j \< 1\\ for
negative (left) skewness, and \\\xi_j \> 1\\ for positive (right)
skewness:

``` r

data(sp500_monthly)
df_sp <- sp500_monthly[1:200, ]

fit_snorm <- ms_fit(
  ret ~ 1,
  data = df_sp,
  k = 2,
  dist = "sNormal",
  sort_regimes = "sigma"
)
fit_st <- ms_fit(
  ret ~ 1,
  data = df_sp,
  k = 2,
  dist = "st",
  sort_regimes = "sigma"
)
fit_sged <- ms_fit(
  ret ~ 1,
  data = df_sp,
  k = 2,
  dist = "sGED",
  sort_regimes = "sigma"
)

knitr::kable(data.frame(
  Distribution = c("sNormal", "st", "sGED"),
  logLik = round(c(as.numeric(logLik(fit_snorm)), as.numeric(logLik(fit_st)), as.numeric(logLik(fit_sged))), 2),
  AIC = round(c(AIC(fit_snorm), AIC(fit_st), AIC(fit_sged)), 2),
  Skew_R1 = round(c(ms_params(fit_snorm)$skew[1, 1], ms_params(fit_st)$skew[1, 1], ms_params(fit_sged)$skew[1, 1]), 3),
  Skew_R2 = round(c(ms_params(fit_snorm)$skew[1, 2], ms_params(fit_st)$skew[1, 2], ms_params(fit_sged)$skew[1, 2]), 3)
), align = c("l", "r", "r", "r", "r"))
```

| Distribution |  logLik |     AIC | Skew_R1 | Skew_R2 |
|:-------------|--------:|--------:|--------:|--------:|
| sNormal      | -524.39 | 1064.79 |   0.556 |   0.732 |
| st           | -524.39 | 1068.79 |   0.557 |   0.732 |
| sGED         | -523.42 | 1066.83 |   0.570 |   0.662 |

## 4. Time-Varying Transition Probabilities (TVTP)

With `tvtp = ~ ...`, regime transition probabilities evolve over time as
a multinomial logit function of exogenous or lagged state variables
(Diebold, Lee & Weinbach, 1994). Below, lagged absolute S&P 500 returns
serve as a real-time turbulence indicator driving regime transitions:

``` r

df_tvtp <- data.frame(
  ret = sp500_monthly$ret[2:201],
  lag_abs_ret = abs(sp500_monthly$ret[1:200])
)

fit_tvtp <- ms_fit(
  ret ~ 1,
  data = df_tvtp,
  tvtp = ~ lag_abs_ret,
  k = 2,
  dist = "Normal",
  sort_regimes = "sigma"
)
print(fit_tvtp)
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> Call: `ms_fit(formula = ret ~ 1, data = df_tvtp, tvtp = ~lag_abs_ret, k = 2,
#> dist = "Normal", sort_regimes = "sigma")`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: -524.1337 | AIC: 1064.2673 | BIC: 1090.6539 | RCM: 25.71
#> • Expected regime durations: R1 = 6.73, R2 = 19.92 periods
#> Use `summary()` for parameter estimates, standard errors, and transition
#> matrix.

# Sample-average transition matrix vs. transition matrix at a calm vs. turbulent date
ms_transition(fit_tvtp)
#>         From R1    From R2
#> To R1 0.8514858 0.05020746
#> To R2 0.1485142 0.94979254
quiet_t <- which.min(df_tvtp$lag_abs_ret)
shock_t <- which.max(df_tvtp$lag_abs_ret)
round(ms_transition(fit_tvtp, time = quiet_t), 3)
#>       From R1 From R2
#> To R1       0   0.044
#> To R2       1   0.956
round(ms_transition(fit_tvtp, time = shock_t), 3)
#>       From R1 From R2
#> To R1       1   0.069
#> To R2       0   0.931
```

## 5. Multivariate Markov Switching Regression (Normal & Student-*t*) & MS-VAR

[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md)
estimates multivariate Markov switching systems with either diagonal
(`diag_cov = TRUE`) or full Cholesky-parameterized (`diag_cov = FALSE`)
regime covariance matrices, under Multivariate Normal
(`dist = "Normal"`) or heavy-tailed Multivariate Student-*t*
(`dist = "t"`) innovations—both powered by analytical gradients:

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

sim_mv <- ms_simulate(nr = 150, coeff = coeff_mv, k = 2)
fit_mv <- ms_fit_mv(sim_mv@dep, sim_mv@indep, S = coeff_mv$S, k = 2, diag_cov = FALSE)
print(fit_mv)
#> 
#> ── Multivariate Markov Switching Regression Model (<MS_MV_Model>) ──────────────
#> Call: `ms_fit_mv(dep = sim_mv@dep, indep = sim_mv@indep, S = coeff_mv$S, k = 2,
#> diag_cov = FALSE)`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 150 | Equations: 2 | Regimes: 2 | Distribution: "Normal" |
#>   Covariance: "Full"
#> • Parameters: 12 | Log-Likelihood: -109.0039 | AIC: 242.0077 | BIC: 278.1354 |
#>   RCM: 6.17
#> • Expected regime durations: R1 = 14.53, R2 = 9.27 periods
#> Use `summary()` for full regression coefficients, covariance matrices, and
#> transition matrix.

# Multivariate Student-t model with regime-specific degrees of freedom
fit_mv_t <- ms_fit_mv(
  sim_mv@dep, sim_mv@indep,
  S = coeff_mv$S, k = 2, dist = "t", diag_cov = FALSE
)
print(fit_mv_t)
#> 
#> ── Multivariate Markov Switching Regression Model (<MS_MV_Model>) ──────────────
#> Call: `ms_fit_mv(dep = sim_mv@dep, indep = sim_mv@indep, S = coeff_mv$S, k = 2,
#> diag_cov = FALSE, dist = "t")`
#> ✔ Converged (code 0, optimizer = "BFGS")
#> • Observations: 150 | Equations: 2 | Regimes: 2 | Distribution: "t" |
#>   Covariance: "Full"
#> • Parameters: 14 | Log-Likelihood: -108.9513 | AIC: 245.9026 | BIC: 288.0515 |
#>   RCM: 6.14
#> • Expected regime durations: R1 = 14.46, R2 = 9.24 periods
#> Use `summary()` for full regression coefficients, covariance matrices, and
#> transition matrix.
round(ms_params(fit_mv_t)$v, 2)
#>       [,1]     [,2]
#> [1,] 49.59 22028.47

# MS-VAR(1) on the simulated bivariate system
fit_var <- ms_var_fit(sim_mv@dep, n_lag = 1, k = 2, intercept = TRUE, diag_cov = TRUE)
summary(fit_var)
#> 
#> ── Markov Switching VAR(1) Summary ─────────────────────────────────────────────
#> Call: `ms_var_fit(dep = sim_mv@dep, n_lag = 1, k = 2, intercept = TRUE,
#> diag_cov = TRUE)`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 149 | Equations: 2 | Regimes: 2 | Distribution: "Normal" |
#>   Covariance: "Diagonal"
#> • Parameters: 18 | Log-Likelihood: -224.4233 | AIC: 484.8467 | BIC: 538.9177 |
#>   RCM: 17.29
#> 
#> ── Regression Coefficients ──
#> 
#> Equation 1
#> • (Intercept) [R1]: 0.0863 (SE = 0.0933, p = 0.357)
#> • (Intercept) [R2]: 0.0107 (SE = 0.0488, p = 0.826)
#> • y1_lag1 [R1]: -0.0017 (SE = 0.1277, p = 0.989)
#> • y1_lag1 [R2]: 0.3304 (SE = 0.1151, p = 0.005)
#> • y2_lag1 [R1]: 0.3504 (SE = 0.1698, p = 0.041)
#> • y2_lag1 [R2]: 0.0544 (SE = 0.1123, p = 0.629)
#> Equation 2
#> • (Intercept) [R1]: -0.0237 (SE = 0.0690, p = 0.732)
#> • (Intercept) [R2]: 0.0478 (SE = 0.0488, p = 0.329)
#> • y1_lag1 [R1]: -0.0163 (SE = 0.0978, p = 0.867)
#> • y1_lag1 [R2]: -0.0388 (SE = 0.1103, p = 0.726)
#> • y2_lag1 [R1]: 0.1106 (SE = 0.1333, p = 0.408)
#> • y2_lag1 [R2]: -0.3307 (SE = 0.1115, p = 0.004)
#> 
#> ── Regime Covariance Matrices ──
#> 
#> Regime 1
#>         [,1]    [,2]
#> [1,] 0.51938 0.00000
#> [2,] 0.00000 0.30856
#> Regime 2
#>         [,1]    [,2]
#> [1,] 0.15828 0.00000
#> [2,] 0.00000 0.16708
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1   0.969  0.0366
#> To R2   0.031  0.9634
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0244  0.0234
#> To R2  0.0244  0.0234
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 32.21 periods
#> • Regime 2: 27.34 periods
```
