# Simulating and Recovering Multi-Regime Processes

This vignette shows how to simulate Markov switching processes with 2,
3, and 4 regimes under Normal and Student-*t* error distributions, and
then recover the underlying parameters with
[`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

``` r

library(markovswitch)
```

## 1. Two-State Normal Simulation and Estimation

``` r

set.seed(123)
k <- 2
S <- c(1, 0, 0)
P <- matrix(c(0.85, 0.15, 0.10, 0.90), nrow = k, ncol = k)

coeff_2n <- list(
  P = P,
  S = S,
  nS_param = matrix(c(0.5, -0.2), nrow = 2, ncol = 1),
  S_param = matrix(c(0.2, -0.3), nrow = 1, ncol = k),
  sigma = matrix(c(0.05, 0.01), nrow = 1, ncol = k)
)

sim_2n <- ms_simulate(nr = 300, coeff = coeff_2n, k = k, dist = "Normal")
print(sim_2n)
#> 
#> ── Simulated Markov Switching Process (<MS_Simul>) ─────────────────────────────
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal"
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
plot(sim_2n)
```

![](simulation-and-regimes_files/figure-html/sim-2-normal-1.png)

``` r


df_2n <- data.frame(y = as.numeric(sim_2n@dep), x1 = sim_2n@indep[, 1], x2 = sim_2n@indep[, 2], x3 = sim_2n@indep[, 3])
fit_2n <- ms_fit(y ~ 0 + x1 + x2 + x3, data = df_2n, switching = ~ 0 + x1, k = k, dist = "Normal")
summary(fit_2n)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ 0 + x1 + x2 + x3, data = df_2n, switching = ~0 +
#> x1, k = k, dist = "Normal")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 629.4954 | AIC: -1242.9908 | BIC: -1213.3605 | RCM: 2.33
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x2 (col 2): 0.4992 (SE = 0.0008, p = 0.000)
#> • x3 (col 3): -0.1986 (SE = 0.0007, p = 0.000)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0523 (SE = 0.0031)
#> Regime 2
#> • Sigma: 0.0097 (SE = 0.0006)
#> x1 (col 1)
#> • Regime 1: 0.2062 (SE = 0.0045, p = 0.000)
#> • Regime 2: -0.2997 (SE = 0.0008, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8973  0.1003
#> To R2  0.1027  0.8997
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.0254   0.024
#> To R2  0.0254   0.024
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 9.74 periods
#> • Regime 2: 9.97 periods
```

## 2. Two-State Student-t Simulation and Estimation

``` r

set.seed(456)
coeff_2t <- list(
  P = matrix(c(0.90, 0.10, 0.20, 0.80), nrow = 2, ncol = 2),
  S = c(1, 0, 0),
  nS_param = matrix(c(0.5, -0.2), nrow = 2, ncol = 1),
  S_param = matrix(c(0.2, -0.3), nrow = 1, ncol = 2),
  sigma = matrix(c(0.04, 0.01), nrow = 1, ncol = 2),
  v = matrix(c(10, 5), nrow = 1, ncol = 2)
)

sim_2t <- ms_simulate(nr = 250, coeff = coeff_2t, k = 2, dist = "t")
df_2t <- data.frame(y = as.numeric(sim_2t@dep), x1 = sim_2t@indep[, 1], x2 = sim_2t@indep[, 2], x3 = sim_2t@indep[, 3])
fit_2t <- ms_fit(y ~ 0 + x1 + x2 + x3, data = df_2t, switching = ~ 0 + x1, k = 2, dist = "t")
summary(fit_2t)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ 0 + x1 + x2 + x3, data = df_2t, switching = ~0 +
#> x1, k = 2, dist = "t")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 250 | Regimes: 2 | Distribution: "t" | Parameters: 10
#> • Log-Likelihood: 78.0893 | AIC: -136.1786 | BIC: -100.964 | RCM: 0.00
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x2 (col 2): 0.4975 (SE = NA)
#> • x3 (col 3): -0.2016 (SE = NA)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0534 (SE = NA)
#> • Degrees of freedom (v): 1.0013 (SE = NA)
#> Regime 2
#> • Sigma: 0.0000 (SE = NA)
#> • Degrees of freedom (v): 26.3775 (SE = NA)
#> x1 (col 1)
#> • Regime 1: 0.1863 (SE = NA)
#> • Regime 2: 0.1231 (SE = NA)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1   0.996   0.979
#> To R2   0.004   0.021
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 251.63 periods
#> • Regime 2: 1.02 periods
```

## 3. Three-State Normal Simulation and Estimation

``` r

set.seed(789)
k3 <- 3
P3 <- rbind(
  c(0.70, 0.05, 0.15),
  c(0.15, 0.90, 0.05),
  c(0.15, 0.05, 0.80)
)
coeff_3n <- list(
  P = P3,
  S = c(1, 0, 0),
  nS_param = matrix(c(0.5, -0.2), nrow = 2, ncol = 1),
  S_param = matrix(c(0.2, -0.3, 0.3), nrow = 1, ncol = k3),
  sigma = matrix(c(0.05, 0.01, 0.02), nrow = 1, ncol = k3)
)

sim_3n <- ms_simulate(nr = 250, coeff = coeff_3n, k = k3, dist = "Normal")
df_3n <- data.frame(y = as.numeric(sim_3n@dep), x1 = sim_3n@indep[, 1], x2 = sim_3n@indep[, 2], x3 = sim_3n@indep[, 3])
fit_3n <- ms_fit(y ~ 0 + x1 + x2 + x3, data = df_3n, switching = ~ 0 + x1, k = k3, dist = "Normal")
summary(fit_3n)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ 0 + x1 + x2 + x3, data = df_3n, switching = ~0 +
#> x1, k = k3, dist = "Normal")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 250 | Regimes: 3 | Distribution: "Normal" | Parameters: 14
#> • Log-Likelihood: 632.4011 | AIC: -1236.8022 | BIC: -1187.5018 | RCM: 0.00
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x2 (col 2): 0.4992 (SE = NA)
#> • x3 (col 3): -0.1983 (SE = NA)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0694 (SE = NA)
#> Regime 2
#> • Sigma: 0.0000 (SE = NA)
#> Regime 3
#> • Sigma: 0.0097 (SE = NA)
#> x1 (col 1)
#> • Regime 1: 0.2278 (SE = NA)
#> • Regime 2: -0.6518 (SE = NA)
#> • Regime 3: -0.2996 (SE = NA)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2 From R3
#> To R1  0.8441  0.0039  0.0557
#> To R2  0.0296  0.0087  0.0000
#> To R3  0.1263  0.9874  0.9443
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 6.42 periods
#> • Regime 2: 1.01 periods
#> • Regime 3: 17.95 periods
```

## 4. Four-State Normal Simulation and Estimation

``` r

set.seed(1011)
k4 <- 4
P4 <- matrix(0.1, nrow = k4, ncol = k4)
diag(P4) <- 0.7

coeff_4n <- list(
  P = P4,
  S = c(1, 0, 0),
  nS_param = matrix(c(0.5, -0.2), nrow = 2, ncol = 1),
  S_param = matrix(c(0.2, -0.3, 0.3, 1.0), nrow = 1, ncol = k4),
  sigma = matrix(c(0.05, 0.01, 0.02, 0.005), nrow = 1, ncol = k4)
)

sim_4n <- ms_simulate(nr = 250, coeff = coeff_4n, k = k4, dist = "Normal")
df_4n <- data.frame(y = as.numeric(sim_4n@dep), x1 = sim_4n@indep[, 1], x2 = sim_4n@indep[, 2], x3 = sim_4n@indep[, 3])
fit_4n <- ms_fit(y ~ 0 + x1 + x2 + x3, data = df_4n, switching = ~ 0 + x1, k = k4, dist = "Normal")
summary(fit_4n)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ 0 + x1 + x2 + x3, data = df_4n, switching = ~0 +
#> x1, k = k4, dist = "Normal")`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 250 | Regimes: 4 | Distribution: "Normal" | Parameters: 22
#> • Log-Likelihood: 499.55 | AIC: -955.1 | BIC: -877.6278 | RCM: 0.14
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x2 (col 2): 0.5003 (SE = 0.0005, p = 0.000)
#> • x3 (col 3): -0.1991 (SE = 0.0005, p = 0.000)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0042 (SE = 0.0004)
#> Regime 2
#> • Sigma: 0.0593 (SE = 0.0068)
#> Regime 3
#> • Sigma: 0.0110 (SE = 0.0013)
#> Regime 4
#> • Sigma: 0.0198 (SE = 0.0020)
#> x1 (col 1)
#> • Regime 1: 1.0005 (SE = 0.0005, p = 0.000)
#> • Regime 2: 0.2232 (SE = 0.0089, p = 0.000)
#> • Regime 3: -0.2994 (SE = 0.0013, p = 0.000)
#> • Regime 4: 0.2956 (SE = 0.0026, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2 From R3 From R4
#> To R1  0.7520  0.1079  0.0894  0.1025
#> To R2  0.1064  0.5123  0.1912  0.1290
#> To R3  0.0823  0.2787  0.5942  0.0001
#> To R4  0.0593  0.1011  0.1252  0.7685
#> Standard errors of P:
#>       From R1 From R2 From R3 From R4
#> To R1  0.0516  0.0546  0.0408  0.0440
#> To R2  0.0428  0.0776  0.0624  0.0481
#> To R3  0.0325  0.0667  0.0680     NaN
#> To R4  0.0351  0.0533  0.0511  0.0597
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 4.03 periods
#> • Regime 2: 2.05 periods
#> • Regime 3: 2.46 periods
#> • Regime 4: 4.32 periods
```
