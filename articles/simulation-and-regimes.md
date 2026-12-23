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
#> ✔ Optimization converged (code 0)
#> • Observations: 300 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 629.4954
#> • AIC: -1242.9908 | BIC: -1213.3605
#> • Expected regime durations: R1 = 9.74, R2 = 9.97 periods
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
#> ✔ Optimization converged (code 0)
#> • Observations: 250 | Regimes: 2 | Distribution: "t"
#> • Parameters: 10 | Log-Likelihood: 67.2036
#> • AIC: -114.4071 | BIC: -79.1925
#> • Expected regime durations: R1 = 485165179.00, R2 = 1.06 periods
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
#> ✔ Optimization converged (code 0)
#> • Observations: 250 | Regimes: 3 | Distribution: "Normal"
#> • Parameters: 14 | Log-Likelihood: 632.3191
#> • AIC: -1236.6382 | BIC: -1187.3378
#> • Expected regime durations: R1 = 6.10, R2 = 1.01, R3 = 19.47 periods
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
#> ✔ Optimization converged (code 0)
#> • Observations: 250 | Regimes: 4 | Distribution: "Normal"
#> • Parameters: 22 | Log-Likelihood: 504.287
#> • AIC: -964.5739 | BIC: -887.1018
#> • Expected regime durations: R1 = 4.03, R2 = 2.26, R3 = 2.50, R4 = 3.92 periods
```
