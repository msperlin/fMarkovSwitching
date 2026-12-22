# Automated Model Selection Grid for Markov Switching Models

Fits a grid of candidate models across numbers of regimes `k` (including
the single-regime `k = 1` baseline) and error distributions (`"Normal"`,
`"t"`, `"GED"`), and ranks them by information criteria: AIC, BIC, HQIC
(Hannan-Quinn), and ICL (Integrated Completed Likelihood, which
penalizes BIC by the smoothed classification entropy).

## Usage

``` r
ms_select(
  formula,
  data,
  switching = NULL,
  tvtp = NULL,
  k = 1:3,
  dist = c("Normal", "t"),
  criterion = c("BIC", "ICL", "AIC", "HQIC"),
  ...
)
```

## Arguments

- formula:

  A two-sided model formula of the form `y ~ x1 + x2`.

- data:

  A data frame containing the variables in `formula`.

- switching:

  Optional switching specification passed to
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md).

- tvtp:

  Optional one-sided TVTP formula passed to
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md).

- k:

  Integer vector of candidate regime counts (default `1:3`).

- dist:

  Character vector of candidate error distributions (default
  `c("Normal", "t")`).

- criterion:

  Ranking criterion used to select `$best`: `"BIC"` (default), `"ICL"`,
  `"AIC"`, or `"HQIC"`.

- ...:

  Additional arguments forwarded to
  [`ms_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_fit.md)
  (such as `switching_sigma`, `optimizer`, `n_starts`, `sort_regimes`).

## Value

An S3 list of class `"ms_select"` with:

- `table`: data frame of all candidate models sorted by `criterion`

- `best`: the winning fitted model object (`MS_Model` or single-regime
  list)

- `fits`: named list of all fitted models

- `criterion`: the ranking criterion used

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = dep[1:150], x1 = indep[1:150, 2], x2 = indep[1:150, 3])
sel <- ms_select(y ~ x1 + x2, data = df, switching = ~ 1, k = 1:2, dist = "Normal")
print(sel)
#> $table
#>       model k   dist n_params   logLik       AIC       BIC      HQIC       ICL
#> 1 k1_Normal 1 Normal        4 318.6854 -629.3708 -617.3283 -624.4783 -617.3283
#> 2 k2_Normal 2 Normal        8 322.3802 -628.7604 -604.6753 -618.9754 -481.3979
#>        RCM convergence
#> 1  0.00000           0
#> 2 51.30887           0
#> 
#> $best
#> $best$LL
#> [1] 318.6854
#> 
#> $best$nParameter
#> [1] 4
#> 
#> $best$nobs
#> [1] 150
#> 
#> $best$k
#> [1] 1
#> 
#> $best$distrib
#> [1] "Normal"
#> 
#> $best$coef
#>  (Intercept)           x1           x2 
#> 0.0008289596 0.3748073155 0.2078585185 
#> 
#> $best$sigma
#> [1] 0.02891173
#> 
#> $best$convergence
#> [1] 0
#> 
#> 
#> $fits
#> $fits$k1_Normal
#> $fits$k1_Normal$LL
#> [1] 318.6854
#> 
#> $fits$k1_Normal$nParameter
#> [1] 4
#> 
#> $fits$k1_Normal$nobs
#> [1] 150
#> 
#> $fits$k1_Normal$k
#> [1] 1
#> 
#> $fits$k1_Normal$distrib
#> [1] "Normal"
#> 
#> $fits$k1_Normal$coef
#>  (Intercept)           x1           x2 
#> 0.0008289596 0.3748073155 0.2078585185 
#> 
#> $fits$k1_Normal$sigma
#> [1] 0.02891173
#> 
#> $fits$k1_Normal$convergence
#> [1] 0
#> 
#> 
#> $fits$k2_Normal
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 150 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 322.3802 | AIC: -628.7604 | BIC: -604.6753 | RCM: 51.31
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x1 (col 2): 0.3711 (SE = 0.0733, p = 0.000)
#> • x2 (col 3): 0.1462 (SE = 0.1031, p = 0.159)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0430 (SE = 0.0101)
#> Regime 2
#> • Sigma: 0.0225 (SE = 0.0030)
#> (Intercept) (col 1)
#> • Regime 1: 0.0002 (SE = 0.0095, p = 0.985)
#> • Regime 2: 0.0010 (SE = 0.0031, p = 0.736)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.7399  0.0856
#> To R2  0.2601  0.9144
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.2285  0.0734
#> To R2  0.2285  0.0734
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 3.84 periods
#> • Regime 2: 11.68 periods
#> 
#> 
#> $criterion
#> [1] "BIC"
#> 
#> attr(,"class")
#> [1] "ms_select"
```
