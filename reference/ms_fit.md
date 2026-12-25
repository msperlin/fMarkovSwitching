# Fit a Markov Switching Regression Model (Formula Interface)

Estimates a univariate Markov switching regression model specified using
a standard R [stats::formula](https://rdrr.io/r/stats/formula.html) and
data frame.

## Usage

``` r
ms_fit(
  formula,
  data,
  switching = NULL,
  tvtp = NULL,
  k = 2L,
  dist = c("Normal", "t", "GED", "sNormal", "st", "sGED"),
  switching_sigma = TRUE,
  switching_dist = TRUE,
  const_coeff = NULL,
  init_prob = "ergodic",
  std_method = c("hessian", "opg", "sandwich"),
  optimizer = c("BFGS", "Nelder-Mead", "nlminb", "EM", "EM-BFGS"),
  n_starts = 1L,
  start = NULL,
  sort_regimes = FALSE,
  time_index = NULL,
  parallel = FALSE,
  progress = FALSE,
  control = list()
)
```

## Arguments

- formula:

  A two-sided model formula of the form `y ~ x1 + x2`.

- data:

  A data frame containing the variables referenced in `formula`.

- switching:

  Optional specification of which predictors switch across regimes. May
  be `NULL` (all predictors switch), a one-sided formula such as `~ 1`
  or `~ x1`, or a numeric/logical `0`/`1` vector matching
  `ncol(model.matrix(formula))`.

- tvtp:

  Optional one-sided formula (e.g., `~ z1 + z2`) specifying covariates
  for Time-Varying Transition Probabilities (TVTP).

- k:

  Integer number of regimes (`>= 2`).

- dist:

  Error distribution: `"Normal"`, `"t"`, `"GED"`, `"sNormal"`, `"st"`,
  or `"sGED"`.

- switching_sigma:

  Logical; should `sigma` switch across regimes? Default `TRUE`.

- switching_dist:

  Logical; should `v` / `K` / `skew` switch across regimes? Default
  `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `v`, `K`, `skew`, `P`) where `NA` entries are
  estimated and numeric entries are held fixed.

- init_prob:

  Initial state probability specification (`"ergodic"`, `"uniform"`,
  `"first"`, or numeric vector of length `k`).

- std_method:

  Standard error estimator: `"hessian"`, `"opg"`, or `"sandwich"`.

- optimizer:

  Optimization algorithm: `"BFGS"`, `"Nelder-Mead"`, `"nlminb"`, `"EM"`,
  or `"EM-BFGS"`.

- n_starts:

  Integer number of optimization starting points (default `1L`).

- start:

  Optional warm-start specification: either a previously fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object or an unconstrained numeric parameter vector of length
  `n_free`.

- sort_regimes:

  Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`, `"indep_S"`, or
  `"duration"`).

- time_index:

  Optional vector of observation timestamps. If `NULL`, a unique `Date`
  or `POSIXt` column in `data` is detected automatically.

- parallel:

  Logical; parallelize multi-start optimization on Unix (capped at 2
  cores per CRAN policy)? Default `FALSE`.

- progress:

  Logical; show `cli` progress bar for multi-start optimization?

- control:

  Optional list of control parameters passed to the optimizer.

## Value

An S7 object of class
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).

## See also

[`ms_fit_mv()`](https://msperlin.github.io/markovswitch/reference/ms_fit_mv.md),
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md),
[`ms_forecast()`](https://msperlin.github.io/markovswitch/reference/ms_forecast.md),
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md),
[`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md),
[`ms_order_regimes()`](https://msperlin.github.io/markovswitch/reference/ms_order_regimes.md),
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = dep[1:200], x1 = indep[1:200, 2], x2 = indep[1:200, 3])
fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> Call: `ms_fit(formula = y ~ x1 + x2, data = df, switching = ~1, k = 2)`
#> ✔ Optimization converged (code 0, optimizer = "BFGS", SE = "hessian")
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal" | Parameters: 8
#> • Log-Likelihood: 448.2331 | AIC: -880.4662 | BIC: -854.0797 | RCM: 46.74
#> 
#> ── Non-Switching Parameters ──
#> 
#> • x1 (col 2): 0.4392 (SE = 0.0615, p = 0.000)
#> • x2 (col 3): 0.0235 (SE = 0.0767, p = 0.759)
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 0.0375 (SE = 0.0045)
#> Regime 2
#> • Sigma: 0.0183 (SE = 0.0018)
#> (Intercept) (col 1)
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
