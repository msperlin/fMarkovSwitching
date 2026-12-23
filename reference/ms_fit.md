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

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

- switching_sigma:

  Logical; should `sigma` switch across regimes? Default `TRUE`.

- switching_dist:

  Logical; should `v` / `K` switch across regimes? Default `TRUE`.

- const_coeff:

  Optional named list of fixed parameter constraints (`indep_nS`,
  `indep_S`, `sigma`, `v`, `K`, `P`) where `NA` entries are estimated
  and numeric entries are held fixed.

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

- sort_regimes:

  Optional regime ordering (`FALSE`, `TRUE`, `"sigma"`, `"indep_S"`, or
  `"duration"`).

- time_index:

  Optional vector of observation timestamps. If `NULL`, a unique `Date`
  or `POSIXt` column in `data` is detected automatically.

- parallel:

  Logical; parallelize multi-start optimization on Unix?

- progress:

  Logical; show `cli` progress bar for multi-start optimization?

- control:

  Optional list of control parameters passed to the optimizer.

## Value

An S7 object of class
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = dep[1:200], x1 = indep[1:200, 2], x2 = indep[1:200, 3])
fit <- ms_fit(y ~ x1 + x2, data = df, switching = ~ 1, k = 2)
summary(fit)
#> 
#> ── Markov Switching Regression Summary ─────────────────────────────────────────
#> ✔ Optimization converged (code 0)
#> • Observations: 200 | Regimes: 2 | Distribution: "Normal"
#> • Parameters: 8 | Log-Likelihood: 448.2331
#> • AIC: -880.4662 | BIC: -854.0797
#> • Expected regime durations: R1 = 7.79, R2 = 12.87 periods
```
