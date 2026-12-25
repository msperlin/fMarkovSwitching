# Automated Model Selection Grid for Markov Switching Models

Fits a grid of candidate models across numbers of regimes `k` (including
the single-regime `k = 1` baseline) and error distributions (`"Normal"`,
`"t"`, `"GED"`, `"sNormal"`, `"st"`, `"sGED"`), and ranks them by
information criteria: AIC, BIC, HQIC (Hannan-Quinn), and ICL (Integrated
Completed Likelihood, which penalizes BIC by the smoothed classification
entropy).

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
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

- tvtp:

  Optional one-sided TVTP formula passed to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md).

- k:

  Integer vector of candidate regime counts (default `1:3`).

- dist:

  Character vector of candidate error distributions (default
  `c("Normal", "t")`). Supports `"Normal"`, `"t"`, `"GED"`, `"sNormal"`,
  `"st"`, and `"sGED"`.

- criterion:

  Ranking criterion used to select `$best`: `"BIC"` (default), `"ICL"`,
  `"AIC"`, or `"HQIC"`.

- ...:

  Additional arguments forwarded to
  [`ms_fit()`](https://msperlin.github.io/markovswitch/reference/ms_fit.md)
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
#> 
#> ── Markov Switching Model Selection (Ranked by BIC) ────────────────────────────
#>      model k   dist n_params logLik     AIC     BIC    HQIC     ICL  RCM
#>  k1_Normal 1 Normal        4 318.69 -629.37 -617.33 -624.48 -617.33  0.0
#>  k2_Normal 2 Normal        8 322.38 -628.76 -604.68 -618.98 -481.42 51.3
#>  convergence
#>            0
#>            0
```
