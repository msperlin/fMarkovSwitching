# Out-of-Sample Predictive Density and Point Forecast Evaluation

Filters new observations through a frozen
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
using
[`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
and evaluates 1-step-ahead out-of-sample predictive accuracy using both
proper scoring rules (Mean Log Predictive Score and Continuous Ranked
Probability Score, CRPS) and point forecast metrics (RMSE and MAE).

## Usage

``` r
ms_score(object, newdata, dep = NULL, tvtp_newdata = NULL, init_prob = "last")
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object.

- newdata:

  New explanatory data (matrix or data frame matching `object`).

- dep:

  Optional vector of new dependent observations (not needed when
  `newdata` is a data frame containing the response for a formula-fitted
  model).

- tvtp_newdata:

  Optional TVTP covariates for TVTP models.

- init_prob:

  Initial state probability specification passed to
  [`ms_filter()`](https://msperlin.github.io/markovswitch/reference/ms_filter.md)
  (default `"last"`).

## Value

An S3 list of class `"ms_score"` containing `n_obs`, `log_score` (mean
log predictive density; higher is better), `crps` (mean CRPS; lower is
better), `rmse`, `mae`, and per-observation vectors `log_ft` and
`crps_t`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
sc <- ms_score(fit, newdata = df[201:250, ])
print(sc)
#> 
#> ── Out-of-Sample Predictive Score Evaluation ───────────────────────────────────
#> • Evaluated Observations: 50 | Distribution: "Normal"
#> • Mean Log Predictive Score: 2.2058 (higher is better)
#> • Mean CRPS: 0.0146 (lower is better)
#> • Point Accuracy: RMSE = 0.0268 | MAE = 0.0199
```
