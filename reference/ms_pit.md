# Probability Integral Transform (PIT) & Density Calibration Diagnostics

Evaluates the 1-step-ahead predictive Probability Integral Transform
\\u_t = F(y_t \mid \mathcal{F}\_{t-1}) = \sum\_{j=1}^k \Pr(S_t = j \mid
\mathcal{F}\_{t-1}) F_j(y_t)\\ and normal quantile residuals \\z_t =
\Phi^{-1}(u_t)\\ for a fitted
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md).
Under a well-calibrated predictive density, \\u_t\\ is i.i.d.
\\\text{Uniform}(0, 1)\\ and \\z_t\\ is i.i.d. \\N(0, 1)\\.

## Usage

``` r
ms_pit(object, lags = 4L)
```

## Arguments

- object:

  A fitted
  [MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
  object.

- lags:

  Integer number of lags for the Ljung-Box independence test on normal
  quantile residuals (default `4L`).

## Value

An S3 list of class `"ms_pit"` containing `pit` (vector of \\u_t\\), `z`
(vector of \\\Phi^{-1}(u_t)\\), `ks_test` (Kolmogorov-Smirnov test
against Uniform(0, 1)), `lb_test` (Ljung-Box test on `z`), `lb_sq_test`
(Ljung-Box test on `z^2`), and `n_obs`.

## Examples

``` r
data(dep)
data(indep)
df <- data.frame(y = as.numeric(dep), x1 = indep[, 2], x2 = indep[, 3])
fit <- ms_fit(y ~ x1 + x2, data = df[1:200, ], switching = ~ 1, k = 2)
pit <- ms_pit(fit)
print(pit)
#> 
#> ── Predictive Density Calibration (PIT Diagnostics) ────────────────────────────
#> • Observations: 200 | Distribution: "Normal"
#> • KS Uniformity Test: D = 0.0404, p-value = 0.9002
#> • Ljung-Box on Quantile Residuals (lag 4): Q = 11.0083, p-value = 0.0265
#> • Ljung-Box on Squared Quantile Residuals (lag 4): Q = 2.3901, p-value = 0.6644
```
