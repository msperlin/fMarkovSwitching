# Out-of-Sample Predictive Density and Point Forecast Evaluation

Filters new observations through a frozen
[MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
using
[`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md)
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
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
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
  [`ms_filter()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_filter.md)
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
fit <- ms_fit_matrix(dep[1:200], indep[1:200, ], S = c(1, 0, 0), k = 2)
sc <- ms_score(fit, newdata = indep[201:250, ], dep = dep[201:250])
print(sc)
#> $n_obs
#> [1] 50
#> 
#> $log_score
#> [1] 2.205844
#> 
#> $crps
#> [1] 0.01455157
#> 
#> $rmse
#> [1] 0.02677002
#> 
#> $mae
#> [1] 0.01991413
#> 
#> $log_ft
#>  [1]  2.00074930  1.99667054  1.58305668  2.33536455  2.64914780  2.74784185
#>  [7]  2.57973151  1.99042571  2.71925542  2.81202846  2.96803455  2.88936686
#> [13]  2.93736871  2.89988506  0.88500419  2.89066647  0.06775386  2.53320176
#> [19]  2.71412137 -1.67129247  1.84933493  2.56052025  2.61502294  2.47681626
#> [25]  2.85259269  2.93920318  0.29555871  2.10230685  1.84597814  2.43295405
#> [31]  2.50152243  2.20880584  1.94432848  2.48735951  1.15369433  2.72602540
#> [37]  2.87724707  2.01252670  2.81733908  2.74719805  2.67348460  2.96450469
#> [43]  2.93976720  2.99734619  2.94485996  2.23186689 -1.41721286  1.88208603
#> [49]  2.51613449  2.58463660
#> 
#> $crps_t
#>  [1] 0.017495280 0.017393083 0.026974919 0.012039829 0.007148015 0.007125006
#>  [7] 0.009253591 0.016850968 0.008183592 0.006635350 0.004922649 0.006068733
#> [13] 0.005728252 0.006335008 0.029433698 0.005472011 0.043455982 0.008557857
#> [19] 0.006923060 0.073614862 0.022048583 0.007819444 0.008771007 0.011546217
#> [25] 0.005870008 0.005343197 0.035969024 0.014965176 0.018783961 0.009856206
#> [31] 0.010898994 0.015245583 0.018611726 0.011549210 0.027722139 0.006943972
#> [37] 0.005586676 0.016729293 0.006352320 0.008220791 0.009371606 0.005252406
#> [43] 0.005495765 0.004850721 0.005699223 0.015067950 0.057237206 0.020062743
#> [49] 0.008339129 0.007756657
#> 
#> $distrib
#> [1] "Normal"
#> 
#> attr(,"class")
#> [1] "ms_score"
```
