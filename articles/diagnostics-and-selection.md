# Model Selection, Diagnostics, and Robust Inference

Choosing the right number of regimes \\k\\ and error distribution—and
verifying that a fitted Markov switching model is
well-specified—requires specialized tools beyond standard linear
regression diagnostics. This vignette walks through:

1.  Automated model selection grids
    ([`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md))
    with AIC, BIC, HQIC, and ICL
2.  Robust QML sandwich standard errors (`std_method = "sandwich"`),
    [`confint()`](https://rdrr.io/r/stats/confint.html), and
    [`nobs()`](https://rdrr.io/r/stats/nobs.html)
3.  Global Viterbi state decoding
    ([`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md))
    vs. marginal smoothed probabilities
4.  Predictive density calibration via Probability Integral Transforms
    ([`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md))
5.  Residual and Hamilton (1996) score-based specification tests
    ([`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md))
6.  Regime-wise and global mean-square stationarity diagnostics
    ([`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md))
7.  Regime-dependent Impulse Response Functions
    ([`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md))
    and Variance Decompositions
    ([`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md))

``` r

library(markovswitch)
```

## 1. Automated Model Selection Grid (`ms_select()`)

Standard BIC often favors adding extra regimes when returns exhibit
heavy tails.
[`ms_select()`](https://msperlin.github.io/markovswitch/reference/ms_select.md)
fits a grid across candidate regime counts `k` (including the
single-regime `k = 1` baseline) and distributions (`"Normal"`, `"t"`,
`"GED"`), and reports **AIC**, **BIC**, **HQIC**, **RCM**, and the
**Integrated Completed Likelihood (ICL)**:

\\\text{ICL} = \text{BIC} - 2 \sum\_{t=1}^T \sum\_{j=1}^k \hat{p}\_{t,j}
\log(\hat{p}\_{t,j})\\

Because ICL adds an entropy penalty for ambiguous regime assignments, it
favors parsimonious models with sharply separated regimes.

``` r

data(sp500_monthly)
df_sp <- sp500_monthly[1:250, ]

sel <- ms_select(
  ret ~ 1,
  data = df_sp,
  switching = ~ 1,
  k = 1:2,
  dist = c("Normal", "t"),
  criterion = "ICL",
  sort_regimes = "sigma"
)
print(sel)
#> 
#> ── Markov Switching Model Selection (Ranked by ICL) ────────────────────────────
#>      model k   dist n_params  logLik     AIC     BIC    HQIC     ICL   RCM
#>  k1_Normal 1 Normal        2 -674.61 1353.22 1360.27 1356.06 1360.27  0.00
#>       k1_t 1      t        3 -674.61 1355.23 1365.79 1359.48 1365.79  0.00
#>       k2_t 2      t        8 -666.96 1349.92 1378.10 1361.26 1408.75  7.48
#>  k2_Normal 2 Normal        6 -670.54 1353.08 1374.21 1361.58 1522.60 36.33
#>  convergence
#>            0
#>            0
#>            0
#>            0

# Access the winning model directly
best_fit <- sel$best
```

## 2. QML Sandwich Standard Errors, `confint()`, and `nobs()`

When the conditional error distribution may be slightly misspecified,
Huber–White quasi-maximum likelihood (QML) **sandwich** standard errors
(\\H^{-1} J H^{-1}\\) provide more reliable inference than pure Hessian
or OPG covariance estimates:

``` r

fit_sand <- ms_fit(
  ret ~ 1,
  data = df_sp,
  switching = ~ 1,
  k = 2,
  dist = "Normal",
  std_method = "sandwich",
  sort_regimes = "sigma"
)

nobs(fit_sand)
#> [1] 250
confint(fit_sand, level = 0.95)
#>                       2.5 %    97.5 %
#> (Intercept) [R1]  0.3880692 3.0159899
#> (Intercept) [R2] -0.7270107 1.4882264
#> sigma [R1]        0.9835571 3.0466044
#> sigma [R2]        3.2996709 4.4103908
#> P[1|1]            0.5277686 1.2086523
#> P[2|1]           -0.2086523 0.4722314
#> P[1|2]           -0.1451144 0.2138260
#> P[2|2]            0.7861740 1.1451144
```

## 3. Global Viterbi Decoding (`ms_viterbi()`)

Marginal smoothed probabilities (`fit@smoothProb`) maximize pointwise
state accuracy at each \\t\\, whereas
[`ms_viterbi()`](https://msperlin.github.io/markovswitch/reference/ms_viterbi.md)
uses log-space dynamic programming in C to compute the single globally
most likely regime path \\\arg\max\_{S\_{1:T}} P(S\_{1:T} \mid
Y\_{1:T})\\:

``` r

v_path <- ms_viterbi(fit_sand)
smooth_argmax <- apply(fit_sand@smoothProb, 1L, which.max)

table(Viterbi = v_path, SmoothedArgmax = smooth_argmax)
#>        SmoothedArgmax
#> Viterbi   1   2
#>       1  33   1
#>       2   1 215
```

## 4. Predictive Density Calibration (`ms_pit()`)

To test whether the predictive mixture distribution is well-calibrated,
[`ms_pit()`](https://msperlin.github.io/markovswitch/reference/ms_pit.md)
computes the 1-step-ahead Probability Integral Transform \\u_t = F(y_t
\mid \mathcal{F}\_{t-1})\\ and normal quantile residuals \\z_t =
\Phi^{-1}(u_t)\\:

``` r

pit <- ms_pit(fit_sand, lags = 4)
print(pit)
#> 
#> ── Predictive Density Calibration (PIT Diagnostics) ────────────────────────────
#> • Observations: 250 | Distribution: "Normal"
#> • KS Uniformity Test: D = 0.0502, p-value = 0.5531
#> • Ljung-Box on Quantile Residuals (lag 4): Q = 4.6237, p-value = 0.3281
#> • Ljung-Box on Squared Quantile Residuals (lag 4): Q = 3.1534, p-value = 0.5325

# Visual check: PIT histogram should be roughly uniform on [0, 1]
hist(
  pit$pit,
  breaks = 10,
  probability = TRUE,
  main = "1-Step-Ahead Predictive PIT Histogram",
  xlab = "PIT (u_t)",
  col = "#DCEEFB",
  border = "#0072B2"
)
abline(h = 1, lty = 2, col = "#D55E00", lwd = 2)
```

![](diagnostics-and-selection_files/figure-html/pit-1.png)

## 5. Specification Tests (`ms_spec_tests()`)

Finally,
[`ms_spec_tests()`](https://msperlin.github.io/markovswitch/reference/ms_spec_tests.md)
combines Ljung–Box tests on standardized 1-step prediction residuals
(and their squares) with Hamilton (1996) LM tests for remaining
autocorrelation, omitted ARCH effects, and Markov transition
misspecification:

``` r

spec <- ms_spec_tests(fit_sand, lags = 4)
print(spec)
#> 
#> ── Markov Switching Specification Tests ────────────────────────────────────────
#> • Observations: 250 | Lags: 4
#>                                           test statistic df p_value
#>                   Ljung-Box (Residuals, lag 4)    4.5480  4  0.3369
#>           Ljung-Box (Squared Residuals, lag 4)    3.3758  4  0.4970
#>           Hamilton LM (Autocorrelation, lag 4)    4.2454  4  0.3738
#>                      Hamilton LM (ARCH, lag 4)    4.8225  4  0.3060
#>  Markov Property LM (Regime Innovation, lag 4)    1.7259  4  0.7860
```

## 6. Stability & Mean-Square Stationarity (`ms_stability()`)

For autoregressive (`MS-AR` and `MS-VAR`) models,
[`ms_stability()`](https://msperlin.github.io/markovswitch/reference/ms_stability.md)
checks both **within-regime stationarity** (\\\max
\|\lambda(\mathbf{F}\_j)\| \< 1\\ for every regime \\j\\) and **global
Mean-Square Stability (MSS)** via the spectral radius of the coupled
second-moment operator \\\rho(\mathbf{\Psi}) \< 1\\ (Francq & Zakoian,
2001):

``` r

data(us_macro)
Y_us <- cbind(
  gdp_growth = 100 * diff(log(us_macro$gdp)),
  d_unrate   = diff(us_macro$unrate)
)

set.seed(2025)
fit_var <- ms_var_fit(Y_us[1:120, ], n_lag = 1, k = 2, diag_cov = FALSE)
stab <- ms_stability(fit_var)
print(stab)
#> 
#> ── Markov Switching Stability & Mean-Square Stationarity (<ms_stability>) ──────
#> • System: nEq = 2, lags = 1, regimes = 2
#> • Global Mean-Square Stability (MSS): rho(Psi) = 0.161 -> STABLE (< 1)
#> 
#> ── Within-Regime Companion Spectral Radii ──
#> 
#> • Regime 1: max|lambda(F_1)| = 0.3214 (stable)
#> • Regime 2: max|lambda(F_2)| = 0.5941 (stable)
```

## 7. Impulse Responses & Variance Decompositions (`ms_irf()` & `ms_fevd()`)

[`ms_irf()`](https://msperlin.github.io/markovswitch/reference/ms_irf.md)
computes both within-regime IRFs (Ehrmann, Ellison & Valla, 2003) and
state-switching Generalized IRFs (`type = "generalized"`), supporting
either lower-triangular Cholesky (`identification = "cholesky"`) or
order-invariant Pesaran & Shin (1998) generalized shock identification
(`identification = "generalized"`).
[`ms_fevd()`](https://msperlin.github.io/markovswitch/reference/ms_fevd.md)
computes the corresponding Forecast Error Variance Decompositions:

``` r

irf_chol <- ms_irf(fit_var, n_ahead = 8, identification = "cholesky")
irf_gen  <- ms_irf(fit_var, n_ahead = 8, identification = "generalized")
print(irf_gen)
#> 
#> ── Regime-Dependent Impulse Response Functions (<ms_irf>) ──────────────────────
#> • Type: "regime" | Identification: "generalized" | Orthogonalized: TRUE |
#>   Horizon: 8
#> • Regimes: 2 | Equations: "gdp_growth, d_unrate"
#> 
#> ── Impact Responses (h = 0) ──
#> 
#> Regime 1:
#>             impulse
#> response     gdp_growth d_unrate
#>   gdp_growth     1.0562  -0.6037
#>   d_unrate      -0.1814   0.3174
#> Regime 2:
#>             impulse
#> response     gdp_growth d_unrate
#>   gdp_growth     0.8336  -0.8302
#>   d_unrate      -0.5068   0.5088

fevd_chol <- ms_fevd(fit_var, n_ahead = 8, identification = "cholesky")
fevd_gen  <- ms_fevd(fit_var, n_ahead = 8, identification = "generalized")
print(fevd_gen)
#> 
#> ── Regime-Dependent Forecast Error Variance Decomposition (<ms_fevd>) ──────────
#> • Identification: "generalized" | Max Horizon: 8
#> • Regimes: 2 | Equations: "gdp_growth, d_unrate"
#> 
#> ── Variance Shares at Horizon h = 8 (Rows = Response, Cols = Shock) ──
#> 
#> Regime 1:
#>             shock
#> response     gdp_growth d_unrate
#>   gdp_growth     0.7503   0.2497
#>   d_unrate       0.3746   0.6254
#> Regime 2:
#>             shock
#> response     gdp_growth d_unrate
#>   gdp_growth     0.5024   0.4976
#>   d_unrate       0.5003   0.4997

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::autoplot(irf_gen)
  ggplot2::autoplot(fevd_gen)
}
```

![](diagnostics-and-selection_files/figure-html/irf-fevd-1.png)
