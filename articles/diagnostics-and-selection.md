# Model Selection, Diagnostics, and Robust Inference

Choosing the right number of regimes \\k\\ and error distribution—and
verifying that a fitted Markov switching model is
well-specified—requires specialized tools beyond standard linear
regression diagnostics. This vignette walks through:

1.  Automated model selection grids
    ([`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md))
    with AIC, BIC, HQIC, and ICL
2.  Robust QML sandwich standard errors (`std_method = "sandwich"`),
    [`confint()`](https://rdrr.io/r/stats/confint.html), and
    [`nobs()`](https://rdrr.io/r/stats/nobs.html)
3.  Global Viterbi state decoding
    ([`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md))
    vs. marginal smoothed probabilities
4.  Predictive density calibration via Probability Integral Transforms
    ([`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md))
5.  Residual and Hamilton (1996) score-based specification tests
    ([`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md))

``` r

library(fMarkovSwitching)
```

## 1. Automated Model Selection Grid (`ms_select()`)

Standard BIC often favors adding extra regimes when returns exhibit
heavy tails.
[`ms_select()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_select.md)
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
#> $table
#>       model k   dist n_params    logLik      AIC      BIC     HQIC      ICL
#> 1 k1_Normal 1 Normal        2 -674.6122 1353.224 1360.267 1356.059 1360.267
#> 2      k1_t 1      t        3 -674.6146 1355.229 1365.793 1359.481 1365.793
#> 3      k2_t 2      t        8 -666.9618 1349.924 1378.095 1361.262 1408.750
#> 4 k2_Normal 2 Normal        6 -670.5400 1353.080 1374.209 1361.584 1522.602
#>         RCM convergence
#> 1  0.000000           0
#> 2  0.000000           0
#> 3  7.476606           0
#> 4 36.330315           0
#> 
#> $best
#> $best$LL
#> [1] -674.6122
#> 
#> $best$nParameter
#> [1] 2
#> 
#> $best$nobs
#> [1] 250
#> 
#> $best$k
#> [1] 1
#> 
#> $best$distrib
#> [1] "Normal"
#> 
#> $best$coef
#> (Intercept) 
#>   0.6528217 
#> 
#> $best$sigma
#> [1] 3.594879
#> 
#> $best$convergence
#> [1] 0
#> 
#> 
#> $fits
#> $fits$k1_Normal
#> $fits$k1_Normal$LL
#> [1] -674.6122
#> 
#> $fits$k1_Normal$nParameter
#> [1] 2
#> 
#> $fits$k1_Normal$nobs
#> [1] 250
#> 
#> $fits$k1_Normal$k
#> [1] 1
#> 
#> $fits$k1_Normal$distrib
#> [1] "Normal"
#> 
#> $fits$k1_Normal$coef
#> (Intercept) 
#>   0.6528217 
#> 
#> $fits$k1_Normal$sigma
#> [1] 3.594879
#> 
#> $fits$k1_Normal$convergence
#> [1] 0
#> 
#> 
#> $fits$k2_Normal
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 250 | Regimes: 2 | Distribution: "Normal" | Parameters: 6
#> • Log-Likelihood: -670.54 | AIC: 1353.0801 | BIC: 1374.2088 | RCM: 36.33
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 2.0151 (SE = 0.4314)
#> Regime 2
#> • Sigma: 3.8550 (SE = 0.2450)
#> (Intercept) (col 1)
#> • Regime 1: 1.7020 (SE = 0.4783, p = 0.000)
#> • Regime 2: 0.3806 (SE = 0.3901, p = 0.330)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.8682  0.0344
#> To R2  0.1318  0.9656
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1156  0.0531
#> To R2  0.1156  0.0531
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 7.59 periods
#> • Regime 2: 29.11 periods
#> 
#> $fits$k1_t
#> $fits$k1_t$LL
#> [1] -674.6146
#> 
#> $fits$k1_t$nParameter
#> [1] 3
#> 
#> $fits$k1_t$nobs
#> [1] 250
#> 
#> $fits$k1_t$k
#> [1] 1
#> 
#> $fits$k1_t$distrib
#> [1] "t"
#> 
#> $fits$k1_t$coef
#> (Intercept) 
#>   0.6531746 
#> 
#> $fits$k1_t$sigma
#>          
#> 3.593767 
#> 
#> $fits$k1_t$v
#>          
#> 3001.405 
#> 
#> $fits$k1_t$convergence
#> [1] 0
#> 
#> 
#> $fits$k2_t
#> 
#> ── Markov Switching Regression Model (<MS_Model>) ──────────────────────────────
#> ✔ Optimization converged (code 0, optimizer = "BFGS")
#> • Observations: 250 | Regimes: 2 | Distribution: "t" | Parameters: 8
#> • Log-Likelihood: -666.9618 | AIC: 1349.9237 | BIC: 1378.0954 | RCM: 7.48
#> 
#> ── Non-Switching Parameters ──
#> 
#> ℹ No non-switching parameters in this model.
#> 
#> ── Switching Parameters ──
#> 
#> Regime 1
#> • Sigma: 1.5319 (SE = 0.4080)
#> • Degrees of freedom (v): 152752.5433 (SE = 44212342.4319)
#> Regime 2
#> • Sigma: 3.1361 (SE = 0.2036)
#> • Degrees of freedom (v): 145094.4485 (SE = 14919650.7900)
#> (Intercept) (col 1)
#> • Regime 1: -6.6234 (SE = 0.7331, p = 0.000)
#> • Regime 2: 1.1423 (SE = 0.2671, p = 0.000)
#> 
#> ── Transition Probabilities Matrix ──
#> 
#>       From R1 From R2
#> To R1  0.3352  0.0445
#> To R2  0.6648  0.9555
#> Standard errors of P:
#>       From R1 From R2
#> To R1  0.1543  0.0279
#> To R2  0.1543  0.0279
#> 
#> ── Expected Regime Durations ──
#> 
#> • Regime 1: 1.50 periods
#> • Regime 2: 22.45 periods
#> 
#> 
#> $criterion
#> [1] "ICL"
#> 
#> attr(,"class")
#> [1] "ms_select"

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
#> (Intercept) [R1]  0.3880506 3.0160145
#> (Intercept) [R2] -0.7270818 1.4882856
#> sigma [R1]        0.9834999 3.0466726
#> sigma [R2]        3.2996502 4.4104211
#> P[1|1]            0.5277483 1.2086685
#> P[2|1]           -0.2086685 0.4722517
#> P[1|2]           -0.1451289 0.2138427
#> P[2|2]            0.7861573 1.1451289
```

## 3. Global Viterbi Decoding (`ms_viterbi()`)

Marginal smoothed probabilities (`fit@smoothProb`) maximize pointwise
state accuracy at each \\t\\, whereas
[`ms_viterbi()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_viterbi.md)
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
[`ms_pit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_pit.md)
computes the 1-step-ahead Probability Integral Transform \\u_t = F(y_t
\mid \mathcal{F}\_{t-1})\\ and normal quantile residuals \\z_t =
\Phi^{-1}(u_t)\\:

``` r

pit <- ms_pit(fit_sand, lags = 4)
print(pit)
#> $pit
#>   [1] 0.521516194 0.429151230 0.826935764 0.881765639 0.026685336 0.539780457
#>   [7] 0.767990571 0.915680930 0.467031324 0.393759850 0.879026928 0.938045524
#>  [13] 0.482465389 0.243509438 0.858040410 0.091647470 0.206994483 0.949941462
#>  [19] 0.818134975 0.426035529 0.287695972 0.403373659 0.819313975 0.586200414
#>  [25] 0.097609931 0.871000861 0.096250769 0.686849482 0.863695440 0.620823804
#>  [31] 0.254495822 0.230199263 0.425158271 0.868624213 0.793650629 0.314484361
#>  [37] 0.221031746 0.203995955 0.197541316 0.413405801 0.278581828 0.704232843
#>  [43] 0.042549305 0.464913582 0.887963568 0.532023749 0.438068724 0.898852572
#>  [49] 0.431284609 0.745814670 0.899026133 0.773223952 0.338992888 0.942306348
#>  [55] 0.096917095 0.978003713 0.260787823 0.973717121 0.884985429 0.634025944
#>  [61] 0.461790524 0.354578014 0.813015969 0.367130832 0.982628698 0.928076285
#>  [67] 0.360697696 0.559243545 0.154146272 0.964151201 0.441709136 0.132036491
#>  [73] 0.784738305 0.953497700 0.422616117 0.028200838 0.816718313 0.890977089
#>  [79] 0.121032953 0.091880215 0.504569933 0.328490269 0.790124734 0.096223961
#>  [85] 0.161786390 0.653332642 0.803259682 0.805288243 0.381373401 0.524048865
#>  [91] 0.033678996 0.037974683 0.166877400 0.617992977 0.104580025 0.840343463
#>  [97] 0.242648067 0.754217324 0.762249412 0.578401799 0.699395180 0.865006833
#> [103] 0.491546043 0.906230855 0.679680302 0.631336211 0.932213218 0.360527423
#> [109] 0.289388728 0.309846577 0.836018430 0.577786015 0.239719543 0.797322571
#> [115] 0.141718953 0.049191720 0.564993589 0.574877178 0.721316041 0.014591998
#> [121] 0.547749100 0.300110850 0.268519939 0.719069715 0.640332137 0.174434148
#> [127] 0.710622679 0.034616601 0.426300252 0.825744491 0.866148236 0.940553185
#> [133] 0.717593265 0.699998540 0.422281492 0.608730181 0.102390193 0.770823233
#> [139] 0.627623789 0.175926826 0.728056977 0.830366338 0.392897703 0.074463172
#> [145] 0.613167852 0.355175254 0.032359817 0.007264047 0.009991241 0.934999944
#> [151] 0.608406080 0.074399782 0.497682281 0.992676680 0.592284697 0.879687780
#> [157] 0.173566098 0.790911773 0.878045810 0.583368512 0.208864351 0.389674709
#> [163] 0.882087502 0.300347666 0.765661128 0.285822091 0.687705845 0.709084973
#> [169] 0.470069109 0.532177106 0.381531472 0.457607952 0.531399827 0.556951961
#> [175] 0.117175601 0.724125940 0.411184036 0.231156721 0.358029901 0.777430433
#> [181] 0.271145294 0.155411937 0.787525800 0.234342894 0.043441373 0.589306976
#> [187] 0.675044905 0.763797670 0.714722322 0.254333804 0.475216885 0.401213528
#> [193] 0.159428130 0.178736940 0.649716202 0.045089195 0.291885780 0.312721270
#> [199] 0.013070372 0.379954797 0.869551881 0.468870650 0.405350153 0.973717265
#> [205] 0.464552011 0.821556930 0.844014438 0.051744555 0.632549740 0.859137168
#> [211] 0.306526982 0.770438109 0.120859074 0.525485977 0.711878760 0.082458988
#> [217] 0.171127637 0.548998337 0.974370236 0.580487299 0.532802571 0.237171504
#> [223] 0.557030060 0.818476765 0.474545258 0.890376045 0.073156358 0.361765362
#> [229] 0.080441532 0.782803219 0.666504876 0.391506859 0.045211981 0.042180599
#> [235] 0.822867361 0.208426312 0.842350498 0.144027127 0.267734740 0.014496038
#> [241] 0.893494281 0.459823575 0.004694005 0.040339071 0.073715586 0.960031485
#> [247] 0.850795204 0.780829431 0.295819814 0.873131258
#> 
#> $z
#>   [1]  0.053959274 -0.178535480  0.942125342  1.183859405 -1.931909536
#>   [6]  0.099880641  0.732245302  1.376592924 -0.082734505 -0.269532807
#>  [11]  1.170136247  1.538571451 -0.043966912 -0.695058124  1.071556725
#>  [16] -1.330678134 -0.816894073  1.644286305  0.908280485 -0.186476561
#>  [21] -0.560128278 -0.244624338  0.912753784  0.217781740 -1.295291004
#>  [26]  1.131134995 -1.303214509  0.486939739  1.097073827  0.307645108
#>  [31] -0.660408615 -0.738190777 -0.188714557  1.119911274  0.819153672
#>  [36] -0.483178892 -0.768713361 -0.827432600 -0.850436172 -0.218792613
#>  [41] -0.587059635  0.536613938 -1.721839429 -0.088062296  1.215769175
#>  [46]  0.080358036 -0.155867519  1.275040648 -0.173104589  0.661376863
#>  [51]  1.276022023  0.749506312 -0.415213282  1.574433324 -1.299319835
#>  [56]  2.014161561 -0.640918483  1.938471233  1.200283792  0.342535262
#>  [61] -0.095923854 -0.372989811  0.889065160 -0.339462072  2.111345749
#>  [66]  1.461612492 -0.356594506  0.149051608 -1.018811335  1.801033515
#>  [71] -0.146637350 -1.116816057  0.788296337  1.679757025 -0.195205296
#>  [76] -1.907919081  0.902929386  1.231741070 -1.169838651 -1.329265385
#>  [81]  0.011455374 -0.444085820  0.806854124 -1.303371614 -0.987142512
#>  [86]  0.394333660  0.853322230  0.860663297 -0.301875725  0.060318122
#>  [91] -1.829277872 -1.774688315 -0.966578475  0.300213844 -1.255878432
#>  [96]  0.995870491 -0.697809826  0.687821252  0.713556967  0.197806574
#> [101]  0.522661781  1.103094029 -0.021192515  1.317896523  0.466805002
#> [106]  0.335394419  1.492479206 -0.357049370 -0.555171360 -0.496285275
#> [111]  0.978224826  0.196232783 -0.707205011  0.832095825 -1.072628336
#> [116] -1.652741720  0.163642199  0.188805011  0.586755513 -2.180992164
#> [121]  0.119976454 -0.524081725 -0.617295435  0.580080148  0.359346723
#> [126] -0.936786684  0.555204717 -1.816894936 -0.185801404  0.937481340
#> [131]  1.108366589  1.559434273  0.575706665  0.524396314 -0.196060281
#> [136]  0.276010974 -1.268049189  0.741560714  0.325566421 -0.930999830
#> [141]  0.606947059  0.955613926 -0.271774511 -1.443334219  0.287585173
#> [146] -0.371385387 -1.847189824 -2.443933774 -2.326676627  1.514101450
#> [151]  0.275167128 -1.443784638 -0.005809692  2.441000354  0.233426025
#> [156]  1.173427436 -0.940166436  0.809588962  1.165273307  0.210518550
#> [161] -0.810368003 -0.280166954  1.185486889 -0.523400852  0.724632128
#> [166] -0.565631687  0.489357937  0.550713551 -0.075096141  0.080743693
#> [171] -0.301461054 -0.106461875  0.078789135  0.143245777 -1.189224839
#> [176]  0.595142653 -0.224500251 -0.735042777 -0.363729781  0.763543829
#> [181] -0.609352842 -1.013494811  0.797865752 -0.724619019 -1.712075549
#> [186]  0.225762625  0.453886958  0.718572018  0.567233788 -0.660913781
#> [191] -0.062162068 -0.250207281 -0.996810995 -0.920189231  0.384554383
#> [196] -1.694457456 -0.547883995 -0.488151493 -2.224114466 -0.305599509
#> [201]  1.124275339 -0.078109062 -0.239522689  1.938473584 -0.088972178
#> [206]  0.921314715  1.011094664 -1.628168750  0.338614020  1.076450868
#> [211] -0.505718949  0.740290439 -1.170703075  0.063927386  0.558881670
#> [216] -1.388719784 -0.949718566  0.123131046  1.949300680  0.203140263
#> [221]  0.082316720 -0.715430603  0.143443564  0.909575414 -0.063848932
#> [226]  1.228530437 -1.452679662 -0.353744026 -1.402107779  0.781695475
#> [231]  0.430282372 -0.275393785 -1.693165541 -1.725923380  0.926347771
#> [236] -0.811893712  1.004165176 -1.062399737 -0.619678491 -2.183594251
#> [241]  1.245327370 -0.100878198 -2.597591550 -1.746764820 -1.448664953
#> [246]  1.751051559  1.039850008  0.774997497 -0.536461512  1.141318314
#> 
#> $ks_test
#> 
#>  Asymptotic one-sample Kolmogorov-Smirnov test
#> 
#> data:  u_ok
#> D = 0.050249, p-value = 0.5531
#> alternative hypothesis: two-sided
#> 
#> 
#> $lb_test
#> 
#>  Box-Ljung test
#> 
#> data:  z_ok
#> X-squared = 4.6236, df = 4, p-value = 0.3281
#> 
#> 
#> $lb_sq_test
#> 
#>  Box-Ljung test
#> 
#> data:  z_ok^2
#> X-squared = 3.1534, df = 4, p-value = 0.5325
#> 
#> 
#> $lags
#> [1] 4
#> 
#> $n_obs
#> [1] 250
#> 
#> $distrib
#> [1] "Normal"
#> 
#> attr(,"class")
#> [1] "ms_pit"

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
[`ms_spec_tests()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_spec_tests.md)
combines Ljung–Box tests on standardized 1-step prediction residuals
(and their squares) with Hamilton (1996) LM tests for remaining
autocorrelation, omitted ARCH effects, and Markov transition
misspecification:

``` r

spec <- ms_spec_tests(fit_sand, lags = 4)
print(spec)
#> $table
#>                                            test statistic df   p_value
#> 1                  Ljung-Box (Residuals, lag 4)  4.547956  4 0.3368989
#> 2          Ljung-Box (Squared Residuals, lag 4)  3.375783  4 0.4970152
#> 3          Hamilton LM (Autocorrelation, lag 4)  3.571710  4 0.4670587
#> 4                     Hamilton LM (ARCH, lag 4)  3.198557  4 0.5251640
#> 5 Markov Property LM (Regime Innovation, lag 4)  1.539166  4 0.8196818
#> 
#> $lags
#> [1] 4
#> 
#> $n_obs
#> [1] 250
#> 
#> attr(,"class")
#> [1] "ms_spec_tests"
```
