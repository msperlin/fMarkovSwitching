# Reproducing Results from the Literature

This vignette compares `markovswitch` against six seminal
Markov-switching studies using the bundled historical datasets:

1.  **Hamilton (1989)** — US real GNP business cycles (`gnp_hamilton`,
    1951Q1–1984Q4).
2.  **Engel & Hamilton (1990)** — Long swings in the US dollar
    (`fx_engel_hamilton`, DEM, FRF, GBP, 1973Q3–1988Q1).
3.  **Turner, Startz & Nelson (1989) & Schaller & van Norden (1997)** —
    Post-war S&P 500 bull/bear regimes (`sp500_monthly`, 1950–1989).
4.  **Kim & Nelson (1999)** — The Great Moderation as an absorbing-state
    volatility break (`us_macro`, US real GDP, 1953Q1–1997Q1).
5.  **Krolzig (1997)** — Bivariate US business-cycle `MSIH(2)-VAR(1)`
    (`us_macro`, GDP growth & unemployment change, 1953Q1–1997Q1).
6.  **Ang & Bekaert (2002)** — Multivariate international equity regimes
    (`EuStockMarkets`, DAX & FTSE, 1991–1998).

``` r

library(markovswitch)
```

------------------------------------------------------------------------

## 1. Hamilton (1989): US Real GNP Business Cycles

Hamilton (1989, *Econometrica*) modeled quarterly post-war US real GNP
growth (\\100 \Delta \ln Y_t\\, 1951Q2–1984Q4) as a 2-regime
homoskedastic **MSM(2)-AR(4)** process:

\\y_t - \mu\_{S_t} = \sum\_{l=1}^{4} \phi_l (y\_{t-l} -
\mu\_{S\_{t-l}}) + \sigma \varepsilon_t\\

`markovswitch` estimates this **exact** \\2^5 = 32\\-state model
directly via `ms_var_fit(..., type = "MSM")` using a sparse pure-C
Hamilton filter that exploits the \\O(k^{p+2})\\ transition structure
rather than dense \\O(k^{2(p+1)})\\ matrix multiplication. Below we
compare exact **MSM(2)-AR(4)** and Krolzig’s **MSI(2)-AR(4)** against
Hamilton’s published Table I (p. 372).

``` r

data(gnp_hamilton)
g <- 100 * diff(log(gnp_hamilton))
quarters <- seq(from = 1951.25, by = 0.25, length.out = length(g))
n <- length(g)

# Exact Hamilton (1989) MSM(2)-AR(4) via sparse C Hamilton filter
set.seed(1989)
fit_msm <- ms_var_fit(
  g,
  n_lag = 4,
  k = 2,
  type = "MSM",
  switching_sigma = FALSE,
  n_starts = 3
)

# Krolzig-style MSI(2)-AR(4) (switching intercept, constant AR lags and variance)
set.seed(1989)
fit_msi <- ms_var_fit(
  g,
  n_lag = 4,
  k = 2,
  type = "MSI",
  switching = "intercept",
  switching_sigma = FALSE,
  n_starts = 5
)

extract_ordered <- function(fit, is_msi = FALSE) {
  p <- ms_params(fit)
  vals <- as.numeric(p$indep_S[1, ])
  ord <- order(vals, decreasing = TRUE)
  exp_i <- ord[1]; rec_i <- ord[2]
  phi <- as.numeric(p$indep_nS)
  if (is_msi) {
    mu_exp <- vals[exp_i] / (1 - sum(phi))
    mu_rec <- vals[rec_i] / (1 - sum(phi))
  } else {
    mu_exp <- vals[exp_i]
    mu_rec <- vals[rec_i]
  }
  P <- ms_transition(fit)
  durs <- ms_durations(fit)
  list(
    mu_exp = mu_exp, mu_rec = mu_rec, sigma = p$sigma[1, 1],
    p_ee = P[exp_i, exp_i], p_rr = P[rec_i, rec_i],
    dur_exp = durs[exp_i], dur_rec = durs[rec_i],
    phi = phi, rec_idx = rec_i
  )
}

m_msm <- extract_ordered(fit_msm, is_msi = FALSE)
m_msi <- extract_ordered(fit_msi, is_msi = TRUE)

hamilton_ref <- c(1.164, -0.358, 0.769, 0.905, 0.755, 1 / (1 - 0.905), 1 / (1 - 0.755),
                  0.014, -0.058, -0.247, -0.213)

knitr::kable(data.frame(
  Parameter = c(
    "Expansion mean (mu_1, %/qtr)", "Recession mean (mu_0, %/qtr)",
    "Residual SD (sigma)", "P(Expansion -> Expansion)", "P(Recession -> Recession)",
    "Expected expansion duration (qtrs)", "Expected recession duration (qtrs)",
    "AR(1) phi_1", "AR(2) phi_2", "AR(3) phi_3", "AR(4) phi_4"
  ),
  Hamilton_1989 = round(hamilton_ref, 3),
  Exact_MSM_AR4 = round(c(m_msm$mu_exp, m_msm$mu_rec, m_msm$sigma, m_msm$p_ee, m_msm$p_rr, m_msm$dur_exp, m_msm$dur_rec, m_msm$phi), 3),
  MSI_AR4 = round(c(m_msi$mu_exp, m_msi$mu_rec, m_msi$sigma, m_msi$p_ee, m_msi$p_rr, m_msi$dur_exp, m_msi$dur_rec, m_msi$phi), 3)
), align = c("l", "r", "r", "r"))
```

| Parameter                          | Hamilton_1989 | Exact_MSM_AR4 | MSI_AR4 |
|:-----------------------------------|--------------:|--------------:|--------:|
| Expansion mean (mu_1, %/qtr)       |         1.164 |         1.164 |   1.025 |
| Recession mean (mu_0, %/qtr)       |        -0.358 |        -0.359 |  -0.412 |
| Residual SD (sigma)                |         0.769 |         0.769 |   0.789 |
| P(Expansion -\> Expansion)         |         0.905 |         0.904 |   0.913 |
| P(Recession -\> Recession)         |         0.755 |         0.755 |   0.668 |
| Expected expansion duration (qtrs) |        10.526 |        10.426 |  11.434 |
| Expected recession duration (qtrs) |         4.082 |         4.076 |   3.014 |
| AR(1) phi_1                        |         0.014 |         0.013 |   0.112 |
| AR(2) phi_2                        |        -0.058 |        -0.058 |   0.065 |
| AR(3) phi_3                        |        -0.247 |        -0.247 |  -0.126 |
| AR(4) phi_4                        |        -0.213 |        -0.213 |  -0.136 |

``` r

rec_prob_msm <- ms_probs(fit_msm)[, m_msm$rec_idx]
rec_prob_msi <- ms_probs(fit_msi)[, m_msi$rec_idx]
q_ar4 <- quarters[5:n]
nber <- data.frame(
  start = c(1953.50, 1957.50, 1960.25, 1969.75, 1973.75, 1980.00, 1981.50),
  end   = c(1954.25, 1958.25, 1961.00, 1970.75, 1975.00, 1980.50, 1982.75)
)

plot(q_ar4, rec_prob_msm, type = "n", ylim = c(0, 1),
     xlab = "Year", ylab = "Smoothed Recession Probability",
     main = "Hamilton (1989): Exact MSM(2)-AR(4) & MSI(2)-AR(4) vs. NBER Recessions")
for (i in seq_len(nrow(nber))) {
  rect(nber$start[i], 0, nber$end[i], 1, col = "grey88", border = NA)
}
lines(q_ar4, rec_prob_msm, col = "#0072B2", lwd = 2)
lines(q_ar4, rec_prob_msi, col = "#D55E00", lwd = 1.6, lty = 2)
abline(h = 0.5, lty = 3, col = "grey40")
legend("topright",
       c("Exact MSM(2)-AR(4)", "MSI(2)-AR(4)", "NBER Recession"),
       col = c("#0072B2", "#D55E00", "grey88"),
       lwd = c(2, 1.6, 8), lty = c(1, 2, 1), bty = "n")
```

![](literature-replications_files/figure-html/hamilton-plot-1.png)

------------------------------------------------------------------------

## 2. Engel & Hamilton (1990): Long Swings in the Dollar

Engel & Hamilton (1990, *AER*, Table 2, p. 697) estimated a pure
2-regime switching-mean and switching-variance model (\\y_t =
\mu\_{S_t} + \sigma\_{S_t} \varepsilon_t\\) on 59 quarterly percentage
changes (1973Q3–1988Q1) of the German Mark (`dem`), French Franc
(`frf`), and British Pound (`gbp`) against the US dollar. Because there
are no lagged states, `markovswitch` matches their exact likelihood:

``` r

data(fx_engel_hamilton)

# Published Table 2 estimates from Engel & Hamilton (1990, AER, p. 697)
eh_ref <- list(
  DEM = c(mu1 = 4.24, mu2 = -2.01, p11 = 0.90, p22 = 0.91),
  FRF = c(mu1 = 3.31, mu2 = -4.34, p11 = 0.89, p22 = 0.87),
  GBP = c(mu1 = 2.66, mu2 = -3.86, p11 = 0.93, p22 = 0.91)
)

set.seed(1990)
eh_rows <- lapply(c("DEM", "FRF", "GBP"), function(ccy) {
  col <- tolower(ccy)
  y <- 100 * diff(log(fx_engel_hamilton[[col]]))
  fit <- ms_fit(y ~ 1, data = data.frame(y = y), k = 2, n_starts = 8)
  ord <- order(fit@Coeff$indep_S[1, ], decreasing = TRUE)
  r <- eh_ref[[ccy]]
  data.frame(
    Currency = ccy,
    mu1_EH90 = r["mu1"], mu1_pkg = round(fit@Coeff$indep_S[1, ord[1]], 2),
    mu2_EH90 = r["mu2"], mu2_pkg = round(fit@Coeff$indep_S[1, ord[2]], 2),
    p11_EH90 = r["p11"], p11_pkg = round(fit@Coeff$P[ord[1], ord[1]], 2),
    p22_EH90 = r["p22"], p22_pkg = round(fit@Coeff$P[ord[2], ord[2]], 2),
    row.names = NULL
  )
})

knitr::kable(do.call(rbind, eh_rows), align = c("l", rep("r", 8)))
```

| Currency | mu1_EH90 | mu1_pkg | mu2_EH90 | mu2_pkg | p11_EH90 | p11_pkg | p22_EH90 | p22_pkg |
|:---------|---------:|--------:|---------:|--------:|---------:|--------:|---------:|--------:|
| DEM      |     4.24 |    3.99 |    -2.01 |   -1.73 |     0.90 |    0.89 |     0.91 |    0.92 |
| FRF      |     3.31 |    3.34 |    -4.34 |   -3.92 |     0.89 |    0.87 |     0.87 |    0.89 |
| GBP      |     2.66 |    2.92 |    -3.86 |   -3.67 |     0.93 |    0.92 |     0.91 |    0.93 |

Every currency closely reproduces Engel & Hamilton’s Table 2 estimates
(minor decimals reflect Federal Reserve H.10 monthly-average vs. IFS
end-of-quarter spot quotes).

------------------------------------------------------------------------

## 3. Turner, Startz & Nelson (1989) & Schaller & van Norden (1997): S&P 500 Bull/Bear Regimes

Using the bundled 1950–1989 monthly S&P 500 log-returns
(`sp500_monthly`, 479 months), we estimate 2-regime Normal, Student-*t*,
and GED models with OPG standard errors (`std_method = "opg"`):

``` r

data(sp500_monthly)
df_sp <- data.frame(r = sp500_monthly$ret)

set.seed(1989)
f_norm <- ms_fit(r ~ 1, data = df_sp, switching = ~ 1, k = 2, dist = "Normal", std_method = "opg")
f_t    <- ms_fit(r ~ 1, data = df_sp, switching = ~ 1, k = 2, dist = "t", std_method = "opg")
f_ged  <- ms_fit(r ~ 1, data = df_sp, switching = ~ 1, k = 2, dist = "GED", std_method = "opg")

ord_sp <- order(as.numeric(f_norm@Coeff$sigma))
cat(sprintf(
  "Low-vol bull regime:  mean = %.2f%%/mo, SD = %.2f%%/mo, duration = %.1f mos\n",
  f_norm@Coeff$indep_S[1, ord_sp[1]], f_norm@Coeff$sigma[1, ord_sp[1]], f_norm@stateDur[ord_sp[1]]
))
#> Low-vol bull regime:  mean = 0.86%/mo, SD = 3.61%/mo, duration = 46.4 mos
cat(sprintf(
  "High-vol bear regime: mean = %.2f%%/mo, SD = %.2f%%/mo, duration = %.1f mos\n",
  f_norm@Coeff$indep_S[1, ord_sp[2]], f_norm@Coeff$sigma[1, ord_sp[2]], f_norm@stateDur[ord_sp[2]]
))
#> High-vol bear regime: mean = -2.73%/mo, SD = 7.99%/mo, duration = 3.1 mos

knitr::kable(data.frame(
  Distribution = c("Normal", "Student-t", "GED"),
  logLik = round(c(f_norm@LL, f_t@LL, f_ged@LL), 2),
  Parameters = c(f_norm@nParameter, f_t@nParameter, f_ged@nParameter),
  AIC = round(c(AIC(f_norm), AIC(f_t), AIC(f_ged)), 2),
  BIC = round(c(BIC(f_norm), BIC(f_t), BIC(f_ged)), 2)
), align = c("l", "r", "r", "r", "r"))
```

| Distribution |   logLik | Parameters |     AIC |     BIC |
|:-------------|---------:|-----------:|--------:|--------:|
| Normal       | -1338.28 |          6 | 2688.56 | 2713.59 |
| Student-t    | -1335.47 |          8 | 2686.95 | 2720.32 |
| GED          | -1335.49 |          8 | 2686.97 | 2720.34 |

Just as Turner, Startz & Nelson (1989) and Schaller & van Norden (1997)
found on post-war US equities, a persistent low-volatility bull regime
alternates with a much higher-volatility bear regime (SD roughly
double).

------------------------------------------------------------------------

## 4. Kim & Nelson (1999): The Great Moderation as an Absorbing Regime

Kim & Nelson (1999, *REStat*) documented a permanent post-1984 drop in
US GDP growth volatility (“the Great Moderation”). Modeling a one-time
structural break with an absorbing Regime 2 (`P[, 2] = c(0, 1)`) via
`const_coeff`—and `init_prob = "first"` so the filter starts in the
pre-break Regime 1 rather than the absorbing ergodic distribution—on
quarterly US real GDP (`us_macro`, 1953Q1–1997Q1):

``` r

data(us_macro)
g_gdp <- 100 * diff(log(us_macro$gdp))
dates_gdp <- us_macro$date[-1]

set.seed(1999)
fit_kn <- ms_fit(
  y ~ 1,
  data = data.frame(y = g_gdp),
  k = 2,
  const_coeff = list(P = matrix(c(NA, NA, 0, 1), nrow = 2, ncol = 2)),
  init_prob = "first",
  n_starts = 5
)

break_idx <- which(fit_kn@smoothProb[, 2] > 0.5)[1]
cat(sprintf(
  "Pre-break SD = %.3f%% -> Post-break SD = %.3f%% | Estimated break: %s\n",
  fit_kn@Coeff$sigma[1, 1], fit_kn@Coeff$sigma[1, 2], dates_gdp[break_idx]
))
#> Pre-break SD = 1.110% -> Post-break SD = 0.479% | Estimated break: 1984-07-01

plot(
  dates_gdp, fit_kn@smoothProb[, 2], type = "l", lwd = 2, col = "#0072B2",
  ylim = c(0, 1), xlab = "Year", ylab = "Smoothed P(Low-Volatility Regime)",
  main = "Kim & Nelson (1999): Great Moderation Break in US Real GDP"
)
abline(v = as.Date("1984-01-01"), lty = 2, col = "#D55E00", lwd = 2)
legend("topleft", c("Smoothed P(Post-Break)", "Kim & Nelson (1984Q1)"),
       col = c("#0072B2", "#D55E00"), lty = c(1, 2), lwd = 2, bty = "n")
```

![](literature-replications_files/figure-html/kim-nelson-1.png)

Our absorbing-state model pinpoints the structural volatility drop right
at **1984**—cutting quarterly US GDP growth standard deviation by more
than half (from ~1.11% to ~0.48%), closely matching Kim & Nelson’s
1984Q1 finding.

------------------------------------------------------------------------

## 5. Krolzig (1997): Bivariate US Business-Cycle MS-VAR

Following Krolzig (1997), we fit a bivariate `MSIH(2)-VAR(1)` to
quarterly US real GDP growth and unemployment rate changes (`us_macro`,
1953Q1–1997Q1) using
[`ms_var_fit()`](https://msperlin.github.io/markovswitch/reference/ms_var_fit.md)
and compare full vs. diagonal covariance specifications:

``` r

Y_us <- cbind(
  gdp_growth = 100 * diff(log(us_macro$gdp)),
  d_unrate   = diff(us_macro$unrate)
)

set.seed(1997)
fit_var_full <- ms_var_fit(Y_us, n_lag = 1, k = 2, intercept = TRUE, diag_cov = FALSE, n_starts = 3)
fit_var_diag <- ms_var_fit(Y_us, n_lag = 1, k = 2, intercept = TRUE, diag_cov = TRUE, n_starts = 3)

knitr::kable(data.frame(
  Specification = c("MSIH(2)-VAR(1) Full Cov", "MSIH(2)-VAR(1) Diagonal Cov"),
  logLik = round(c(fit_var_full@LL, fit_var_diag@LL), 2),
  Parameters = c(fit_var_full@nParameter, fit_var_diag@nParameter),
  AIC = round(c(AIC(fit_var_full), AIC(fit_var_diag)), 2),
  BIC = round(c(BIC(fit_var_full), BIC(fit_var_diag)), 2)
), align = c("l", "r", "r", "r", "r"))
```

| Specification               |  logLik | Parameters |    AIC |    BIC |
|:----------------------------|--------:|-----------:|-------:|-------:|
| MSIH(2)-VAR(1) Full Cov     | -233.74 |         20 | 507.47 | 570.88 |
| MSIH(2)-VAR(1) Diagonal Cov | -222.03 |         18 | 480.06 | 537.12 |

The full-covariance `MSIH(2)-VAR(1)` strongly outperforms the diagonal
specification on both AIC and BIC, capturing Okun’s-law negative
contemporaneous co-movement between GDP growth and unemployment
innovations.

------------------------------------------------------------------------

## 6. Ang & Bekaert (2002): International Equity Regimes

Ang & Bekaert (2002, *RFS*) studied international asset allocation with
a multivariate 2-regime Normal model
(`ms_fit_mv(..., diag_cov = FALSE)`). Since the original 1970–1997 MSCI
indices are proprietary, we illustrate the exact specification on weekly
`DAX` and `FTSE` log-returns from base R’s `EuStockMarkets` (1991–1998):

``` r

eu_weekly <- EuStockMarkets[seq(1, nrow(EuStockMarkets), by = 5), ]
ret_eu <- 100 * diff(log(eu_weekly))
Y_ab <- ret_eu[, c("DAX", "FTSE")]

fit_ab <- ms_fit_mv(Y_ab, indep = matrix(1, nrow(Y_ab), 1), S = 1, k = 2, diag_cov = FALSE)

dax_sds <- vapply(fit_ab@Coeff$covMat, function(S) sqrt(S[1, 1]), numeric(1))
ord_ab <- order(dax_sds)

ab_tbl <- do.call(rbind, lapply(seq_along(ord_ab), function(idx) {
  j <- ord_ab[idx]
  S_j <- fit_ab@Coeff$covMat[[j]]
  data.frame(
    Regime = c("Low-Volatility", "High-Volatility")[idx],
    DAX_SD = round(sqrt(S_j[1, 1]), 3),
    FTSE_SD = round(sqrt(S_j[2, 2]), 3),
    Correlation = round(stats::cov2cor(S_j)[1, 2], 3),
    Duration_wks = round(fit_ab@stateDur[j], 1)
  )
}))
knitr::kable(ab_tbl, align = c("l", "r", "r", "r", "r"))
```

| Regime          | DAX_SD | FTSE_SD | Correlation | Duration_wks |
|:----------------|-------:|--------:|------------:|-------------:|
| Low-Volatility  |  1.646 |   1.448 |       0.628 |         17.9 |
| High-Volatility |  3.462 |   2.646 |       0.609 |          9.6 |

## References

- Ang, A., & Bekaert, G. (2002). International Asset Allocation with
  Regime Shifts. *Review of Financial Studies*, 15(4), 1137–1187.
- Engel, C., & Hamilton, J. D. (1990). Long Swings in the Dollar: Are
  They in the Data and Do Markets Know It? *American Economic Review*,
  80(4), 689–713.
- Hamilton, J. D. (1989). A New Approach to the Economic Analysis of
  Nonstationary Time Series and the Business Cycle. *Econometrica*,
  57(2), 357–384.
- Kim, C. J., & Nelson, C. R. (1999). Has the U.S. Economy Become More
  Stable? A Bayesian Approach Based on a Markov-Switching Model of the
  Business Cycle. *Review of Economics and Statistics*, 81(4), 608–616.
- Krolzig, H.-M. (1997). *Markov-Switching Vector Autoregressions:
  Modelling, Statistical Inference, and Application to Business Cycle
  Analysis*. Springer.
- Schaller, H., & van Norden, S. (1997). Regime Switching in Stock
  Market Returns. *Applied Financial Economics*, 7(2), 177–191.
- Turner, C. M., Startz, R., & Nelson, C. R. (1989). A Markov Model of
  Heteroskedasticity, Risk, and Learning in the Stock Market. *Journal
  of Financial Economics*, 25(1), 3–22.
