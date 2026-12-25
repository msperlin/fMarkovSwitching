#' @keywords internal
#' @useDynLib markovswitch, .registration = TRUE
#' @import S7
#' @importFrom cli cli_abort cli_warn
#' @importFrom grDevices hcl.colors
#' @importFrom graphics abline legend lines matplot par plot points title
#' @importFrom stats AIC BIC Box.test anova coef complete.cases confint cov dt
#'   dnorm fitted formula ks.test lm lm.fit logLik model.frame model.matrix
#'   model.response nlminb nobs optim optimHess pchisq pgamma pnorm predict pt
#'   qnorm quantile rchisq residuals rgamma rnorm rt runif sd setNames sigma
#'   simulate terms time uniroot update update.formula var vcov
#' @importFrom utils capture.output modifyList
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
}

utils::globalVariables("density")

#' Sample Dependent Variable Time Series
#'
#' A simulated numeric vector of length 1000 representing a dependent time series
#' for demonstrating Markov switching regression models.
#'
#' @format A numeric vector of length 1000.
#' @source Simulated data bundled with `markovswitch`.
#' @examples
#' data(dep)
#' str(dep)
"dep"

#' Sample Explanatory Variables Matrix
#'
#' A numeric matrix with 1000 rows and 3 columns representing explanatory
#' variables (an intercept column `consVec` and two covariates) paired with
#' [dep].
#'
#' @format A numeric matrix with 1000 rows and 3 columns.
#' @source Simulated data bundled with `markovswitch`.
#' @examples
#' data(indep)
#' str(indep)
"indep"

#' Hamilton (1989) Quarterly US Real GNP Series
#'
#' Quarterly US real GNP levels (136 observations, 1951Q1--1984Q4) used in
#' Hamilton's (1989) classic Markov switching business-cycle model.
#'
#' @format A numeric vector of length 136.
#' @source Hamilton, J. D. (1989). A New Approach to the Economic Analysis of
#'   Nonstationary Time Series and the Business Cycle. *Econometrica*, 57(2),
#'   357--384.
#' @examples
#' data(gnp_hamilton)
#' gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
#' summary(gnp_growth)
"gnp_hamilton"

#' Engel & Hamilton (1990) Quarterly Exchange Rates (1973--1988)
#'
#' Quarterly USD exchange rates (USD per unit of foreign currency) for the
#' German Mark (`dem`), French Franc (`frf`), and British Pound (`gbp`) from
#' 1973Q2 to 1988Q1 (60 observations), sourced from Federal Reserve Board H.10
#' series (`EXGEUS`, `EXFRUS`, `EXUSUK`) via FRED.
#'
#' @format A data frame with 60 rows and 4 columns: `date`, `dem`, `frf`, `gbp`.
#' @source Federal Reserve Economic Data (FRED); Engel, C., & Hamilton, J. D.
#'   (1990). Long Swings in the Dollar: Are They in the Data and Do Markets Know
#'   It? *American Economic Review*, 80(4), 689--713.
#' @examples
#' data(fx_engel_hamilton)
#' head(fx_engel_hamilton)
"fx_engel_hamilton"

#' Quarterly US Real GDP and Unemployment Rate (1952Q4--1997Q1)
#'
#' Quarterly US real GDP (`gdp`, billions of chained dollars, FRED `GDPC1`) and
#' civilian unemployment rate (`unrate`, percent, FRED `UNRATE`) covering the
#' Kim & Nelson (1999) and Krolzig (1997) post-war sample period.
#'
#' @format A data frame with 178 rows and 3 columns: `date`, `gdp`, `unrate`.
#' @source Bureau of Economic Analysis and Bureau of Labor Statistics via FRED.
#' @examples
#' data(us_macro)
#' head(us_macro)
"us_macro"

#' Monthly S&P 500 Index and Log-Returns (1950--1989)
#'
#' End-of-month S&P 500 closing levels (`close`) and monthly percentage
#' log-returns (`ret`) from February 1950 to December 1989 (479 observations),
#' covering the post-war equity sample studied by Turner, Startz & Nelson (1989)
#' and Schaller & van Norden (1997).
#'
#' @format A data frame with 479 rows and 3 columns: `date`, `close`, `ret`.
#' @source S&P 500 historical index data (aggregated monthly from `gt::sp500`).
#' @examples
#' data(sp500_monthly)
#' summary(sp500_monthly$ret)
"sp500_monthly"
