#' @keywords internal
#' @useDynLib fMarkovSwitching, .registration = TRUE
#' @import S7
#' @importFrom cli cli_abort cli_warn
#' @importFrom grDevices colors
#' @importFrom graphics legend matplot par plot title
#' @importFrom stats AIC BIC coef dt dnorm fitted lm logLik model.frame
#'   model.matrix model.response optim optimHess predict pt residuals rnorm rt
#'   runif sd terms vcov
#' @importFrom utils capture.output modifyList
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
}

#' Sample Dependent Variable Time Series
#'
#' A simulated numeric vector of length 1000 representing a dependent time series
#' for demonstrating Markov switching regression models.
#'
#' @format A numeric vector of length 1000.
#' @source Simulated data bundled with `fMarkovSwitching`.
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
#' @source Simulated data bundled with `fMarkovSwitching`.
#' @examples
#' data(indep)
#' str(indep)
"indep"
