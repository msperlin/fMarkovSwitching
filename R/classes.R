#' S7 Class for Fitted Markov Switching Regression Models
#'
#' Represents the output of [ms_fit()] or [MS_Regress_Fit()].
#'
#' @param filtProb Numeric matrix (`nr x k`) of filtered state probabilities.
#' @param smoothProb Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.
#' @param Coeff List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
#'   `P`, and `v` for Student-t models).
#' @param condMean Numeric matrix (`nr x 1`) of fitted conditional means.
#' @param condStd Numeric matrix (`nr x 1`) of fitted conditional standard deviations.
#' @param Coeff_Std List of parameter standard errors matching `Coeff`.
#' @param LL Numeric scalar with the maximized log-likelihood.
#' @param k Integer number of regimes (`>= 2`).
#' @param paramVec Numeric vector of estimated raw parameters.
#' @param stateDur Numeric vector of length `k` giving expected regime durations.
#' @param nParameter Integer total number of estimated parameters.
#' @param sizeModel List describing model dimensions (`n_nS`, `n_S`, `nr`,
#'   `nIndep`, `S_S`, `S_nS`, `S`).
#' @param distrib Character scalar error distribution (`"Normal"` or `"t"`).
#' @param dep Optional numeric matrix (`nr x 1`) of dependent observations.
#' @param indep Optional numeric matrix (`nr x nIndep`) of independent variables.
#' @param vcov Optional numeric variance-covariance matrix of raw parameters.
#' @param convergence Integer optimizer convergence code (`0L` indicates convergence).
#' @param formula Optional model formula (when fitted via [ms_fit()]).
#' @param switching_formula Optional switching formula (when fitted via [ms_fit()]).
#'
#' @return An S7 object of class `MS_Model`.
#' @export
MS_Model <- S7::new_class(
  "MS_Model",
  properties = list(
    filtProb = S7::class_numeric,
    smoothProb = S7::class_numeric,
    Coeff = S7::class_list,
    condMean = S7::class_numeric,
    condStd = S7::class_numeric,
    Coeff_Std = S7::class_list,
    LL = S7::class_numeric,
    k = S7::class_numeric,
    paramVec = S7::class_numeric,
    stateDur = S7::class_numeric,
    nParameter = S7::class_numeric,
    sizeModel = S7::class_list,
    distrib = S7::class_character,
    dep = S7::new_property(S7::class_any, default = NULL),
    indep = S7::new_property(S7::class_any, default = NULL),
    vcov = S7::new_property(S7::class_any, default = NULL),
    convergence = S7::new_property(S7::class_numeric, default = 0),
    formula = S7::new_property(S7::class_any, default = NULL),
    switching_formula = S7::new_property(S7::class_any, default = NULL)
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
    }
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t"))) {
      return("`distrib` must be either 'Normal' or 't'.")
    }
    if (!is.matrix(self@filtProb) || ncol(self@filtProb) != self@k) {
      return("`filtProb` must be a numeric matrix with `k` columns.")
    }
    if (!is.matrix(self@smoothProb) || ncol(self@smoothProb) != self@k) {
      return("`smoothProb` must be a numeric matrix with `k` columns.")
    }
    NULL
  }
)

#' S7 Class for Simulated Markov Switching Processes
#'
#' Represents the output of [ms_simulate()] or [MS_Regress_Simul()].
#'
#' @param nr Integer number of simulated observations.
#' @param dep Numeric matrix (`nr x 1`) of simulated dependent observations.
#' @param indep Numeric matrix (`nr x nIndep`) of simulated explanatory variables.
#' @param Coeff List of true parameters used for simulation.
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param trueStates Numeric matrix (`nr x k`) of one-hot true regime indicators.
#' @param k Integer number of regimes (`>= 2`).
#' @param distrib Character scalar error distribution (`"Normal"` or `"t"`).
#'
#' @return An S7 object of class `MS_Simul`.
#' @export
MS_Simul <- S7::new_class(
  "MS_Simul",
  properties = list(
    nr = S7::class_numeric,
    dep = S7::class_numeric,
    indep = S7::class_numeric,
    Coeff = S7::class_list,
    S = S7::class_numeric,
    trueStates = S7::class_numeric,
    k = S7::class_numeric,
    distrib = S7::class_character
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
    }
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t"))) {
      return("`distrib` must be either 'Normal' or 't'.")
    }
    if (!is.matrix(self@trueStates) || ncol(self@trueStates) != self@k) {
      return("`trueStates` must be a numeric matrix with `k` columns.")
    }
    NULL
  }
)

#' S7 Class for `MS_Model` Summaries
#'
#' Returned by `summary()` on an [MS_Model] object.
#'
#' @param logLik Numeric scalar log-likelihood.
#' @param AIC Numeric scalar Akaike Information Criterion.
#' @param BIC Numeric scalar Bayesian Information Criterion.
#' @param k Integer number of regimes.
#' @param nobs Integer number of observations.
#' @param nParameter Integer number of estimated parameters.
#' @param distrib Character scalar error distribution.
#' @param convergence Integer optimizer convergence code.
#' @param Coeff List of estimated coefficients.
#' @param Coeff_Std List of coefficient standard errors.
#' @param stateDur Numeric vector of expected regime durations.
#'
#' @return An S7 object of class `MS_Model_Summary`.
#' @export
MS_Model_Summary <- S7::new_class(
  "MS_Model_Summary",
  properties = list(
    logLik = S7::class_numeric,
    AIC = S7::class_numeric,
    BIC = S7::class_numeric,
    k = S7::class_numeric,
    nobs = S7::class_numeric,
    nParameter = S7::class_numeric,
    distrib = S7::class_character,
    convergence = S7::class_numeric,
    Coeff = S7::class_list,
    Coeff_Std = S7::class_list,
    stateDur = S7::class_numeric
  )
)
