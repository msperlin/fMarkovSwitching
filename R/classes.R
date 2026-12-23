#' S7 Class for Fitted Markov Switching Regression Models
#'
#' Represents the output of [ms_fit()].
#'
#' @param filtProb Numeric matrix (`nr x k`) of filtered state probabilities.
#' @param smoothProb Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.
#' @param predProb Optional numeric matrix (`nr x k`) of 1-step-ahead predicted
#'   state probabilities.
#' @param Coeff List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
#'   `P`, optionally `v` for Student-t, `K` for GED, and `tvtp` / `P_t` for TVTP).
#' @param condMean Numeric matrix (`nr x 1`) of fitted conditional means.
#' @param condStd Numeric matrix (`nr x 1`) of fitted conditional standard
#'   deviations (including between-regime variance via the Law of Total Variance).
#' @param Coeff_Std List of parameter standard errors matching `Coeff`.
#' @param LL Numeric scalar with the maximized log-likelihood.
#' @param k Integer number of regimes (`>= 2`).
#' @param paramVec Numeric vector of estimated raw parameters.
#' @param stateDur Numeric vector of length `k` giving expected regime durations.
#' @param nParameter Integer total number of estimated parameters.
#' @param sizeModel List describing model dimensions (`n_nS`, `n_S`, `nr`,
#'   `nIndep`, `S_S`, `S_nS`, `S`).
#' @param distrib Character scalar error distribution (`"Normal"`, `"t"`, or `"GED"`).
#' @param dep Optional numeric matrix (`nr x 1`) of dependent observations.
#' @param indep Optional numeric matrix (`nr x nIndep`) of independent variables.
#' @param vcov Optional numeric variance-covariance matrix of free parameters.
#' @param convergence Integer optimizer convergence code (`0L` indicates convergence).
#' @param std_method Character standard error estimator (`"hessian"`, `"opg"`, or `"sandwich"`).
#' @param optimizer Character optimization algorithm used (`"BFGS"`, `"Nelder-Mead"`,
#'   `"nlminb"`, `"EM"`, or `"EM-BFGS"`).
#' @param init_prob Initial state probability specification (`"ergodic"`, `"uniform"`,
#'   `"first"`, or numeric vector).
#' @param formula Optional model formula (when fitted via [ms_fit()]).
#' @param switching_formula Optional switching formula (when fitted via [ms_fit()]).
#' @param tvtp_formula Optional TVTP formula (when fitted via [ms_fit()]).
#' @param tvtp_indep Optional numeric matrix of TVTP covariates.
#' @param time_index Optional vector of observation timestamps (`Date`, `POSIXt`,
#'   or numeric time index) preserved for plotting and `augment()`.
#' @param call Optional matched function call preserved for `update()`.
#'
#' @return An S7 object of class `MS_Model`.
#' @keywords internal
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
    std_method = S7::new_property(S7::class_character, default = "hessian"),
    optimizer = S7::new_property(S7::class_character, default = "BFGS"),
    formula = S7::new_property(S7::class_any, default = NULL),
    switching_formula = S7::new_property(S7::class_any, default = NULL),
    predProb = S7::new_property(S7::class_any, default = NULL),
    init_prob = S7::new_property(S7::class_any, default = "ergodic"),
    tvtp_formula = S7::new_property(S7::class_any, default = NULL),
    tvtp_indep = S7::new_property(S7::class_any, default = NULL),
    time_index = S7::new_property(S7::class_any, default = NULL),
    call = S7::new_property(S7::class_any, default = NULL)
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
    }
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t", "GED", "sNormal", "st", "sGED"))) {
      return("`distrib` must be 'Normal', 't', 'GED', 'sNormal', 'st', or 'sGED'.")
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
#' Represents the output of [ms_simulate()].
#'
#' @param nr Integer number of simulated observations.
#' @param dep Numeric matrix (`nr x 1`) of simulated dependent observations.
#' @param indep Numeric matrix (`nr x nIndep`) of simulated explanatory variables.
#' @param Coeff List of true parameters used for simulation.
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param trueStates Numeric matrix (`nr x k`) of one-hot true regime indicators.
#' @param k Integer number of regimes (`>= 2`).
#' @param distrib Character scalar error distribution (`"Normal"`, `"t"`, or `"GED"`).
#'
#' @return An S7 object of class `MS_Simul`.
#' @keywords internal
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
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t", "GED", "sNormal", "st", "sGED"))) {
      return("`distrib` must be 'Normal', 't', 'GED', 'sNormal', 'st', or 'sGED'.")
    }
    if (!is.matrix(self@trueStates) || ncol(self@trueStates) != self@k) {
      return("`trueStates` must be a numeric matrix with `k` columns.")
    }
    NULL
  }
)

#' S7 Class for `MS_Model` Summaries
#'
#' Returned by `summary()` on an [MS_Model] or [MS_MV_Model] object.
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
#' @keywords internal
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

#' S7 Class for Multivariate Markov Switching Regression & MS-VAR Models
#'
#' Represents the output of [ms_fit_mv()] or [ms_var_fit()] (when `ncol(dep) > 1`).
#'
#' @param filtProb Numeric matrix (`nr x k`) of filtered state probabilities.
#' @param smoothProb Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.
#' @param predProb Optional numeric matrix (`nr x k`) of 1-step-ahead predicted
#'   state probabilities.
#' @param Coeff List of estimated parameters (`indep_nS` list, `indep_S` list,
#'   `covMat` list of `k` covariance matrices, and `P`).
#' @param Coeff_Std List of Delta-method parameter standard errors matching `Coeff`.
#' @param condMean Numeric matrix (`nr x nEq`) of fitted conditional means.
#' @param condStd Numeric matrix (`nr x nEq`) of fitted conditional standard
#'   deviations (including between-regime variance).
#' @param LL Numeric scalar maximized log-likelihood.
#' @param k Integer number of regimes (`>= 2`).
#' @param nEq Integer number of dependent equations (`>= 2`).
#' @param paramVec Numeric vector of estimated unconstrained parameters.
#' @param stateDur Numeric vector of expected regime durations.
#' @param nParameter Integer total number of estimated parameters.
#' @param sizeModel List of model dimensions and metadata.
#' @param dep Numeric matrix (`nr x nEq`) of dependent observations.
#' @param indep List of `nEq` regressor matrices.
#' @param vcov Optional variance-covariance matrix of free unconstrained parameters.
#' @param convergence Integer optimizer convergence code.
#' @param diag_cov Logical indicating diagonal (`TRUE`) or full (`FALSE`) regime covariances.
#' @param std_method Character SE method (`"hessian"`, `"opg"`, or `"sandwich"`).
#' @param optimizer Character optimizer name.
#' @param init_prob Initial state probability specification.
#' @param time_index Optional vector of observation timestamps (`Date`, `POSIXt`,
#'   or numeric time index).
#' @param distrib Character scalar error distribution (`"Normal"` or `"t"`).
#' @param tvtp_indep Optional numeric matrix of TVTP covariates.
#' @param call Optional matched function call preserved for `update()`.
#'
#' @return An S7 object of class `MS_MV_Model`.
#' @keywords internal
MS_MV_Model <- S7::new_class(
  "MS_MV_Model",
  properties = list(
    filtProb = S7::class_numeric,
    smoothProb = S7::class_numeric,
    Coeff = S7::class_list,
    condMean = S7::class_numeric,
    condStd = S7::class_numeric,
    LL = S7::class_numeric,
    k = S7::class_numeric,
    nEq = S7::class_numeric,
    paramVec = S7::class_numeric,
    stateDur = S7::class_numeric,
    nParameter = S7::class_numeric,
    sizeModel = S7::class_list,
    dep = S7::class_numeric,
    indep = S7::class_list,
    vcov = S7::new_property(S7::class_any, default = NULL),
    convergence = S7::new_property(S7::class_numeric, default = 0),
    diag_cov = S7::new_property(S7::class_logical, default = TRUE),
    std_method = S7::new_property(S7::class_character, default = "hessian"),
    optimizer = S7::new_property(S7::class_character, default = "BFGS"),
    predProb = S7::new_property(S7::class_any, default = NULL),
    Coeff_Std = S7::new_property(S7::class_list, default = list()),
    init_prob = S7::new_property(S7::class_any, default = "ergodic"),
    time_index = S7::new_property(S7::class_any, default = NULL),
    distrib = S7::new_property(S7::class_character, default = "Normal"),
    tvtp_indep = S7::new_property(S7::class_any, default = NULL),
    call = S7::new_property(S7::class_any, default = NULL)
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
    }
    if (length(self@nEq) != 1L || self@nEq < 2) {
      return("`nEq` must be a single integer >= 2.")
    }
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t"))) {
      return("`distrib` must be 'Normal' or 't'.")
    }
    if (!is.matrix(self@filtProb) || ncol(self@filtProb) != self@k) {
      return("`filtProb` must be a numeric matrix with `k` columns.")
    }
    NULL
  }
)

#' S7 Class for Simulated Multivariate Markov Switching Processes
#'
#' Represents the output of [ms_simulate()] for multivariate models.
#'
#' @param nr Integer number of simulated observations.
#' @param dep Numeric matrix (`nr x nEq`) of simulated dependent series.
#' @param indep List of `nEq` regressor matrices.
#' @param Coeff List of true parameters used for simulation.
#' @param S List of `nEq` switching indicator vectors.
#' @param trueStates Numeric matrix (`nr x k`) of one-hot true regime indicators.
#' @param k Integer number of regimes.
#' @param nEq Integer number of equations.
#'
#' @return An S7 object of class `MS_MV_Simul`.
#' @keywords internal
MS_MV_Simul <- S7::new_class(
  "MS_MV_Simul",
  properties = list(
    nr = S7::class_numeric,
    dep = S7::class_numeric,
    indep = S7::class_list,
    Coeff = S7::class_list,
    S = S7::class_list,
    trueStates = S7::class_numeric,
    k = S7::class_numeric,
    nEq = S7::class_numeric
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
    }
    if (length(self@nEq) != 1L || self@nEq < 2) {
      return("`nEq` must be a single integer >= 2.")
    }
    NULL
  }
)
