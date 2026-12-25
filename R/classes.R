#' Abstract S7 Base Class for Fitted Markov Switching Models
#'
#' Shared parent class for [MS_Model] and [MS_MV_Model], holding properties
#' common to univariate and multivariate Markov switching models.
#'
#' @keywords internal
MS_BaseModel <- S7::new_class(
  "MS_BaseModel",
  abstract = TRUE,
  properties = list(
    filtProb = S7::class_numeric,
    smoothProb = S7::class_numeric,
    Coeff = S7::class_list,
    condMean = S7::class_numeric,
    condStd = S7::class_numeric,
    Coeff_Std = S7::new_property(S7::class_list, default = list()),
    LL = S7::class_numeric,
    k = S7::class_numeric,
    paramVec = S7::class_numeric,
    stateDur = S7::class_numeric,
    nParameter = S7::class_numeric,
    sizeModel = S7::class_list,
    distrib = S7::new_property(S7::class_character, default = "Normal"),
    vcov = S7::new_property(NULL | S7::class_numeric, default = NULL),
    convergence = S7::new_property(S7::class_numeric, default = 0),
    std_method = S7::new_property(S7::class_character, default = "hessian"),
    optimizer = S7::new_property(S7::class_character, default = "BFGS"),
    predProb = S7::new_property(NULL | S7::class_numeric, default = NULL),
    init_prob = S7::new_property(S7::class_character | S7::class_numeric, default = "ergodic"),
    tvtp_indep = S7::new_property(NULL | S7::class_numeric, default = NULL),
    time_index = S7::new_property(S7::class_any, default = NULL),
    call = S7::new_property(NULL | S7::class_call, default = NULL)
  ),
  validator = function(self) {
    if (length(self@k) != 1L || self@k < 2) {
      return("`k` must be a single integer >= 2.")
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

#' S7 Class for Fitted Univariate Markov Switching Regression Models
#'
#' Represents a fitted univariate Markov switching regression or MS-AR model
#' returned by [ms_fit()] or [ms_var_fit()]. Inherits from `MS_BaseModel`.
#'
#' @param filtProb Numeric matrix (`nr x k`) of filtered state probabilities.
#' @param smoothProb Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.
#' @param predProb Optional numeric matrix (`nr x k`) of 1-step-ahead predicted
#'   state probabilities.
#' @param Coeff List of estimated model parameters (`sigma`, `indep_nS`, `indep_S`,
#'   `P`, optionally `v` for Student-t, `K` for GED, `skew` for skewed
#'   distributions, and `tvtp` / `P_t` for TVTP).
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
#' @param distrib Character scalar error distribution (`"Normal"`, `"t"`, `"GED"`,
#'   `"sNormal"`, `"st"`, or `"sGED"`).
#' @param dep Optional numeric matrix (`nr x 1`) of dependent observations.
#' @param indep Optional numeric matrix (`nr x nIndep`) of independent variables.
#' @param vcov Optional numeric variance-covariance matrix of free unconstrained
#'   parameters.
#' @param convergence Integer optimizer convergence code (`0L` indicates convergence).
#' @param std_method Character standard error estimator (`"hessian"`, `"opg"`, or
#'   `"sandwich"`).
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
#' @seealso [ms_fit()], [ms_var_fit()], [MS_Model-methods], [MS_MV_Model],
#'   [ms_probs()], [ms_transition()], [ms_durations()], [ms_params()]
#' @export
MS_Model <- S7::new_class(
  "MS_Model",
  parent = MS_BaseModel,
  properties = list(
    dep = S7::new_property(NULL | S7::class_numeric, default = NULL),
    indep = S7::new_property(NULL | S7::class_numeric, default = NULL),
    formula = S7::new_property(NULL | S7::class_formula, default = NULL),
    switching_formula = S7::new_property(NULL | S7::class_formula, default = NULL),
    tvtp_formula = S7::new_property(NULL | S7::class_formula, default = NULL)
  ),
  validator = function(self) {
    valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
    if (length(self@distrib) != 1L || !(self@distrib %in% valid_dists)) {
      return("`distrib` must be 'Normal', 't', 'GED', 'sNormal', 'st', or 'sGED'.")
    }
    NULL
  }
)

#' S7 Class for Simulated Univariate Markov Switching Processes
#'
#' Represents the output of [ms_simulate()] for univariate models.
#'
#' @param nr Integer number of simulated observations.
#' @param dep Numeric matrix (`nr x 1`) of simulated dependent observations.
#' @param indep Numeric matrix (`nr x nIndep`) of simulated explanatory variables.
#' @param Coeff List of true parameters used for simulation.
#' @param S Numeric/integer indicator vector (`1` = switching, `0` = non-switching).
#' @param trueStates Numeric matrix (`nr x k`) of one-hot true regime indicators.
#' @param k Integer number of regimes (`>= 2`).
#' @param distrib Character scalar error distribution (`"Normal"`, `"t"`, `"GED"`,
#'   `"sNormal"`, `"st"`, or `"sGED"`).
#'
#' @return An S7 object of class `MS_Simul`.
#' @seealso [ms_simulate()], [MS_Simul-methods], [MS_MV_Simul], [MS_Model]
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
    valid_dists <- c("Normal", "t", "GED", "sNormal", "st", "sGED")
    if (length(self@distrib) != 1L || !(self@distrib %in% valid_dists)) {
      return("`distrib` must be 'Normal', 't', 'GED', 'sNormal', 'st', or 'sGED'.")
    }
    if (!is.matrix(self@trueStates) || ncol(self@trueStates) != self@k) {
      return("`trueStates` must be a numeric matrix with `k` columns.")
    }
    NULL
  }
)

#' S7 Class for `MS_Model` and `MS_MV_Model` Summaries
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
#' @param RCM Numeric scalar Regime Classification Measure.
#' @param optimizer Character optimization algorithm used.
#' @param std_method Character standard error estimator used.
#' @param sizeModel List of model dimension metadata.
#' @param col_names Optional character vector of univariate predictor names.
#' @param indep_names Optional list of per-equation predictor names (multivariate).
#' @param nEq Integer number of equations (`1` for univariate).
#' @param diag_cov Logical indicating diagonal vs. full covariance (multivariate).
#' @param is_mv Logical indicating whether the summarized model is multivariate.
#' @param call Optional matched function call.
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
    stateDur = S7::class_numeric,
    RCM = S7::new_property(S7::class_numeric, default = NA_real_),
    optimizer = S7::new_property(S7::class_character, default = "BFGS"),
    std_method = S7::new_property(S7::class_character, default = "hessian"),
    sizeModel = S7::new_property(S7::class_list, default = list()),
    col_names = S7::new_property(NULL | S7::class_character, default = NULL),
    indep_names = S7::new_property(NULL | S7::class_list, default = NULL),
    nEq = S7::new_property(S7::class_numeric, default = 1),
    diag_cov = S7::new_property(S7::class_logical, default = TRUE),
    is_mv = S7::new_property(S7::class_logical, default = FALSE),
    call = S7::new_property(NULL | S7::class_call, default = NULL)
  )
)

#' S7 Class for Multivariate Markov Switching Regression & MS-VAR Models
#'
#' Represents the output of [ms_fit_mv()] or [ms_var_fit()] (when `ncol(dep) > 1`).
#' Inherits from `MS_BaseModel`.
#'
#' @param filtProb Numeric matrix (`nr x k`) of filtered state probabilities.
#' @param smoothProb Numeric matrix (`nr x k`) of Kim-smoothed state probabilities.
#' @param predProb Optional numeric matrix (`nr x k`) of 1-step-ahead predicted
#'   state probabilities.
#' @param Coeff List of estimated parameters (`indep_nS` list, `indep_S` list,
#'   `covMat` list of `k` covariance matrices, optionally `v` for MV Student-t,
#'   and `P` or `tvtp` / `P_t`).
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
#' @param diag_cov Logical indicating diagonal (`TRUE`) or full (`FALSE`) regime
#'   covariances.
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
#' @seealso [ms_fit_mv()], [ms_var_fit()], [MS_MV-methods], [MS_Model],
#'   [ms_probs()], [ms_transition()], [ms_durations()], [ms_params()]
#' @export
MS_MV_Model <- S7::new_class(
  "MS_MV_Model",
  parent = MS_BaseModel,
  properties = list(
    nEq = S7::class_numeric,
    dep = S7::class_numeric,
    indep = S7::class_list,
    diag_cov = S7::new_property(S7::class_logical, default = TRUE)
  ),
  validator = function(self) {
    if (length(self@nEq) != 1L || self@nEq < 2) {
      return("`nEq` must be a single integer >= 2.")
    }
    if (length(self@distrib) != 1L || !(self@distrib %in% c("Normal", "t"))) {
      return("`distrib` must be 'Normal' or 't'.")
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
#' @seealso [ms_simulate()], [MS_MV-methods], [MS_Simul], [MS_MV_Model]
#' @export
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
