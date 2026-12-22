# Methods for `MS_MV_Model` and `MS_MV_Simul` Objects

Standard S7 methods for multivariate Markov switching models and
simulations.

## Arguments

- x, object:

  An
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  or
  [MS_MV_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Simul.md)
  object.

- newdata:

  Optional list of matrices (or single matrix) of new explanatory
  variables. May be omitted for MS-VAR models fitted with
  [`ms_var_fit()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_var_fit.md).

- n_ahead:

  Integer forecast horizon (default `1L`).

- type:

  For [`fitted()`](https://rdrr.io/r/stats/fitted.values.html):
  `"filtered"`, `"predicted"`, or `"smoothed"`. For
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): `"response"`,
  `"predicted"`, or `"standardized"`. For `autoplot()`: `"smooth"` or
  `"filtered"`.

- ...:

  Additional arguments passed to underlying methods.
