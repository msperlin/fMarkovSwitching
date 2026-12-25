# S7 Class for Simulated Multivariate Markov Switching Processes

Represents the output of
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)
for multivariate models.

## Usage

``` r
MS_MV_Simul(
  nr = integer(0),
  dep = integer(0),
  indep = list(),
  Coeff = list(),
  S = list(),
  trueStates = integer(0),
  k = integer(0),
  nEq = integer(0)
)
```

## Arguments

- nr:

  Integer number of simulated observations.

- dep:

  Numeric matrix (`nr x nEq`) of simulated dependent series.

- indep:

  List of `nEq` regressor matrices.

- Coeff:

  List of true parameters used for simulation.

- S:

  List of `nEq` switching indicator vectors.

- trueStates:

  Numeric matrix (`nr x k`) of one-hot true regime indicators.

- k:

  Integer number of regimes.

- nEq:

  Integer number of equations.

## Value

An S7 object of class `MS_MV_Simul`.

## See also

[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md),
[MS_MV-methods](https://msperlin.github.io/markovswitch/reference/MS_MV-methods.md),
[MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md),
[MS_MV_Model](https://msperlin.github.io/markovswitch/reference/MS_MV_Model.md)
