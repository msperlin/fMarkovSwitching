# S7 Class for Simulated Univariate Markov Switching Processes

Represents the output of
[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md)
for univariate models.

## Usage

``` r
MS_Simul(
  nr = integer(0),
  dep = integer(0),
  indep = integer(0),
  Coeff = list(),
  S = integer(0),
  trueStates = integer(0),
  k = integer(0),
  distrib = character(0)
)
```

## Arguments

- nr:

  Integer number of simulated observations.

- dep:

  Numeric matrix (`nr x 1`) of simulated dependent observations.

- indep:

  Numeric matrix (`nr x nIndep`) of simulated explanatory variables.

- Coeff:

  List of true parameters used for simulation.

- S:

  Numeric/integer indicator vector (`1` = switching, `0` =
  non-switching).

- trueStates:

  Numeric matrix (`nr x k`) of one-hot true regime indicators.

- k:

  Integer number of regimes (`>= 2`).

- distrib:

  Character scalar error distribution (`"Normal"`, `"t"`, `"GED"`,
  `"sNormal"`, `"st"`, or `"sGED"`).

## Value

An S7 object of class `MS_Simul`.

## See also

[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md),
[MS_Simul-methods](https://msperlin.github.io/markovswitch/reference/MS_Simul-methods.md),
[MS_MV_Simul](https://msperlin.github.io/markovswitch/reference/MS_MV_Simul.md),
[MS_Model](https://msperlin.github.io/markovswitch/reference/MS_Model.md)
