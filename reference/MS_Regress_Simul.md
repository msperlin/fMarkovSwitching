# Simulate a Markov Switching Regression Process (Legacy Interface)

Backward-compatible wrapper around
[`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md).

## Usage

``` r
MS_Regress_Simul(nr, Coeff, k, distrib = "Normal")
```

## Arguments

- nr:

  Positive integer number of observations.

- Coeff:

  List of true parameters (see
  [`ms_simulate()`](https://msperlin.github.io/fMarkovSwitching/reference/ms_simulate.md)).

- k:

  Integer number of regimes (`>= 2`).

- distrib:

  Error distribution: `"Normal"`, `"t"`, or `"GED"`.

## Value

An S7 object of class
[MS_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_Simul.md).
