# Methods for `MS_Simul` Objects

Standard S7 methods for printing, inspecting dimensions, and plotting
simulated
[MS_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_Simul.md)
objects.

## Arguments

- x:

  An
  [MS_Simul](https://msperlin.github.io/fMarkovSwitching/reference/MS_Simul.md)
  object.

- ...:

  Additional arguments (currently unused).

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) return `x`
  invisibly.

- [`dim()`](https://rdrr.io/r/base/dim.html) returns an integer vector
  `c(nr, ncol(indep))`.

- `autoplot()` returns a `ggplot2` object.
