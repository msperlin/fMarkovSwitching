# Methods for `MS_Simul` Objects

Standard S7 methods for printing, inspecting dimensions, and plotting
simulated
[MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md)
objects.

## Arguments

- x, object:

  An
  [MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md)
  object.

- ...:

  Additional arguments (currently unused).

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) return `x`
  invisibly.

- [`dim()`](https://rdrr.io/r/base/dim.html) returns a named numeric
  vector `c(nr, nIndep, k)`.

- `autoplot()` returns a `ggplot2` object.

## See also

[`ms_simulate()`](https://msperlin.github.io/markovswitch/reference/ms_simulate.md),
[MS_Simul](https://msperlin.github.io/markovswitch/reference/MS_Simul.md),
[MS_Model-methods](https://msperlin.github.io/markovswitch/reference/MS_Model-methods.md)
