# Regime Classification Measure (RCM)

Computes the Ang & Bekaert (2002) Regime Classification Measure (RCM) to
evaluate how sharply a Markov switching model separates regimes:
\$\$\text{RCM} = 100 \cdot k^k \cdot \frac{1}{T} \sum\_{t=1}^T
\prod\_{j=1}^k p\_{t,j}\$\$ Values near `0` indicate sharp regime
classification; values near `100` indicate uninformative (uniform)
regime probabilities.

## Usage

``` r
ms_rcm(object, type = c("smooth", "filtered"))
```

## Arguments

- object:

  An
  [MS_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_Model.md)
  or
  [MS_MV_Model](https://msperlin.github.io/fMarkovSwitching/reference/MS_MV_Model.md)
  object.

- type:

  Which state probabilities to evaluate: `"smooth"` (default) or
  `"filtered"`.

## Value

A numeric scalar in `[0, 100]`.

## Examples

``` r
data(dep)
data(indep)
fit <- ms_fit_matrix(dep[1:150], indep[1:150, ], S = c(1, 0, 0), k = 2)
ms_rcm(fit)
#> [1] 51.30887
```
