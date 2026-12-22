# Sample Explanatory Variables Matrix

A numeric matrix with 1000 rows and 3 columns representing explanatory
variables (an intercept column `consVec` and two covariates) paired with
[dep](https://msperlin.github.io/fMarkovSwitching/reference/dep.md).

## Usage

``` r
indep
```

## Format

A numeric matrix with 1000 rows and 3 columns.

## Source

Simulated data bundled with `fMarkovSwitching`.

## Examples

``` r
data(indep)
str(indep)
#>  num [1:1000, 1:3] 1 1 1 1 1 1 1 1 1 1 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : NULL
#>   ..$ : chr [1:3] "consVec" "" ""
```
