# Hamilton (1989) Quarterly US Real GNP Series

Quarterly US real GNP levels (136 observations, 1951Q1–1984Q4) used in
Hamilton's (1989) classic Markov switching business-cycle model.

## Usage

``` r
gnp_hamilton
```

## Format

A numeric vector of length 136.

## Source

Hamilton, J. D. (1989). A New Approach to the Economic Analysis of
Nonstationary Time Series and the Business Cycle. *Econometrica*, 57(2),
357–384.

## Examples

``` r
data(gnp_hamilton)
gnp_growth <- diff(gnp_hamilton) / gnp_hamilton[-length(gnp_hamilton)]
summary(gnp_growth)
#>       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#> -0.0236284  0.0003483  0.0089472  0.0075310  0.0143564  0.0315842 
```
