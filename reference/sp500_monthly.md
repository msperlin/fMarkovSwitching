# Monthly S&P 500 Index and Log-Returns (1950–1989)

End-of-month S&P 500 closing levels (`close`) and monthly percentage
log-returns (`ret`) from February 1950 to December 1989 (479
observations), covering the post-war equity sample studied by Turner,
Startz & Nelson (1989) and Schaller & van Norden (1997).

## Usage

``` r
sp500_monthly
```

## Format

A data frame with 479 rows and 3 columns: `date`, `close`, `ret`.

## Source

S&P 500 historical index data (aggregated monthly from `gt::sp500`).

## Examples

``` r
data(sp500_monthly)
summary(sp500_monthly$ret)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -24.5428  -1.6924   0.8045   0.6329   3.4850  15.1043 
```
