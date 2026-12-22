# Quarterly US Real GDP and Unemployment Rate (1952Q4–1997Q1)

Quarterly US real GDP (`gdp`, billions of chained dollars, FRED `GDPC1`)
and civilian unemployment rate (`unrate`, percent, FRED `UNRATE`)
covering the Kim & Nelson (1999) and Krolzig (1997) post-war sample
period.

## Usage

``` r
us_macro
```

## Format

A data frame with 178 rows and 3 columns: `date`, `gdp`, `unrate`.

## Source

Bureau of Economic Analysis and Bureau of Labor Statistics via FRED.

## Examples

``` r
data(us_macro)
head(us_macro)
#>         date      gdp unrate
#> 1 1952-10-01 2843.941    3.0
#> 2 1953-01-01 2896.811    2.9
#> 3 1953-04-01 2919.206    2.7
#> 4 1953-07-01 2902.785    2.6
#> 5 1953-10-01 2858.845    3.1
#> 6 1954-01-01 2845.192    4.9
```
