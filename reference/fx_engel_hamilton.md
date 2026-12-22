# Engel & Hamilton (1990) Quarterly Exchange Rates (1973–1988)

Quarterly USD exchange rates (USD per unit of foreign currency) for the
German Mark (`dem`), French Franc (`frf`), and British Pound (`gbp`)
from 1973Q2 to 1988Q1 (60 observations), sourced from Federal Reserve
Board H.10 series (`EXGEUS`, `EXFRUS`, `EXUSUK`) via FRED.

## Usage

``` r
fx_engel_hamilton
```

## Format

A data frame with 60 rows and 4 columns: `date`, `dem`, `frf`, `gbp`.

## Source

Federal Reserve Economic Data (FRED); Engel, C., & Hamilton, J. D.
(1990). Long Swings in the Dollar: Are They in the Data and Do Markets
Know It? *American Economic Review*, 80(4), 689–713.

## Examples

``` r
data(fx_engel_hamilton)
head(fx_engel_hamilton)
#>         date       dem       frf    gbp
#> 1 1973-06-01 0.3876570 0.2346867 2.5762
#> 2 1973-09-01 0.4124392 0.2346481 2.4183
#> 3 1973-12-01 0.3762652 0.2175284 2.3174
#> 4 1974-03-01 0.3819418 0.2074043 2.3406
#> 5 1974-06-01 0.3959926 0.2040733 2.3902
#> 6 1974-09-01 0.3757986 0.2083030 2.3165
```
