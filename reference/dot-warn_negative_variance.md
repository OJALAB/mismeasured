# Warn about negative jackknife variance estimates

The SIMEX jackknife extrapolates a difference of two variances and can
fall below zero. Such an estimate carries no information on the standard
error; it is reported as `NA`, not as 0.

## Usage

``` r
.warn_negative_variance(V)
```
