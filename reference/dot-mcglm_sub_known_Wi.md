# Rows of the predictive matrix for a SUB fit with known probabilities

`estfun()` and `bread()` return the SUB estimating functions conditional
on known \\(\Pi, \pi_z)\\. With a validation sample the solved equation
differs on validated rows and the probabilities are estimated, so the
stacked covariance from [`vcov()`](https://rdrr.io/r/stats/vcov.html)
must be used.

## Usage

``` r
.mcglm_sub_known_Wi(x)
```
