# Method for estfun() and bread(): the one given, or the default method of coef() and vcov()

The default must be the estimator that
[`coef()`](https://rdrr.io/r/stats/coef.html) returns: falling back on
another fitted method would pair one estimator's coefficients with
another's sandwich in `sandwich::sandwich(fit)` or
`lmtest::coeftest(fit, vcov. = sandwich::sandwich)`. When the default
method has no estimating functions in this fit, the fallback is named in
a message.

## Usage

``` r
.mcglm_sandwich_method(x, method = NULL)
```
