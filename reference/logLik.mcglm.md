# Log-likelihood of an `mcglm` fit

Returns the naive-GLM log-likelihood for `method = "naive"` (the only
estimator with a closed-form likelihood for proxy data) or the
integrated mixture log-likelihood for `method = "onestep"`. Other
methods do not correspond to a likelihood; an error is thrown.

## Usage

``` r
# S3 method for class 'mcglm'
logLik(object, method = NULL, ...)
```

## Arguments

- object:

  An `mcglm` object.

- method:

  Estimation method.

- ...:

  Unused.

## Details

The two are on different scales and must not be compared with each
other, nor their [`AIC()`](https://rdrr.io/r/stats/AIC.html) or
[`BIC()`](https://rdrr.io/r/stats/AIC.html): the naive value is the
log-likelihood of \\Y\\ given \\(\hat Z, x)\\, while the one-step value
is that of the pair \\(Y, \hat Z)\\ given \\x\\, which includes the
terms \\\log \omega\_{\hat z \ell}\\ of the proxy distribution. With
fixed mixture weights (`fix_omega = TRUE`) these terms use the supplied
probabilities and the weights are not counted in `df`. Compare one-step
fits only with one-step fits of the same kind.
