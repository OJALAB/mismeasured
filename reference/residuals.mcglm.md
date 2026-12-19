# Residuals for an `mcglm` fit

Residuals \\Y_i - \mu(\hat\psi^\top\hat\xi_i)\\ from
[`fitted.mcglm`](https://ojalab.github.io/mismeasured/reference/fitted.mcglm.md),
i.e. at the observed proxy design. For `"naive"` they are the residuals
of the proxy regression. For the corrected methods they are not
residuals of a fitted model for the observed data: they contain the
misclassification of \\\hat Z_i\\, need not average to zero, and their
Pearson and deviance versions are not calibrated for goodness-of-fit
checks. Deviance residuals use the frequency weights as prior weights.

## Usage

``` r
# S3 method for class 'mcglm'
residuals(
  object,
  method = NULL,
  type = c("response", "pearson", "deviance"),
  ...
)
```

## Arguments

- object:

  An `mcglm` object.

- method:

  Estimation method.

- type:

  One of `"response"`, `"pearson"`, `"deviance"`.

- ...:

  Unused.
