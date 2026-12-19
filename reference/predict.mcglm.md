# Linear-predictor or response predictions

Predictions \\\psi^\top \xi\\ (`type = "link"`) or \\\mu(\psi^\top
\xi)\\ (`type = "response"`) at the coefficients of the chosen method,
in sample or for `newdata`. The value of the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
is used as the category at which to predict: without `newdata` that is
the observed proxy \\\hat Z_i\\ (see
[`fitted.mcglm`](https://ojalab.github.io/mismeasured/reference/fitted.mcglm.md)
for what this means for the corrected methods); in `newdata` supply the
true category when it is known. Not available for multinomial fits.

## Usage

``` r
# S3 method for class 'mcglm'
predict(
  object,
  newdata = NULL,
  type = c("link", "response"),
  method = NULL,
  ...
)
```

## Arguments

- object:

  An `mcglm` object.

- newdata:

  Optional new data. For formula fits, a data frame containing the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable (interpreted as the covariate at which to predict – pass the
  *true* category when available, e.g. when predicting onto a validation
  or probability sample) and the other covariates. For matrix-interface
  fits, a list with components `z_hat` (integer, coded `0, ..., K-1`)
  and `x` (covariate matrix as in the fit). `NULL` (default) predicts at
  the in-sample proxy design \\\hat\xi_i\\.

- type:

  One of `"link"`, `"response"`.

- method:

  Estimation method.

- ...:

  Unused.
