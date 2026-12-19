# Fitted values for an `mcglm` fit

Returns \\\mu(\hat\psi^\top \hat\xi_i)\\: the mean function at the
chosen method's coefficients and the *observed proxy* design \\\hat\xi_i
= (\hat Z_i, x_i)\\. For `"naive"` these are the fitted values of the
proxy regression. For the corrected methods \\\hat\psi\\ estimates the
model for the true category, so the values are predictions of \\E\[Y
\mid Z = \hat Z_i, x_i\]\\, "as if the proxy were the truth"; they are
not \\E\[Y_i \mid \hat Z_i, x_i\]\\ (which averages the class means over
\\\Pr(Z \mid \hat Z_i)\\) and they do not average to the mean of the
response. Use
[`predict.mcglm`](https://ojalab.github.io/mismeasured/reference/predict.mcglm.md)
with `newdata` to predict at a known true category.

## Usage

``` r
# S3 method for class 'mcglm'
fitted(object, method = NULL, ...)
```

## Arguments

- object:

  An `mcglm` object.

- method:

  Estimation method.

- ...:

  Unused.
