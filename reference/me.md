# Specify a variable measured with error

Use inside a
[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md)
formula to mark a covariate as measured with additive Gaussian error.
Response measurement error (`me()` on the left-hand side) is not
supported; response *misclassification* is available via
[`mc`](https://ojalab.github.io/mismeasured/reference/mc.md).

## Usage

``` r
me(variable, sd, type = "classical", mean = 0)
```

## Arguments

- variable:

  bare name of the variable in the data.

- sd:

  measurement error standard deviation. Can be a scalar (homoscedastic),
  a numeric vector of length n, or a bare column name in the data
  (heteroscedastic).

- type:

  type of measurement error. Only `"classical"` (default), the additive
  error model \\W = X + U\\, is supported. `"berkson"` (\\X = W + U\\)
  is accepted for backward compatibility but
  [`simex`](https://ojalab.github.io/mismeasured/reference/simex.md)
  stops with an error: adding noise to the observed variable simulates
  classical error, so SIMEX does not correct Berkson error (in a linear
  model the naive fit is already consistent for the slopes).

- mean:

  mean of the measurement error distribution (default 0). Use for
  systematic (non-zero mean) measurement error, \\W = X + U\\ with
  \\E(U) = \\ `mean`: the mean is subtracted from the variable before
  the model is fitted.

## Value

An object of class `"me_term"` (used internally by
[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md); not
intended to be called directly).

## See also

[`mc`](https://ojalab.github.io/mismeasured/reference/mc.md),
[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md)

## Examples

``` r
if (FALSE) { # \dontrun{
simex(y ~ me(x, 0.5) + w, data = df)
simex(y ~ me(x, sd_x) + w, data = df)            # heteroscedastic
simex(y ~ me(x, 0.5, mean = 0.1) + w, data = df)       # non-zero mean
} # }
```
