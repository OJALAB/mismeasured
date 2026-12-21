# Estimating-function rows as a function of the prevalence

The rows that
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
solves with known probabilities, written as `function(theta, pi)` of the
coefficients and the prevalence K-vector: `"sub"` (through the
predictive matrix), `"cs"` (through the drift) and the
induced-likelihood scores of `"ec"`, `"il"` and `"onestep"` with fixed
mixture weights, whose `theta` includes \\\log\sigma\\ for the gaussian
family.

## Usage

``` r
.mcglm_pi_em_rows(
  method,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  Pi,
  p01 = NULL,
  p10 = NULL
)
```

## Value

The function, or `NULL` for a method that does not use the prevalence.
