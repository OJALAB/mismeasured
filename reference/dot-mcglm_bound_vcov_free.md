# Covariance of the unconstrained class means with estimated probabilities

Stacks the linearised rows of the method at the unconstrained solution
\\\tilde\mu\\ (outside the range of the outcome when the method has no
root) with the estimating equations of the estimate object, so the
uncertainty of the estimated probabilities enters.

## Usage

``` r
.mcglm_bound_vcov_free(
  bf,
  rows_par,
  est,
  y,
  x,
  z_hat,
  K,
  family,
  wt = NULL,
  control = control_mc()
)
```

## Arguments

- bf:

  Output of `.mcglm_bound_fit`.

- rows_par:

  `function(psi, par)`: the method's rows at the probabilities `par`.

## Value

K x K covariance of \\\tilde\mu\\.
