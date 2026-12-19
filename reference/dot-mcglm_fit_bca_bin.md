# Additive bias correction (BCA) for binary misclassification

Additive bias correction (BCA) for binary misclassification

## Usage

``` r
.mcglm_fit_bca_bin(
  psi_naive,
  y,
  xi_hat,
  x,
  family,
  c1,
  c2,
  iterate = FALSE,
  max_iter = 500,
  tol = 1e-08,
  wt = NULL,
  details = FALSE
)
```

## Arguments

- details:

  If `TRUE`, return a list with `coefficients`, `converged` and
  `iterations` instead of the coefficients.
