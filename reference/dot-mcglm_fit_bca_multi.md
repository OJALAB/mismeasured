# BCA for multicategory misclassification

BCA for multicategory misclassification

## Usage

``` r
.mcglm_fit_bca_multi(
  psi_naive,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  Pi,
  pi_z,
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
