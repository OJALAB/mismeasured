# BCM for multicategory misclassification

BCM for multicategory misclassification

## Usage

``` r
.mcglm_fit_bcm_multi(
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
  max_iter = 100,
  tol = 1e-08,
  wt = NULL,
  jacobian = c("analytical", "numerical"),
  details = FALSE
)
```

## Arguments

- details:

  If `TRUE`, return a list with `coefficients`, `converged` and
  `iterations` instead of the coefficients.
