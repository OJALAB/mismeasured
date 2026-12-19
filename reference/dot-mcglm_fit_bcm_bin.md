# Multiplicative bias correction (BCM) for binary misclassification

With `iterate = TRUE`, a Newton iteration that does not converge falls
back on the globalised solver of `"cs"` (the same equation).

## Usage

``` r
.mcglm_fit_bcm_bin(
  psi_naive,
  y,
  xi_hat,
  x,
  family,
  c1,
  c2,
  iterate = FALSE,
  max_iter = 100,
  tol = 1e-08,
  wt = NULL,
  details = FALSE
)
```

## Arguments

- details:

  If `TRUE`, return a list with `coefficients`, `converged` and
  `iterations` instead of the coefficients.
