# Covariance of a bounded fit with estimated probabilities

Stacks the estimating equations of the free class means, \\L R_i(\mu_F;
\eta)\\, with those of the estimate object (`.mcglm_fit_validated` at
the fitted point), so the uncertainty of the estimated probabilities
enters as for the unconstrained methods.

## Usage

``` r
.mcglm_bound_vcov_validated(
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
