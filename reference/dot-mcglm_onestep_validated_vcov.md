# Stacked covariance of "onestep" (fix_omega = TRUE) with estimated probabilities

The one-step estimate maximises the mixture likelihood with weights
\\\Pi\_{\hat z \ell}\pi\_\ell\\ plugged in; its score is the
posterior-weighted score of `.mcglm_ec_parts`, stacked with the estimate
object at the fitted \\\hat\psi\\ (and \\\hat\sigma\\ for gaussian,
re-solved from its score equation).

## Usage

``` r
.mcglm_onestep_validated_vcov(
  psi,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  est,
  wt = NULL,
  control = control_mc()
)
```
