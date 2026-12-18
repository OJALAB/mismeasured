# AKN98 corrected score with a validation sample

Rebuilds the unbiased surrogate from the misclassification matrix of an
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object (from the per-row probabilities of its misclassification model:
rates for K = 2, \\Q(x_i)\\ for K \> 2) and solves the corrected score
with `.mcglm_fit_validated` (score at the true category on internal
validation rows; stacked sandwich). Only \\\Pi\\ enters the estimating
function, so the prevalence part of the estimate does not affect the
regression estimates or their covariance.

## Usage

``` r
.mcglm_fit_cs_akn_validated(
  psi_init,
  y,
  x,
  z_hat,
  K,
  family,
  est,
  wt = NULL,
  control = control_mc()
)
```
