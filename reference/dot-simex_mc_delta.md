# Delta-method covariance for an estimated misclassification matrix

For the improved method without simulation the corrected coefficients
are a smooth function \\\hat\theta(\hat\eta)\\ of the parameters
\\\hat\eta\\ of the
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object. With \\J\\ the (numerical) Jacobian, the covariance is
\$\$V\_\theta + J V\_\eta J^\top + C J^\top + J C^\top,\$\$ where
\\V\_\theta\\ treats the matrix as known, \\V\_\eta\\ is the covariance
of the estimate (with its sampling design) and \\C\\ is the covariance
of the two, from the per-unit influence functions. \\C\\ is zero for an
external audit and matters for an internal one, whose units are rows of
the main study.

## Usage

``` r
.simex_mc_delta(
  result,
  parsed,
  family,
  data,
  lambda,
  B,
  extrapolation,
  weights,
  seed,
  cl,
  influence
)
```
