# Stacked covariance of "cs" with estimated probabilities

The drift-corrected score \\\hat\xi_i\\Y_i - \mu(\psi^\top\hat\xi_i)\\ -
m_i(\psi; \Pi, \pi)\\ (the multicategory drift, which reduces to the
\\c_1, c_2\\ form for \\K = 2\\; per-row \\c\_{1i}, c\_{2i}\\ with a
prevalence or misclassification model, see `.mcglm_drift_par`) is
stacked with the estimating functions of the estimate object at the
fitted \\\hat\psi\\.

## Usage

``` r
.mcglm_cs_validated_vcov(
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
