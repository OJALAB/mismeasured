# Expectation correction with a validation sample (two-stage)

Plugs the predictive matrix of an
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object into the posterior-weighted score and solves it with
`.mcglm_fit_validated` (true-category score on internal validation rows;
stacked sandwich).

## Usage

``` r
.mcglm_fit_ec_validated(
  psi_naive,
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
