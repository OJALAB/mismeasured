# Subtraction correction with estimated misclassification probabilities

Solves the SUB equation with the predictive matrix from an
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object (true-category score on internal validation rows, per
`control$beta_equation`) and returns the stacked \\(\psi, \eta)\\
sandwich via `.mcglm_fit_validated`.

## Usage

``` r
.mcglm_fit_sub_validated(
  psi_init,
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
