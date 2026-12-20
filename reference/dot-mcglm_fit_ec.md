# Expectation correction with known prior class weights

Solves \\\sum_i w_i U_i(\theta) = 0\\ with \\U_i\\ the posterior mean of
the complete-data score under prior weights \\\Pr(Z = \ell \mid \hat
Z_i)\\: EM warm start, then Newton with the Louis Jacobian. Identical to
the induced-likelihood estimator when the misclassification
probabilities are known.

## Usage

``` r
.mcglm_fit_ec(
  psi_naive,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  W,
  wt = NULL,
  label = "EC",
  Wi = NULL,
  warn = TRUE
)
```

## Arguments

- W:

  Predictive matrix \\\Pr(Z = \ell \mid \hat Z = j)\\.

- Wi:

  Optional n x K row-specific prior weights (overrides `W`; used under a
  prevalence model).

## Value

List with `coefficients` (psi), `theta`, `vcov` (psi block), `sigma`,
convergence fields.
