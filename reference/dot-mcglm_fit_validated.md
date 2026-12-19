# Fit a corrected estimating equation with estimated misclassification

Generic solver and stacked sandwich for a method whose corrected
estimating function depends on the misclassification probabilities.

## Usage

``` r
.mcglm_fit_validated(
  psi_init,
  est,
  y,
  x,
  z_hat,
  K,
  fam,
  U_fun,
  J_fun,
  wt = NULL,
  control = control_mc(),
  label = "method",
  true_fun = NULL,
  psi_fixed = NULL,
  warn = TRUE,
  beta_equation = NULL,
  yi_selection = "proxy"
)
```

## Arguments

- psi_init:

  Starting values (typically the naive estimate).

- est:

  An `"mc_estimate"` object.

- U_fun:

  `function(psi, par)` returning the n x p matrix of corrected
  estimating-function rows for every main-study row, where
  `par = est$map(eta)` has `Pi`, `pi`, `W`.

- J_fun:

  `function(psi, par, w)`: sum-scale Jacobian of
  `colSums(w * U_fun(psi, par))` with respect to `psi`.

- control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object (`beta_equation`, `variance`).

- label:

  Method label for messages.

- true_fun:

  Optional list of `U(psi)` (rows for the internal validation units at
  their true category) and `J(psi, w)` (their sum-scale Jacobian).
  Defaults to the canonical GLM score \\\xi_i\\Y_i -
  \mu(\psi^\top\xi_i)\\\\.

- psi_fixed:

  Optional point estimate; when given the equation is not solved and
  only the stacked sandwich is computed at it (used for estimators whose
  point estimate comes from elsewhere).

- warn:

  Warn when the solver does not converge (`FALSE` for `sub` and
  `cs_akn`, which
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  reports itself).

- beta_equation:

  Optional override of `control$beta_equation`; `"none"` keeps the
  corrected score on every row (no true-category rows), for methods
  whose estimate does not use the audit's true categories.

- yi_selection:

  Designs under which the method's unweighted `"yi"` equation is
  unbiased, for `beta_equation = "auto"` (see `.mcglm_beta_equation`).

## Value

List with `coefficients`, convergence fields, `vcov` (psi block),
`nuisance`, `beta_equation` and `rows` (`function(psi, par)`: the
estimating-function rows of the main study, with the true-category rows
of an internal audit).
