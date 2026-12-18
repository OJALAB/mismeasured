# Confidence intervals for an estimated misclassification model

Wald intervals for the misclassification parameters, and intervals for
the prevalence of every class in every cell that remain valid when the
prevalence is estimated at, or fixed at, 0.

## Usage

``` r
# S3 method for class 'mc_estimate'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  An `"mc_estimate"` object from
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  (for a fit, `fit$mc_estimate`).

- parm:

  Optional row names or indices of the result to keep.

- level:

  Confidence level.

- ...:

  Not used.

## Value

A two-column matrix of lower and upper limits. Rows: the free
misclassification parameters (as in `coef(summary(object))`), then the
prevalence parameters, named `pi[l,cell]` (or `pi[l]`) with `l` the
0-based class code. Attribute `"estimate"` holds the point estimates of
the rows.

## Details

The prevalence rows cover each class in each cell of a factor
`prevalence_formula` (one cell without a formula), including the
reference class and classes fixed at 0. With `prevalence = "em"` (or
`"inverse"`) the per-cell maximum-likelihood prevalence is re-solved
without the constraint \\\pi \ge 0\\; this unconstrained estimate is
asymptotically normal even when a class's prevalence is 0, and its
sandwich covariance includes the estimation of \\\Pi\\. The interval is
its Wald interval intersected with \\\[0, 1\]\\, so a class estimated at
0 gets \\\[0, u\]\\ and an interior class the usual Wald interval. When
the Wald interval lies entirely outside \\\[0, 1\]\\ no prevalence of
that class is compatible with the main study's proxies given \\\hat\Pi\\
(for instance when \\\Pi\\ does not transport); the interval is then
`NA` with a warning. The intervals use the maximum-likelihood root, also
when `control_mc(prevalence_prior = )` shrinks the point estimates. With
`prevalence = "validation"` the shares of the audit's units in each cell
get Clopper-Pearson intervals at the effective sample size \\\hat p(1 -
\hat p)/\hat v\\, capped at Kish's effective number of audited units in
the cell, which is also used for shares of 0 or 1 (Horvitz-Thompson
shares with `validation_sample(estimator = "ht")`). Prevalence models
with continuous covariates get Wald intervals for their coefficients.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
[`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
