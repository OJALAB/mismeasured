# Covariate checks of the constant-probability assumptions

Runs, on an internal validation sample, the likelihood-ratio tests of
the true category on the covariates (prevalence) and of the proxy on the
covariates within each true class (misclassification), for the checks
that apply: the prevalence check when a method that assumes a constant
prevalence is fitted without a prevalence model, the misclassification
check when a corrected method is fitted without a misclassification
model.

## Usage

``` r
.mcglm_covariate_checks(
  vd,
  est,
  x,
  K,
  method,
  labels,
  z_name = "z",
  covariates = NULL,
  min_n = 10
)
```

## Arguments

- vd:

  Bound validation sample.

- est:

  The `"mc_estimate"` object.

- x:

  Main-study covariates (without the misclassified variable).

- K:

  Number of categories.

- method:

  Fitted methods.

- labels:

  Category labels in model order.

- z_name:

  Name of the misclassified variable.

- covariates:

  Covariate terms for the suggested formula.

- min_n:

  Smallest number of validation rows per tested class.

## Value

`NULL` when no check applies, otherwise a list with `table` (data frame:
`check`, `part`, `statistic`, `df`, `p.value`, `n` (validation units),
`note`) and `messages` (warnings to issue).
