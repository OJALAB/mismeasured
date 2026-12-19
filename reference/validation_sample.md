# Validation sample for misclassification probabilities

Describes a sample in which the true category \\Z\\ is observed next to
its proxy \\\hat Z\\, together with its sampling design. The object is
passed to
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
or directly to
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)`(validation = )`.

## Usage

``` r
validation_sample(
  z,
  z_hat = NULL,
  index = NULL,
  weights = NULL,
  strata = NULL,
  estimator = c("hajek", "ht"),
  N = NULL,
  N_strata = NULL,
  data = NULL,
  sampling = c("fixed", "poisson")
)
```

## Arguments

- z:

  True categories of the validation units (factor, character or numeric
  labels).

- z_hat:

  Proxy categories for the same units (external validation). For
  internal validation they are taken from the main study at `index`; if
  supplied too, they must agree.

- index:

  Row numbers of the validated units in the main study (internal
  validation). `NULL` for an external sample.

- weights:

  Optional design weights \\d_i\\ (inverse inclusion probabilities) of
  the validation units. For internal validation these are inclusion
  probabilities within the main study, e.g. for an audit subsample of a
  nonprobability sample; they cannot be combined with main-study
  frequency weights (`mcglm(weights = )`), whereas design weights
  derived from `strata` can. When `NULL`, weights follow from the
  design: \\N_h / n_h\\ within strata, or a constant for a simple random
  sample. These are not frequency weights: each row is one sampled unit,
  so an audit stored as a table of counts must be expanded first (e.g.
  `rep(z, n)`, `rep(z_hat, n)`); passing the counts as `weights` gives
  the same \\\hat\Pi\\ but standard errors for a sample of as many units
  as the table has rows.

- strata:

  Optional stratum labels of the validation units, or the string
  `"z_hat"` for an audit stratified by the predicted category. Strata
  define the default weights and enter the (stratum-centred) variance of
  an external sample.

- estimator:

  `"hajek"` (default; ratio estimators) or `"ht"` (Horvitz–Thompson;
  divides weighted totals by the known frame size `N` or stratum sizes
  `N_strata`). Column ratios of \\\Pi\\ are identical under both; they
  differ for the prevalence.

- N:

  Size of the frame the sample was drawn from. Defaults to the
  (weighted) number of main-study rows for internal validation; required
  for `estimator = "ht"` with an external sample.

- N_strata:

  Named numeric vector of stratum sizes in the frame; for
  `strata = "z_hat"` the names are the category labels. Computed from
  the main-study proxies for internal validation with
  `strata = "z_hat"`; otherwise required when `strata` is given without
  `weights`.

- data:

  Optional data frame with the covariates of an external validation
  sample (one row per unit), needed when `misclass_formula` or
  `prevalence_formula` (see
  [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md) and
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md))
  is estimated from the audit. Internal audits take the covariates from
  the main study.

- sampling:

  How an external audit with design `weights` was drawn; it matters only
  for the standard errors of `estimator = "ht"`. `"fixed"` (default): a
  sample of fixed size (the with-replacement approximation).
  `"poisson"`: every unit of the frame was included independently with
  probability \\1 / d_i\\, so the sample size is random and the
  Horvitz–Thompson total varies with it; the variance then counts the
  \\N - n\\ frame units that were not drawn. Ratio (Hajek) estimates,
  and so \\\hat\Pi\\, have the same standard errors under both. Internal
  audits with `weights` are always treated as drawn unit by unit.

## Value

An object of class `"mc_validation"`.

## Categories

`z` and `z_hat` hold category labels: a factor, a character vector or
numbers. They are matched *by label* to the categories of the model –
the levels of the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
in [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md),
or `levels(z_hat)` / `levels` in
[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
– so the order of factor levels in the audit does not matter. Numbers
are compared as labels as well: they fit an integer-coded model
(categories `"0"`, `"1"`, ...) or a factor whose levels are those
numbers, and are rejected for a model with other labels.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)

## Examples

``` r
set.seed(1)
z     <- rbinom(200, 1, 0.4)
z_hat <- ifelse(z == 1, rbinom(200, 1, 0.85), rbinom(200, 1, 0.1))
val <- validation_sample(z, z_hat)
val
#> Validation sample (external): n = 200, simple random sample, Hajek estimator
#>      z
#> z_hat  0  1
#>     0 96 10
#>     1 21 73

# labels work directly; their order does not matter
occ <- c("clerk", "manager")
validation_sample(factor(occ[z + 1]), occ[z_hat + 1])
#> Validation sample (external): n = 200, simple random sample, Hajek estimator
#>          z
#> z_hat     clerk manager
#>   clerk      96      10
#>   manager    21      73
```
