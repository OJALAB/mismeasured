# Estimate misclassification probabilities from a validation sample

Estimates the misclassification matrix \\\Pi\_{j\ell} = \Pr(\hat Z = j
\mid Z = \ell)\\, the latent prevalence \\\pi\\ and the predictive
matrix \\W\_{j\ell} = \Pr(Z = \ell \mid \hat Z = j)\\ from a validation
sample, using its design weights, and returns their sandwich covariance.
The result can be passed to
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
through `mc(z, estimate)` or `validation = estimate`, in which case the
uncertainty is propagated into the regression estimates.

## Usage

``` r
estimate_mc(
  validation,
  z_hat = NULL,
  K = NULL,
  levels = NULL,
  main_weights = NULL,
  misclass_formula = NULL,
  prevalence_formula = NULL,
  control = control_mc(),
  data = NULL
)
```

## Arguments

- validation:

  A
  [`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  or the list form `list(z, z_hat)` / `list(z, index)`.

- z_hat:

  Main-study proxies (factor, character or integer codes `0, ..., K-1`).
  Required for internal validation and for `prevalence = "em"` or
  `"inverse"`; a factor also fixes the category labels and their order.

- K:

  Number of categories (default: from the labels).

- levels:

  Optional category labels in model order. Defaults to `levels(z_hat)`
  for a factor (sorted values for character), `"0", ..., "K-1"` for
  integer codes, and otherwise the audit's own labels. Use it so that
  the estimate matches the levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable when `z_hat` is not given.

- main_weights:

  Optional main-study frequency weights.

- misclass_formula:

  Optional one-sided formula for misclassification that depends on
  covariates, \\\Pr(\hat Z = j \mid Z = \ell, x)\\: for each true class
  \\\ell\\ a multinomial logit of the proxy with the correct
  classification as baseline, fitted on the validation rows with \\Z =
  \ell\\ using their design weights. For \\K = 2\\ these are logits of
  \\p\_{01}(x)\\ and \\p\_{10}(x)\\; for \\K \> 2\\ the slopes are
  shared among the errors of a true class unless
  `control_mc(misclass_slopes = "separate")`. An error \\\ell \to j\\
  that no validation unit shows is a structural zero: its probability is
  fixed at 0 at every \\x\\, with a warning (and listed by
  [`print()`](https://rdrr.io/r/base/print.html)); every true class
  needs correctly classified validation units. An error type that never
  occurs at one level of a covariate (separation) or a level without
  audited units of a class leaves maximum likelihood without finite
  estimates; `control_mc(misclass_prior = 1)` adds pseudo-units that
  keep the fit and its standard errors finite. `NULL` (default)
  estimates one matrix \\\Pi\\.

- prevalence_formula:

  Optional one-sided formula for a prevalence that depends on
  covariates, \\\Pr(Z = \ell \mid x)\\: a multinomial logit (binary
  logit for \\K = 2\\; Yi et al., 2019, Section 4.3), fitted on the
  validation sample (`prevalence = "validation"`, design-weighted) or by
  maximum likelihood from the main study's proxies
  (`prevalence = "em"`). `NULL` (default) estimates one prevalence
  vector. Both models solve design-weighted estimating equations, so the
  Hajek and Horvitz–Thompson settings of
  [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  give the same fit; without `prevalence_formula`, a `misclass_formula`
  fit uses the design-weighted (Hajek) prevalence.

- control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object.

- data:

  Main-study data frame with the variables of the formulas (rows aligned
  with `z_hat`). An external audit gives them in
  `validation_sample(data = )`.

## Value

An object of class `"mc_estimate"` with components `Pi`, `pi`, `W`
(labelled by category), `K`, `levels`, `eta` (free parameters), `vcov`
(their covariance), `diagnostics`, the bound validation sample and the
control settings. With a formula, `Pi` and `pi` are averages over the
main-study rows (the validation rows without main-study data), `W` is
`NULL`, and `prevalence$model` and `misclass$model` describe the models.

## Details

\\\hat\Pi\\ uses design-weighted column ratios \\\sum_V d_i 1\\\hat Z_i
= j, Z_i = \ell\\ / \sum_V d_i 1\\Z_i = \ell\\\\, which are the same
under the Hajek and Horvitz–Thompson estimators. With
`prevalence = "validation"` the prevalence is \\\sum_V d_i 1\\Z_i =
\ell\\\\ divided by \\\sum_V d_i\\ (Hajek) or by the frame size \\N\\
(HT). For an audit stratified by the proxy (`strata = "z_hat"`) with
weights \\N_j / n_j\\, the implied \\W\\ is the within-stratum
proportion of each true category. Covariances come from the stacked
estimating functions. An external sample with strata uses a
stratum-centred, with-replacement meat. An internal sample is the second
phase of a two-phase design: with weights that follow from the design
(\\N_h / n_h\\ within `strata`, or a simple random subsample) its
second-phase variance is that of drawing a fixed number of units without
replacement in each stratum, with the finite-population factor \\1 - n_h
/ N_h\\; with user-supplied `weights` the units are taken to be
validated independently with probabilities \\1 / d_i\\ (Poisson
sampling), for which the unit-level meat is exact; it is conservative if
such weights describe fixed stratum sizes. The covariance propagated
into [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
for an internal audit uses the same two-phase meat. Horvitz–Thompson
standard errors of an external sample with unequal `weights` assume a
fixed sample size (with-replacement approximation) by default; if the
sample size was random (every frame unit drawn independently) they are
too small unless the design is declared with
`validation_sample(sampling = "poisson")`, which adds the variation of
the realised size (the frame units that were not drawn). The default
Hajek estimator needs no such declaration.

## References

Saerens, M., Latinne, P. and Decaestecker, C. (2002). Adjusting the
outputs of a classifier to new a priori probabilities: a simple
procedure. *Neural Computation*, 14(1), 21–41.
[doi:10.1162/089976602753284446](https://doi.org/10.1162/089976602753284446)
.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002.
[doi:10.1515/ijb-2017-0002](https://doi.org/10.1515/ijb-2017-0002) .

## See also

[`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md),
[`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md),
[`confint.mc_estimate`](https://ojalab.github.io/mismeasured/reference/confint.mc_estimate.md),
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)

## Examples

``` r
set.seed(1)
z     <- rbinom(300, 1, 0.4)
z_hat <- ifelse(z == 1, rbinom(300, 1, 0.85), rbinom(300, 1, 0.1))
est <- estimate_mc(validation_sample(z, z_hat))
est
#> Estimated misclassification (K = 2) from an external validation sample (n = 300)
#> Prevalence: validation; estimator: Hajek
#> 
#> Pi = P(z_hat = row | z = column):
#>      z
#> z_hat      0      1
#>     0 0.8942 0.1532
#>     1 0.1058 0.8468
#> 
#> Latent prevalence pi:
#>    0    1 
#> 0.63 0.37 
summary(est)
#> Estimated misclassification (K = 2) from an external validation sample (n = 300)
#> Prevalence: validation; estimator: Hajek
#> 
#> Pi = P(z_hat = row | z = column):
#>      z
#> z_hat      0      1
#>     0 0.8942 0.1532
#>     1 0.1058 0.8468
#> 
#> Latent prevalence pi:
#>    0    1 
#> 0.63 0.37 
#> 
#> Free parameters (indices are 0-based codes of 0, 1; row/category 0 implied):
#>         Estimate Std. Error
#> Pi[1,0]   0.1058     0.0224
#> Pi[1,1]   0.8468     0.0342
#> pi[1]     0.3700     0.0279
#> 
#> Misclassification diagnostics
#>   smallest singular value of Pi: 0.7392
#>   condition number of Pi:        1.356
#>   |1 - p01 - p10|: 0.741
#>   validation units per true category: 0=189, 1=111 
#>   empty cells of Pi: 0 
#>   No problems detected.

# misclassification that depends on a covariate (external audit)
x1 <- rnorm(300)
z_hat2 <- ifelse(z == 1, rbinom(300, 1, plogis(1.5 + x1)),
                 rbinom(300, 1, plogis(-2 + x1)))
est_x <- estimate_mc(validation_sample(z, z_hat2,
                                       data = data.frame(x1 = x1)),
                     misclass_formula = ~ x1)
est_x
#> Estimated misclassification (K = 2) from an external validation sample (n = 300)
#> Prevalence: validation; estimator: Hajek
#> 
#> Misclassification model ~x1; average Pi = P(z_hat = row | z = column):
#>      z
#> z_hat      0      1
#>     0 0.8596 0.1957
#>     1 0.1404 0.8043
#> 
#> Latent prevalence pi:
#>    0    1 
#> 0.63 0.37 
```
