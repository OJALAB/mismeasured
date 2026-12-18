# Control settings for estimated misclassification probabilities

Control settings for estimated misclassification probabilities

## Usage

``` r
control_mc(
  estimator = c("mle", "eb", "dirichlet"),
  prevalence = c("validation", "em", "inverse"),
  variance = c("delta", "conditional", "bootstrap", "posterior"),
  beta_equation = c("auto", "yi", "weighted"),
  kappa_max = 100,
  sigma_min = 0.05,
  min_class_n = 10,
  on_ill = c("warn", "error", "none", "regularize"),
  em_maxit = 1000L,
  em_tol = 1e-10,
  covariate_check = c("warn", "error", "none"),
  misclass_slopes = c("shared", "separate"),
  target = c("pooled", "groups", "loglinear", "matrix"),
  groups = NULL,
  target_matrix = NULL,
  concentration = "ml",
  alpha = 0.5,
  B = 200L,
  seed = NULL
)
```

## Arguments

- estimator:

  Estimator of \\\Pi\\: `"mle"` (design-weighted column proportions),
  `"eb"` (empirical-Bayes shrinkage of each column towards a target,
  \\\hat\Pi\_{\cdot\ell} = (C\_{\cdot\ell} + c\\T\_{\cdot\ell}) /
  (n\_\ell + c)\\) or `"dirichlet"` (add `alpha` to every cell; shrinks
  towards the singular uniform matrix). Shrinkage helps with many
  categories and few audited units per true class; it changes the
  estimate by \\O(1/n\_\ell)\\, so the delta-method inference is
  unchanged to first order.

- prevalence:

  Source of the latent prevalence \\\pi\\: `"validation"` (proportions
  of the true category in the validation sample; Hajek or
  Horvitz–Thompson as set in
  [`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)),
  `"em"` (maximum likelihood from the main study's proxy frequencies
  given \\\hat\Pi\\; only \\\Pi\\ is transported from the validation
  sample) or `"inverse"` (\\\hat\Pi^{-1}\hat p\\; errors if outside the
  simplex).

- variance:

  `"delta"` (default) propagates the estimation of the misclassification
  probabilities into the regression covariance through the stacked
  sandwich; `"conditional"` treats them as known; `"bootstrap"`
  resamples the regression rows (keeping internal-audit membership) and
  an external audit (within strata) and refits everything `B` times;
  `"posterior"` (external audits, constant prevalence) draws \\\Pi\\
  from its Dirichlet posterior, refits with the draws treated as known
  and combines the conditional covariance and the between-draw spread as
  \\\bar V + (1 + 1/B)\\\widehat{\mathrm{Var}}(\hat\psi^{(b)})\\.

- beta_equation:

  Regression estimating equation for an internal validation sample.
  `"yi"`: validated rows contribute the score at their true category
  instead of the corrected score (Yi et al., 2019, eq. 23); valid when
  selection into the validation sample depends only on \\(\hat Z, x)\\.
  `"weighted"`: every row keeps the corrected score and validated rows
  add \\d_i(S_i - U_i)\\; valid for any known inclusion probabilities.
  `"auto"` (default) uses `"weighted"` when the validation sample has
  user-supplied design weights and `"yi"` otherwise.

- kappa_max, sigma_min, min_class_n:

  Diagnostic thresholds: the largest acceptable condition number and
  smallest acceptable singular value of \\\hat\Pi\\, and the smallest
  acceptable number of validation units per true category.

- on_ill:

  What to do when
  [`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  flags a problem: `"warn"` (default), `"error"`, `"none"` or
  `"regularize"` (re-estimate \\\Pi\\ with `estimator = "eb"`, target
  `"groups"` when `groups` is given and `"pooled"` otherwise, and warn).
  For `"cs_akn"` with rates that vary by observation, a near-singular
  per-row transform (\\\|1 - p\_{01}(x_i) - p\_{10}(x_i)\|\\ below
  `sigma_min` for \\K = 2\\; for \\K \> 2\\, the smallest singular value
  of \\Q(x_i)\\ below `sigma_min` or its condition number above
  `kappa_max`) stops the fit under every setting except `"none"`.

- em_maxit, em_tol:

  Iteration limit and tolerance of the EM prevalence.

- covariate_check:

  What to do when the covariate checks of
  [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  reject a constant-probability assumption in an internal validation
  sample (`fit$covariate_tests`): `"warn"` (default), `"error"` or
  `"none"`.

- misclass_slopes:

  Covariate slopes of a `misclass_formula` for \\K \> 2\\: `"shared"`
  (default) gives each error type \\\ell \to j\\ its own intercept and
  shares the slopes among the errors of a true class, \\K(K-1) +
  K(q-1)\\ coefficients for \\q\\ columns, so covariates change how
  often class \\\ell\\ is misclassified but not where its errors go;
  `"separate"` fits slopes per error type, \\K(K-1)q\\ coefficients, and
  needs a large audit. The two are the same model for \\K = 2\\.

- target:

  Shrinkage target for `"eb"`: `"pooled"` (one accuracy for all classes,
  errors spread evenly), `"groups"` (separate rates for errors within
  and between `groups`, e.g. ISCO major groups), `"loglinear"` (Poisson
  quasi-independence model of the table with a diagonal and, with
  `groups`, a same-group term) or `"matrix"` (`target_matrix`).
  Ill-conditioned targets are refused.

- groups:

  Group of each category (in model order) for `target = "groups"` or
  `"loglinear"`.

- target_matrix:

  K x K column-stochastic target for `target = "matrix"`, e.g. a
  published confusion matrix.

- concentration:

  Prior concentration \\c \ge 0\\ for `"eb"`, or `"ml"` (default) to
  maximise the Dirichlet-multinomial marginal likelihood.

- alpha:

  Pseudo-count per cell for `estimator = "dirichlet"`.

- B:

  Number of bootstrap replicates or posterior draws.

- seed:

  Optional seed for `variance = "bootstrap"` or `"posterior"`; the
  global random-number state is restored afterwards.

## Value

An object of class `"mc_control"`.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
