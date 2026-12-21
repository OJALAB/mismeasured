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
  on_no_root = c("warn", "bound", "error"),
  bound_solver = c("auto", "lbfgsb", "quadprog"),
  prevalence_prior = 0,
  misclass_prior = 0,
  il_feedback = 1,
  em_maxit = 1000L,
  em_tol = 1e-10,
  covariate_check = c("warn", "error", "none"),
  misclass_slopes = c("shared", "separate"),
  target = c("pooled", "main", "groups", "loglinear", "matrix"),
  groups = NULL,
  target_matrix = NULL,
  concentration = "ml",
  alpha = 0.5,
  B = 200L,
  seed = NULL,
  bootstrap = c("resample", "frw")
)
```

## Arguments

- estimator:

  Estimator of \\\Pi\\: `"mle"` (design-weighted column proportions),
  `"eb"` (empirical-Bayes shrinkage of each column towards a target,
  \\\hat\Pi\_{\cdot\ell} = (C\_{\cdot\ell} + c\\T\_{\cdot\ell}) /
  (n\_\ell + c)\\) or `"dirichlet"` (add `alpha` to every cell; shrinks
  towards the singular uniform matrix). Shrinkage helps with many
  categories and few audited units per true class. The covariance of
  `"eb"` is the delta method applied to the whole estimate, including
  its target and (with `concentration = "ml"`) its concentration, both
  estimated from the audit; treating them as fixed would give standard
  errors that go to zero as the estimate approaches the target.
  Shrinkage trades variance for bias towards the target, which the
  standard errors do not measure: intervals are centred on the shrunk
  estimate and cover the truth only when the target is close to it. When
  the target holds exactly the concentration is estimated at its upper
  bound about half the time (the estimate is then the target) and the
  delta method is an approximation. With a given `target_matrix` and the
  concentration at its upper bound nothing in the estimate varies with
  the audit, which did not tell \\\Pi\\ from the target; the covariance
  reported is then that of the unshrunk estimate instead of zero
  (conservative when the target holds), in
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  and in every
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  method. `method = "il"` uses the shrinkage prior as a penalty and adds
  the sampling variation of its estimated target and concentration to
  its standard errors.

- prevalence:

  Source of the latent prevalence \\\pi\\: `"validation"` (proportions
  of the true category in the validation sample; Hajek or
  Horvitz–Thompson as set in
  [`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)),
  `"em"` (maximum likelihood from the main study's proxy frequencies
  given \\\hat\Pi\\; only \\\Pi\\ is transported from the validation
  sample) or `"inverse"` (\\\hat\Pi^{-1}\hat p\\; errors if outside the
  simplex). `"validation"` suits an internal audit and an external one
  drawn from the main study's population. Use `"em"` for an external
  audit whose class shares differ from the main study's (label shift,
  e.g. an audit that over-samples rare classes without design weights):
  `"validation"` would then plug the audit's shares into the main study.
  With `method = "ec"`, `"em"` gives the two-step estimator that
  transports only \\\Pi\\. With a saturated `prevalence_formula`
  (factors only) the prevalence is estimated in each cell, and classes
  with prevalence 0 in a cell are fixed there;
  [`confint()`](https://ojalab.github.io/mismeasured/reference/confint.mc_estimate.md)
  of the estimate gives every class and cell an interval, one-sided for
  those at 0.

- variance:

  `"delta"` (default) propagates the estimation of the misclassification
  probabilities and the prevalence into the regression covariance
  through the stacked sandwich; `"conditional"` treats everything
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  estimated as known: the misclassification probabilities and, for the
  methods that use it (all but `"cs_akn"`), the prevalence;
  `"bootstrap"` resamples the regression rows (keeping internal-audit
  membership) and an external audit (within strata) and refits
  everything `B` times; `"posterior"` (external audits, constant
  prevalence) draws \\\Pi\\ from its Dirichlet posterior (with
  `prevalence = "em"` or `"inverse"` also the main-study proxy shares,
  from theirs), refits with the draws treated as known and combines the
  conditional covariance and the between-draw spread as \\\bar V + (1 +
  1/B)\\\widehat{\mathrm{Var}}(\hat\psi^{(b)})\\. For an audit with
  unequal design weights or strata the draws are a weighted Bayesian
  bootstrap with the same prior (each unit's Exp(1) draw times its
  design weight, scaled to mean 1 within strata), so their spread
  follows the design; the prevalence of a weighted audit without strata
  and with `estimator = "ht"` is drawn as the weighted totals over the
  frame size, so that the draws are centred on the Horvitz–Thompson
  estimate and have its variance. `"il"`, `"bca"` and `"bcm"` keep their
  delta-method covariance. A replicate or draw in which `"sub"`, `"cs"`
  or `"cs_akn"` has no root is refitted with the class means held in the
  range of the outcome (whatever `on_no_root` says for the fit itself)
  and counted in `$replicates$no_root`, with a warning; a coefficient of
  a class held there is infinite in that replicate, so its replicate
  standard error is `NA`.

- beta_equation:

  Regression estimating equation for an internal validation sample.
  `"yi"`: validated rows contribute the score at their true category
  instead of the corrected score (Yi et al., 2019, eq. 23); valid when
  the corrected score keeps mean zero among the rows that were not
  validated, i.e. when selection into the validation sample depends only
  on \\(\hat Z, x)\\ for `"sub"`, only on the observed \\(Y, \hat Z,
  x)\\ for `"ec"`, and not on the proxy \\\hat Z\\ for `"cs_akn"`.
  `"weighted"`: every row keeps the corrected score and validated rows
  add \\d_i(S_i - U_i)\\; valid for any known inclusion probabilities,
  less precise. `"auto"` (default) uses `"yi"` only for designs known to
  meet the method's condition: a simple random sample (every method) and
  `strata = "z_hat"` without user-supplied weights (`"sub"` and `"ec"`).
  It uses `"weighted"` otherwise: with user-supplied strata or design
  weights, which may depend on the response, and for `"cs_akn"` with a
  proxy-stratified sample. When user-supplied strata or weights depend
  only on the proxy and the model's covariates, `"yi"` can be requested
  for `"sub"` and `"ec"`. The equation used is in
  `fit$nuisance$<method>$beta_equation`.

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

- on_no_root:

  What
  [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  does when `"sub"`, `"cs"` or `"cs_akn"` finds no root of its
  estimating equation (solver code above 2, typically because a class
  mean implied by \\\Pi\\ lies outside the range of the outcome):
  `"warn"` (default) sets that method's estimates and covariance to `NA`
  and warns with a range test of the implied class means (see
  [`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md));
  `"bound"` refits with the class means held inside the range of the
  outcome and warns; `"error"` stops. When the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term is
  the only covariate (one mean per class) the method's estimating
  equations, which are linear in the class means there, are solved by
  weighted least squares with the means bounded, as in the BCH method
  with constraints. With other covariates, the classes whose implied
  mean the range test places beyond the range are held at the bound on
  every row, and the other coefficients solve the method's equations by
  iterated GMM with the method's own optimal weight. Classes held at a
  bound get the mean \\10^{-12}\\ (or \\1 - 10^{-12}\\) and `NA`
  standard errors for the coefficients that involve them; the other
  standard errors condition on which classes are at a bound. The status
  is in `fit$convergence`. `"bound"` acts as `"warn"` for an outcome
  without a bound, when the reference class (first level) is at the
  bound, or when the refit fails.

- bound_solver:

  Solver of the bounded least-squares problem of `on_no_root = "bound"`,
  used to find the classes at a bound: `"auto"` (default) uses
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
  when the quadprog package is installed and
  `optim(method = "L-BFGS-B")` otherwise; `"lbfgsb"` and `"quadprog"`
  force one. The free class means are then solved exactly.

- prevalence_prior:

  Concentration \\c \ge 0\\ of a Dirichlet prior on the prevalence of
  each cell of a factor `prevalence_formula`, centred on the pooled
  prevalence \\\bar\pi\\: the estimate is the posterior mode, which adds
  \\c\bar\pi\_\ell\\ units of class \\\ell\\ to each cell
  (\\(n_k\hat\pi\_{\ell k} + c\bar\pi\_\ell) / (n_k + c)\\ for the
  audit's shares, \\n_k\\ its units in cell \\k\\; the same
  pseudo-counts in the EM of `prevalence = "em"`). With \\c \> 0\\ a
  class seen in any cell has a positive prevalence in every cell, so no
  cell is fixed at 0, and the standard errors include the penalty
  (\\\bar\pi\\ is treated as fixed). The default 0 gives the per-cell
  maximum likelihood; with a single cell the prior changes nothing.

- misclass_prior:

  Pseudo-units \\c \ge 0\\ added to a `misclass_formula` model: for
  every true class, \\c\\ units per coefficient spread over the distinct
  covariate patterns of the audit and the main study by their leverage
  (with factor covariates, \\c\\ units in each cell), classified as the
  class's audited units are overall. The estimate maximises the
  likelihood plus their log-likelihood, a Dirichlet-type penalty that
  shrinks each cell towards the class's constant misclassification
  probabilities (with separate slopes and factor covariates, the column
  of a cell is \\(n\hat\Pi + c\\u\\T) / (n + c\\u)\\, \\u\\ the mean
  weight of the class's audited units). With \\c \> 0\\ the fit stays
  finite when an error type never occurs at one level of a covariate
  (separation) or a level has no audited unit of a class, where maximum
  likelihood gives `NA` standard errors. The pseudo-units also count in
  the variance as if they had been observed, so such a cell keeps the
  uncertainty of \\c\\ units. The default 0 gives maximum likelihood;
  \\c = 1\\ is a light prior that changes interior fits little. Error
  types never seen in the audit stay fixed at 0.

- il_feedback:

  Whether the main study informs the misclassification probabilities in
  `method = "il"`: `1` (default) maximises the joint likelihood of the
  main study and the audit over all parameters; `0` estimates \\\Pi\\
  (or the misclassification model) from the audit alone and the outcome
  model and the prevalence from the main study given it, the two-step
  (three-step) estimator of latent-class analysis. The rows of an
  internal audit carry their design weights in the equations of \\\Pi\\,
  as in
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
  so a declared design (strata, weights) is respected. With `0` a
  misspecified outcome model cannot distort \\\Pi\\; the standard errors
  cover both steps, and the fit reports a score test of whether the main
  study agrees with the audit's \\\Pi\\ (`fit$transport_test`). The test
  is evaluated at the joint fit (the null hypothesis). It needs an
  outcome whose distribution separates the classes (a count or
  continuous outcome): with a 0/1 outcome the main study identifies
  \\\Pi\\ only through the class prevalences, the test is conservative
  and has little power, and
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  warns. With fewer than about ten audited units of an error type its
  chi-squared approximation is rough (the test then rejects somewhat too
  often); both are noted in the printed test.

- em_maxit, em_tol:

  Iteration limit and tolerance of the EM prevalence: for a constant
  prevalence, on the largest change in \\\pi\\; for a
  `prevalence_formula`, on the relative change in the log-likelihood of
  the EM that starts the joint solve (its convergence is in
  `$prevalence$em`).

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
  errors spread evenly), `"main"` (the same with the accuracy averaged
  over the main study's class shares, estimated by EM from its proxies,
  instead of the audit's; use it for an external audit whose class mix
  differs from the main study's), `"groups"` (separate rates for errors
  within and between `groups`, e.g. ISCO major groups), `"loglinear"`
  (Poisson quasi-independence model of the table with a diagonal and,
  with `groups`, a same-group term) or `"matrix"` (`target_matrix`).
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

  Number of bootstrap replicates or posterior draws. 200 is enough for
  standard errors; percentile intervals (`confint(type = "percentile")`)
  need about 1000 for a small Monte Carlo error in their limits and warn
  below that.

- seed:

  Optional seed for `variance = "bootstrap"` or `"posterior"`; the
  global random-number state is restored afterwards.

- bootstrap:

  Replicates of `variance = "bootstrap"`: `"resample"` (default) draws
  the regression rows with replacement (an internal audit's units travel
  with their rows) and an external audit within its strata; `"frw"`
  (fractional random weights) keeps every unit and multiplies its weight
  by an Exp(1) draw scaled to mean 1 (within each stratum of an external
  audit), so that no replicate loses a rare class. Not available for an
  internal audit with design weights. A row with frequency weight \\w\\
  (also a 0/1 row of a grouped binomial response) counts as \\w\\ units:
  its fractional weight is a Gamma(\\w\\) draw, and `"resample"` draws
  \\N = \sum w\\ units, i.e. Multinomial(\\N, w/N\\) counts for the
  rows.

## Value

An object of class `"mc_control"`.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
