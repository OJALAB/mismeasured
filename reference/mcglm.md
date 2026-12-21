# Bias-Corrected GLM Estimation with Misclassified Covariates

Fits a GLM in which one covariate is observed through a misclassified
proxy and applies the bias-correction estimators of Battaglia,
Christensen, Hansen and Sacher (2025) and Yi, Yan, Liao and Spiegelman
(2019). The estimators are *naive* (uncorrected proxy-score), *BCA*
(additive bias correction), *BCM* (multiplicative bias correction), *CS*
(drift-corrected score), *CS-AKN* (Akazawa–Kinukawa–Nakamura corrected
score), *SUB* (subtraction correction, the default corrected estimator),
*EC* (expectation correction), *IL* (induced likelihood) and *one-step*
(joint mixture likelihood via RTMB). Both binary and multicategory
latent regressors are supported. Misclassification probabilities are
either supplied or, for SUB, EC, IL and CS-AKN, estimated from an
internal or external validation sample (argument `validation`; see
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md)).

## Usage

``` r
mcglm(
  formula,
  data = NULL,
  family = "poisson",
  method = c("naive", "bca", "bcm", "sub"),
  p01 = NULL,
  p10 = NULL,
  pi_z = NULL,
  Pi = NULL,
  K = NULL,
  iterate = FALSE,
  jacobian = c("analytical", "numerical"),
  fix_omega = NULL,
  vcov_corrected = TRUE,
  weights = NULL,
  J = NULL,
  homoskedastic = TRUE,
  optim_control = list(),
  z_hat = NULL,
  x = NULL,
  validation = NULL,
  misclass_formula = NULL,
  prevalence_formula = NULL,
  mc_control = control_mc()
)
```

## Arguments

- formula:

  Either a formula of the form `y ~ mc(z, Pi) + x1 + x2`, where
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) marks
  the misclassified covariate \\\hat Z_i\\ together with its
  misclassification matrix \\\Pi\\; or, when using the matrix interface,
  a numeric response vector of length \\n\\.

- data:

  A data frame (required for the formula interface). The variable named
  in [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  should be a [`factor`](https://rdrr.io/r/base/factor.html) or
  integer-valued vector with levels coded as \\0, 1, \dots, K-1\\.

- family:

  A [`family`](https://rdrr.io/r/stats/family.html) object or one of the
  strings `"poisson"`, `"binomial"`, `"gaussian"` (any \\K\\, all
  methods), or `"multinomial"` (`naive` and `onestep` only).

- method:

  Character vector of estimators to fit. Any subset of
  `c("naive", "bca", "bcm", "cs", "cs_akn", "sub", "ec", "il", "onestep")`;
  the default is `c("naive", "bca", "bcm", "sub")` (version 0.7.1 and
  earlier used `c("naive", "bca", "bcm", "cs")`). The `"sub"` entry
  selects the subtraction correction of Yi et al. (2019), which solves
  \\\sum_i \hat\xi_i\\Y_i - \nu(\hat Z_i, x_i; \psi)\\ = 0\\ with
  \\\nu(j, x; \psi) = \sum\_\ell \Pr(Z = \ell \mid \hat Z = j)\\
  \mu(\gamma\_\ell + \alpha^\top x)\\; it needs \\\Pi\\ and \\\pi_z\\
  (or \\p\_{01}, p\_{10}, \pi_z\\). `"ec"` and `"il"` select the
  expectation correction and the induced likelihood of Yi et al. (2019),
  which use the full response distribution (count response for poisson,
  0/1 for binomial) and need the same inputs as `"sub"`. The `"cs_akn"`
  entry selects the corrected score of Akazawa, Kinukawa and Nakamura
  (1998), built on the unbiased surrogate \\x = Q^{-1}(u - p_0)\\; it is
  a different estimator from `"cs"` (a corrected score in the sense of
  Nakamura, 1990, whereas `"cs"` subtracts the conditional expectation
  of the naive score given \\x\\). It needs only \\\Pi\\ (not \\\pi_z\\)
  and is unsupported for `family = "multinomial"`. It is the corrected
  score of Yi et al. (2019, eq. 17) and, unlike `"cs"`, `"sub"`, `"ec"`
  and `"il"`, does not assume that \\Z\\ is independent of \\x\\; the
  price is a larger variance. A nearly singular \\Q\\ is flagged
  according to `mc_control` (`kappa_max` for \\K \> 2\\, `sigma_min` for
  \\\|1 - p\_{01} - p\_{10}\|\\ when \\K = 2\\). With rates that vary by
  observation (supplied per observation or estimated with
  `misclass_formula`), \\\|1 - p\_{01}(x_i) - p\_{10}(x_i)\|\\ below
  `sigma_min` in any row (for \\K \> 2\\: the smallest singular value of
  \\Q(x_i)\\ below `sigma_min` or its condition number above
  `kappa_max`) stops the fit unless `on_ill = "none"`. With
  `misclass_formula`, use `"cs_akn"` only for accurate classifiers,
  whose estimated error rates stay far from chance at every observed
  covariate value: it inverts \\Q(x_i)\\ row by row, so a few rows where
  the classifier is close to guessing dominate the corrected score. In a
  simulation with \\K = 3\\ and error rates reaching about 0.5 at
  extreme covariate values the stop fired in about a third of the
  samples, and the fits it let through still had heavy-tailed standard
  errors. Otherwise use `"sub"`, `"ec"` or `"il"` with a prevalence
  model. When `"sub"`, `"cs"` or `"cs_akn"` finds no root, their
  estimates are `NA` and a warning reports a range test of the class
  means implied by \\\Pi\\ (see
  [`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  and
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)`(on_no_root = )`).
  With `on_no_root = "bound"` and the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term as
  the only covariate they are refitted with the class means held inside
  the range of the outcome instead.

- p01:

  False-positive rate \\p\_{01} = \Pr(\hat Z = 1 \mid Z = 0)\\ (`K = 2`
  only): one value, or one per observation (see *Covariate-dependent
  misclassification*). Auto-extracted from `Pi` when supplied.

- p10:

  False-negative rate \\p\_{10} = \Pr(\hat Z = 0 \mid Z = 1)\\ (`K = 2`
  only): one value, or one per observation. Auto-extracted from `Pi`
  when supplied.

- pi_z:

  Latent prevalence: a scalar \\\pi = \Pr(Z = 1)\\ or one value
  \\\Pr(Z_i = 1 \mid x_i)\\ per observation (`K = 2`), or a \\K\\-vector
  \\(\pi_0, \dots, \pi\_{K-1})\\ of class probabilities, in the order of
  the levels of a factor proxy or named by them (names are matched, as
  for `Pi`). If `NULL`, `pi_z` is estimated from `z_hat` and `Pi` by
  maximum likelihood (EM; equal to \\\Pi^{-1} \hat\pi\_{\text{obs}}\\
  when that is a valid probability vector, the boundary estimate with a
  warning otherwise). The standard errors of `"sub"`, `"cs"`, `"ec"`,
  `"il"` and `"onestep"` (fixed mixture weights) and of the range test
  then include its sampling variance; a boundary estimate is treated as
  known. `"cs_akn"` does not use the prevalence, and `"bca"` and `"bcm"`
  keep their drifting-regime variance. With a known `Pi`, `"ec"` and
  `"il"` are the same two-step estimator: the prevalence from the
  proxies, then the induced likelihood given it.

- Pi:

  The \\K \times K\\ misclassification matrix \\\Pi\_{j\ell} = \Pr(\hat
  Z = j - 1 \mid Z = \ell - 1)\\; columns must sum to 1. Extracted
  automatically from the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term
  when using the formula interface. Without dimnames, rows (proxy
  category) and columns (true category) are taken in the order of the
  factor levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable (or of the codes `0, ..., K-1`). When `Pi` has row or column
  names and the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable is a factor or character vector, they are matched to its
  levels *by name* (in any order), and names that are not the levels are
  an error.

- K:

  Number of latent categories. Auto-detected from `Pi` or, failing that,
  from the levels of `z_hat`.

- iterate:

  Logical. If `TRUE`, iterate the BCA/BCM updates to convergence. The
  iterated BCM solves the corrected score equation, so it equals `"cs"`
  and reports the CS sandwich. The iterated BCA is the fixed point of
  \\\psi = \hat\psi - \hat I(\hat\psi)^{-1} \hat m(\psi)\\; it equals
  `"cs"` for the identity link only. Convergence is recorded in
  `$convergence`; an iteration that does not converge (for BCM: the
  corrected score has no root) gives `NA` estimates with a warning, or
  an error with `control_mc(on_no_root = "error")`.

- jacobian:

  Character. Either `"analytical"` (default) or `"numerical"`. Controls
  how the drift Jacobian \\M = \partial m / \partial \psi\\ is evaluated
  for the multicategory (\\K \ge 3\\) BCM and CS estimators. The
  analytical form is exact and faster; the numerical form (forward
  differences) is provided as a fallback for cross-checking. The binary
  case (\\K = 2\\) always uses the analytical Jacobian.

- fix_omega:

  Logical or `NULL`, for the one-step estimator. If `TRUE`, the mixture
  weights \\\omega\_{j\ell} = \Pi\_{j\ell}\pi\_\ell\\ are fixed at the
  values implied by the misclassification probabilities; if `FALSE`,
  they are estimated jointly with \\\psi\\ via a softmax
  parameterization and the supplied probabilities are not used (a
  message says so). `NULL` (default) fixes the weights whenever the
  probabilities are available (`Pi`, also inside
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md), or
  `p01`, `p10` and `pi_z`, or `validation`) and estimates them
  otherwise; versions up to 0.7.1 defaulted to `FALSE` and ignored a
  supplied `Pi`. Free weights are identified by the response
  distribution only: a mixture of Poisson or of normal distributions is
  not Poisson or normal, but a mixture of Bernoulli (or multinomial)
  distributions is again one, so for a 0/1 or multinomial response the
  weights and \\\psi\\ are separated only through the functional form in
  the covariates. `mcglm` then warns: in a simulation with a 0/1
  response, \\n = 2000\\ and a true coefficient of 0.8 the free-weight
  estimates ranged from 0.5 to 15.

- vcov_corrected:

  Logical, for BCA and BCM with known probabilities. If `TRUE`
  (default), their variance is the sandwich of the estimating equations
  that define them, stacked with the naive score. It is valid at fixed
  misclassification probabilities: besides the naive score it carries
  the sampling variability of the estimated drift \\\hat m\\ and
  information \\\hat I\\, and the dependence of the correction on
  \\\hat\psi\\. If `FALSE`, the drifting-regime variance of Battaglia et
  al. (2025) is used, the naive sandwich \\A^{-1} C A^{-1}\\ at the
  naive estimate, which assumes misclassification probabilities that
  shrink with \\n\\ and is too small otherwise: in simulations with
  \\p\_{01} = 0.15\\, \\p\_{10} = 0.20\\ and \\n = 4000\\ its standard
  errors for \\\gamma\\ were 0.61 to 0.74 of the Monte Carlo standard
  deviation (BCM coverage 77–80%), against 0.95 to 1.03 for the default;
  at rates of 2–3% the two agree. Both share the same point estimate.
  Versions up to 0.7.1 defaulted to `FALSE`. With `validation` the
  stacked sandwich is always used and includes the estimated
  probabilities. Note that BCA keeps a first-order bias at fixed
  probabilities, which no variance repairs; use `"sub"`, `"cs"` or
  iterated BCM there.

- weights:

  Optional positive frequency weights of length \\n\\; numbers of trials
  for a binomial response given as a proportion (see the section on
  grouped binomial responses).

- J:

  Number of response categories (multinomial family only;
  auto-detected).

- homoskedastic:

  Logical. For one-step Gaussian fits, assume a single residual variance
  across mixture components; if `FALSE`, binary fits estimate one
  variance per latent class, while \\K \> 2\\ fits estimate one baseline
  variance and one pooled nonbaseline variance.

- optim_control:

  List of control parameters passed to
  [`nlminb`](https://rdrr.io/r/stats/nlminb.html) for the one-step
  estimator.

- z_hat:

  Integer vector of observed proxy values \\\hat Z_i \in \\0, \dots,
  K-1\\\\ (matrix interface only).

- x:

  Covariate matrix \\\[x_1, \dots, x_n\]^\top\\ of dimension \\n \times
  r\\; should include an intercept column when one is desired (matrix
  interface only).

- validation:

  Optional validation (audit) sample in which the true category is
  observed next to the proxy: a
  [`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  (with optional design weights, strata and Hajek/Horvitz–Thompson
  estimator), an
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result, or the list forms `list(z = true_codes, z_hat = proxy_codes)`
  (external) and `list(z = true_codes, index = regression_row_numbers)`
  (internal; proxies taken from those rows). Equivalently, pass an
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result inside the formula as `mc(z, estimate)`. Categories are matched
  to the levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable *by label* (factor, character, or numbers compared as labels;
  integer codes `0, ..., K-1` for an integer-coded proxy), and every
  true category must occur. Its effect depends on the method:

  `"sub"`

  :   \\\Pi\\ and \\\pi_z\\ are *estimated* (see
      [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
      and `mc_control`); supplying `Pi` (also inside
      [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)),
      `p01`, `p10`, or `pi_z` is then an error. With internal validation
      the validated rows enter the estimating equation through their
      true category, or through the design-weighted equation when the
      audit has user-supplied strata or weights (see
      [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)`(beta_equation = )`).
      The reported covariance is the stacked sandwich for the regression
      and misclassification parameters (or conditional on the latter
      with `control_mc(variance = "conditional")`); the estimates are in
      `$nuisance` and `$mc_estimate`.

  `"ec"`

  :   as `"sub"`: the estimated probabilities are plugged into the
      expectation-corrected score and the stacked sandwich propagates
      their uncertainty. With an external audit whose class shares
      differ from the main study's, use `control_mc(prevalence = "em")`:
      \\\Pi\\ then comes from the audit alone and \\\pi\\ and \\\psi\\
      from the main study (a two-step estimator). With the default
      `"validation"` the audit's shares are used for the main study.
      `"ec"` returns the solution on the boundary when a class mean
      implied by \\\Pi\\ lies outside the range of the outcome, where
      `"sub"`, `"cs"` and `"cs_akn"` have none (see
      [`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)).

  `"il"`

  :   the misclassification probabilities are estimated *jointly* with
      \\\psi\\ by maximising the likelihood of the main study and the
      validation sample, so the main study also informs \\\Pi\\ and
      \\\pi\\; the
      [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
      result only provides starting values. Internal validation rows
      contribute their complete-data likelihood; selection into an
      internal audit may depend on the observed \\(Y, \hat Z, x)\\ and
      design weights are not needed. External validation units
      contribute \\\log \Pi\_{\hat z z}\\ and, with
      `prevalence = "validation"`, \\\log \pi_z\\ (design weights,
      normalised to sum to \\n_V\\, give a pseudo-likelihood). The
      estimates are in `$nuisance$il`. With
      `control_mc(il_feedback = 0)` the main study does not inform
      \\\Pi\\ (it comes from the audit alone, with the design weights of
      an internal audit), and `fit$transport_test` tests whether the
      main study agrees with it.

  misclassification and prevalence models

  :   with `misclass_formula` or `prevalence_formula`, the methods use
      the per-row probabilities of the fitted models (see
      *Covariate-dependent misclassification*), e.g. `"sub"`, `"ec"` and
      `"il"` use \\\Pr(Z = \ell \mid \hat Z_i, x_i) \propto \Pr(\hat Z =
      \hat z_i \mid Z = \ell, x_i)\\ \pi\_\ell(x_i)\\. The coefficients
      are part of the stacked sandwich (`"il"`: of the joint
      likelihood). The models' variables come from `data` (formula
      interface) and, for an external audit, from
      `validation_sample(data = )`.

  `"cs_akn"`

  :   \\\Pi\\ is estimated from the validation sample and plugged into
      the unbiased surrogate; the stacked sandwich propagates its
      uncertainty. The prevalence is not used, so neither its source nor
      a dependence of \\Z\\ on \\x\\ matters; the design of the audit
      does (a \\\hat Z\\-stratified audit must be declared, otherwise
      \\\hat\Pi\\ is biased). With an internal audit selected on the
      proxy, the corrected score is biased among the rows that were not
      audited, so `beta_equation = "auto"` uses the design-weighted
      equation for every internal audit that is not a simple random
      sample; `"sub"` and `"ec"` are more precise for a \\\hat
      Z\\-stratified audit.

  `"cs"`, `"bca"`, `"bcm"`, `"onestep"`

  :   use the estimated probabilities as plug-ins (their point estimates
      do not use the audit's true categories; `"onestep"` uses fixed
      weights, `fix_omega = FALSE` is an error). Their covariance adds
      the uncertainty of the estimated probabilities through the stacked
      estimating functions, for any audit design: `"cs"` and `"onestep"`
      as Z-estimators, `"bca"` and `"bcm"` through their estimating
      equations stacked with the naive score. Probabilities supplied
      together with the audit must equal its estimates.

  With `NULL`, all methods condition on the supplied probabilities,
  including when `pi_z` is inferred from proxy frequencies.

- misclass_formula:

  Optional one-sided formula, e.g. `~ x1 + region`, for
  misclassification probabilities that depend on covariates, estimated
  from `validation` (see *Covariate-dependent misclassification* and
  `control_mc(misclass_slopes = )` for K \> 2). Errors that no
  validation unit shows are fixed at probability 0, with a warning (see
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md));
  `control_mc(misclass_prior = 1)` keeps the fit finite when an error
  type is absent at one level of a covariate or a level has no audited
  unit of a class. A variable of `misclass_formula` that
  `prevalence_formula` lacks gives a warning when a method that uses the
  prevalence (all but `"cs_akn"`) is requested: \\\Pr(Z \mid \hat Z,
  v)\\ then uses a prevalence that ignores \\v\\, which biases those
  methods when the true category depends on \\v\\; add the variable to
  `prevalence_formula`. `NULL` (default) estimates one misclassification
  matrix.

- prevalence_formula:

  Optional one-sided formula for a prevalence \\\Pr(Z = \ell \mid x)\\
  that depends on covariates, estimated from `validation` (with
  `control_mc(prevalence = "validation")`, design-weighted) or from the
  main study's proxies (`prevalence = "em"`); `"il"` estimates it
  jointly. `NULL` (default) estimates one prevalence vector.

- mc_control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object: how the misclassification probabilities are estimated from
  `validation` (prevalence source, diagnostics) and how their estimation
  enters the fit (`variance`, `beta_equation`). When `validation` is
  already an
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result, its own estimation settings are kept and only `variance`,
  `beta_equation` and `covariate_check` are taken from here.

## Value

An object of class `"mcglm"` with components:

- coefficients:

  Named list of coefficient vectors \\\hat\psi\\, one per method.

- vcov:

  Named list of asymptotic variance-covariance matrices, one per method
  (sandwich estimators from the paper's theorems).

- se:

  Named list of standard errors per method.

- naive_fit:

  The [`glm`](https://rdrr.io/r/stats/glm.html) object from the naive
  fit (`NULL` for multinomial).

- method, family, K, n, p:

  Metadata.

- weights:

  Frequency weights used (`NULL` if unweighted).

- loglik_onestep, npar_onestep, vcov_onestep, fix_omega:

  One-step log-likelihood, full optimized parameter count, variance, and
  whether the mixture weights were fixed (when `onestep` is fit).

- onestep_par:

  The optimised parameter vector of `"onestep"` (`theta`: coefficients,
  free mixture weights if any, log residual scale for the gaussian
  family) and `homoskedastic`; used by `estfun()` and `bread()`.

- na.action:

  Row numbers dropped for a missing value in the response, the proxy or
  a covariate (absent when there are none).

- trials:

  For a grouped binomial response: `n`, the number of rows of the data,
  and `row`, the data row of each 0/1 row of the fit.

- convergence:

  Named list with the convergence record of the iteratively solved
  methods (`converged`, `iterations` and, for the root-finding methods,
  the solver code `termcd`); `"bca"` and `"bcm"` have an entry when
  `iterate = TRUE`. `status = "boundary"` marks a solution on the
  boundary of the parameter space: a bounded refit
  (`control_mc(on_no_root = "bound")`), or an `"ec"` or `"il"` fit with
  a binomial or Poisson outcome whose class contrast exceeds 15 in
  absolute value (a class mean numerically at 0 or 1, no finite root),
  which is reported with `converged = FALSE`, a warning and `NA`
  standard errors.

- call, formula:

  The matched call and the formula (`NULL` if the matrix interface was
  used).

- covariate_tests:

  With an internal validation sample, the covariate checks: a data frame
  with one row per check (`check` `"prevalence"`: true category on
  \\x\\; `"misclassification"`: proxy on \\x\\ within each true class,
  `part` `"p01"`, `"p10"` or `"z = <level>"`, and `"all"` for the
  combined test), with `statistic`, `df`, `p.value`, `n` (validation
  units, frequency weights counted) and a `note` when a check could not
  be run. Checks run without design weights (an audit stratified on
  \\\hat Z\\ keeps the misclassification test valid) and are skipped
  when the audit has user-supplied design weights.

- replicates:

  With `control_mc(variance = "bootstrap")` or `"posterior"`: `type`,
  `B`, `failed` (refits that stopped with an error and were left out),
  `no_root` (per method, the replicates in which it had no root and was
  refitted with the class means held in the range of the outcome),
  `coefficients` (per method, a `B` x p matrix; a coefficient of a class
  held where its link is infinite is \\\pm\\`Inf`, an unknown one `NA`),
  `class_means` and `vcov_means` (per method that has inversion
  intervals, the replicates' unconstrained class means and their
  covariance) and `delta_kept` (methods that keep their delta-method
  covariance).

See
[`summary.mcglm`](https://ojalab.github.io/mismeasured/reference/summary.mcglm.md),
[`vcov.mcglm`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md),
[`confint.mcglm`](https://ojalab.github.io/mismeasured/reference/confint.mcglm.md),
[`predict.mcglm`](https://ojalab.github.io/mismeasured/reference/predict.mcglm.md),
and
[`logLik.mcglm`](https://ojalab.github.io/mismeasured/reference/logLik.mcglm.md)
for downstream methods.

## Model and notation

Let \\Y_i\\ denote a scalar response, \\x_i \in \mathbb{R}^r\\ a vector
of cleanly observed covariates (typically including an intercept), and
\\Z_i \in \\0, 1, \dots, K-1\\\\ a latent categorical regressor that is
observed only through a proxy \\\hat Z_i\\. For the binary case (\\K =
2\\) we let \\\xi_i = (Z_i, x_i^\top)^\top\\ and \\\hat\xi_i = (\hat
Z_i, x_i^\top)^\top\\; for \\K \> 2\\, \\Z_i\\ is dummy-encoded with
baseline category 0 and \\\xi_i = (d_i^\top, x_i^\top)^\top\\. The
parameter is \\\psi = (\gamma^\top, \alpha^\top)^\top\\, where \\\gamma
\in \mathbb{R}^{K-1}\\ are the coefficients on the (dummy-coded) latent
regressor and \\\alpha \in \mathbb{R}^r\\ the coefficients on \\x_i\\.
The conditional mean is \\E\[Y_i \| Z_i, x_i\] = \mu(\psi^\top \xi_i)\\
for \\\mu = g^{-1}\\ the inverse canonical link.

*Misclassification mechanism.* For \\K = 2\\, the mechanism is
summarized by the false-positive rate \\p\_{01} = \Pr(\hat Z = 1 \mid Z
= 0)\\, the false-negative rate \\p\_{10} = \Pr(\hat Z = 0 \mid Z = 1)\\
and the prevalence \\\pi = \Pr(Z = 1)\\. For \\K \> 2\\, by the \\K
\times K\\ matrix \\\Pi\_{j\ell} = \Pr(\hat Z = j - 1 \mid Z = \ell -
1)\\ (column-stochastic) and the prevalence vector \\(\pi_0, \dots,
\pi\_{K-1})\\. Misclassification is assumed nondifferential: \\\hat Z
\perp\\\\\\\perp (Y, x) \mid Z\\.

*Prevalence and covariates.* BCA, BCM, CS, SUB, EC and IL use \\\Pr(Z =
\ell)\\ and assume that \\Z\\ is independent of \\x\\; when the latent
category depends on the covariates they are biased (Yi et al., 2019,
Sections 3.5 and 4.3). All methods, CS-AKN included, also assume
misclassification probabilities that do not depend on \\x\\. With a
validation sample, `prevalence_formula` and `misclass_formula` model
both on covariates (see *Covariate-dependent misclassification*); with
known probabilities, `p01`, `p10` and `pi_z` can be given per
observation. For an internal validation sample, `mcglm` tests both
assumptions in the audit (`$covariate_tests`) and warns when \\p \<
0.01\\; see
[`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)`(covariate_check = )`.

*Estimators.* Let \\\hat\psi\\ solve the proxy score \\\hat U_n(\psi) =
n^{-1} \sum_i \hat\xi_i \\Y_i - \mu(\psi^\top \hat\xi_i)\\ = 0\\ (this
is the naive GLM estimator). Define the per-observation drift
\\m_i(\psi) = (-c_1 \delta_i(\psi),\\ -c_2 \delta_i(\psi)\\ x_i)^\top\\
with \\\delta_i(\psi) = \mu(\gamma + \alpha^\top x_i) - \mu(\alpha^\top
x_i)\\, \\c_1 = p\_{01}(1 - \pi)\\ and \\c_2 = p\_{01}(1 - \pi) -
p\_{10} \pi\\, and let \\\hat I(\psi) = n^{-1} \sum_i \dot\mu(\psi^\top
\hat\xi_i) \hat\xi_i \hat\xi_i^\top\\ and \\\hat M(\psi) = \partial \hat
m / \partial \psi^\top\\. Then:

- BCA::

  \\\hat\psi\_{\mathrm{bca}} = \hat\psi - \hat I(\hat\psi)^{-1} \hat
  m(\hat\psi)\\

- BCM::

  \\\hat\psi\_{\mathrm{bcm}} = \hat\psi - (\hat I(\hat\psi) + \hat
  M(\hat\psi))^{-1} \hat m(\hat\psi)\\

- CS::

  solves \\n^{-1} \sum_i \phi_i(\psi) = 0\\ with \\\phi_i(\psi) =
  \hat\xi_i \\Y_i - \mu(\psi^\top \hat\xi_i)\\ - m_i(\psi)\\

- SUB::

  solves \\n^{-1} \sum_i \hat\xi_i \\Y_i - \nu_i(\psi)\\ = 0\\ with
  \\\nu_i(\psi) = \sum\_\ell \Pr(Z = \ell \mid \hat Z_i)\\
  \mu(\gamma\_\ell + \alpha^\top x_i)\\. Since \\m_i(\psi) =
  E\_\psi\[\hat\xi_i\\Y_i - \mu(\psi^\top\hat\xi_i)\\ \mid x_i\]\\, CS
  subtracts the conditional expectation of the naive score given
  \\x_i\\, whereas SUB subtracts it given \\(\hat Z_i, x_i)\\; both have
  the same Jacobian and SUB has the smaller middle matrix, so SUB is at
  least as efficient as CS when the probabilities are known. (This
  comparison is the package's: Yi et al., 2019, Section 3.5, compare SUB
  with their corrected score, which is CS_AKN, and find SUB the more
  efficient in a logistic model with known probabilities.)

- EC::

  solves \\\sum_i \sum\_\ell \omega\_{i\ell}(\psi)\\ S\_{i\ell}(\psi) =
  0\\, the posterior mean of the complete-data score \\S\_{i\ell}\\ at
  \\Z_i = \ell\\, with weights \\\omega\_{i\ell} \propto \Pr(Z = \ell
  \mid \hat Z_i)\\ f(Y_i \mid Z = \ell, x_i; \psi)\\ (Yi et al., 2019,
  Section 3.3). It uses the full response distribution (Poisson,
  Bernoulli, or normal with a jointly estimated \\\sigma\\).

- IL::

  maximises the induced likelihood \\\prod_i \sum\_\ell \Pr(Z = \ell
  \mid \hat Z_i)\\ f(Y_i \mid Z = \ell, x_i; \psi)\\. Its score is the
  EC estimating function, so with known probabilities EC and IL coincide
  (and equal one-step with `fix_omega = TRUE`); they are the efficient
  estimators for a correctly specified response distribution. They
  assume that distribution within every class (one \\\sigma\\ for all
  classes in the Gaussian case) and are inconsistent when it is wrong,
  e.g. for overdispersed counts fitted as Poisson or skewed or
  heteroscedastic errors; SUB and CS_AKN need only the mean model. With
  a validation sample, EC plugs in the estimated probabilities while IL
  estimates them jointly with \\\psi\\ from the main study and the
  validation sample (Yi et al., 2019, Section 4.1).

- one-step::

  maximizes the integrated mixture likelihood \\\prod_i \sum\_\ell
  \pi\_\ell\\ \Pi\_{\hat z_i+1, \ell+1}\\ f(Y_i \mid Z = \ell, \psi)\\
  by automatic differentiation (RTMB).

Multicategory analogues replace \\(p\_{01}, p\_{10}, \pi)\\ with \\(\Pi,
\pi_z)\\ throughout; see Appendix B of Battaglia et al. (2025) for
explicit formulas.

*Inference.* All estimators report an asymptotic variance through
[`vcov.mcglm`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md):
\\A^{-1} C A^{-1}\\ for naive; for BCA and BCM the sandwich of their
estimating equations stacked with the naive score, which is valid at
fixed misclassification probabilities (see `vcov_corrected`;
`vcov_corrected = FALSE` gives \\A^{-1} C A^{-1}\\, the variance of the
theorems on bias-corrected estimators under drifting misclassification);
\\J^{-1} S J^{-\top}\\ for CS (Z-estimator sandwich, with \\J = -(\hat
I + \hat M)\\, \\S = E\[\phi_i \phi_i^\top\]\\), and the inverse Hessian
of the integrated log-likelihood for one-step. SUB and EC use the
Z-estimator sandwich \\J^{-1} S J^{-\top}\\ (EC with the Louis-identity
Jacobian), or, with a validation sample, the stacked sandwich for the
regression and misclassification parameters (Yi et al., 2019, Section
4.2). IL with a validation sample uses the sandwich of its joint
(pseudo-)likelihood.

## Required inputs by method

Only the chosen `method`s' inputs are validated; you do not have to
supply parameters for methods you are not fitting.

|  |  |  |
|----|----|----|
| **Method** | **Binary (K = 2)** | **Multicategory (K \> 2)** |
| `"naive"` | *none* | *none* |
| `"bca"`, `"bcm"`, `"cs"` | `p01`/`p10`/`pi_z`, or `Pi`, or `validation` | `Pi` and `pi_z`, or `validation` |
| `"cs_akn"` | `Pi` or `p01`/`p10`, or `validation` | `Pi`, or `validation` |
| `"sub"`, `"ec"`, `"il"` | `p01`/`p10`/`pi_z` or `Pi` (+ `pi_z`), or `validation` | `Pi` (+ `pi_z`), or `validation` |
| `"onestep"` (`fix_omega = FALSE`) | *none* (mixture weights estimated; not for 0/1 responses) | *none* |
| `"onestep"` (`fix_omega = TRUE`) | `p01`, `p10`, `pi_z`, or `Pi` | `Pi` (+ `pi_z`) |

## Grouped binomial responses and missing values

`weights` are frequencies: a row with weight \\w\\ stands for \\w\\
independent units with the same data. A binomial (or quasibinomial)
response may also be given as in
[`glm()`](https://rdrr.io/r/stats/glm.html): as
`cbind(successes, failures)` in a formula (frequency weights then
multiply the counts), or as the proportion of successes with `weights` =
number of trials. It is fitted as the equivalent 0/1 data – for each row
a row with `y = 1` and frequency weight successes and a row with `y = 0`
and frequency weight failures – so every method, its standard errors and
the validation-based variances are those of a call on the 0/1 rows: the
trials of a row are independent units that share the proxy and the
covariates (aggregated data). If a row is instead one unit observed
repeatedly, so that its trials share the true category, they are
correlated given the proxy and the standard errors are somewhat too
small, as they are for the 0/1 rows. The stored `n`, `y`, `xi_hat`,
`weights` and `estfun()` refer to the 0/1 rows (`trials$row` maps them
to the rows of the data), while
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) have one value
per row of the data; an internal `validation` unit is attached to both
rows of its data row. A row of a
[`cbind()`](https://rdrr.io/r/base/cbind.html) response without trials
contributes nothing and has `NA` fitted values and residuals. A response
strictly between 0 and 1 for which `weights * y` is not a whole number
of successes (or without weights) is a fractional response: the
estimating-equation methods are then quasi-likelihood fits with weights
read as frequencies (a warning says so when weights are given),
`"onestep"` warns that it has no likelihood, and `"ec"` and `"il"` are
an error.

Rows with a missing value (`NA`) in the response, in the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
(`z_hat`) or in a covariate (`x`) are dropped, as
[`glm()`](https://rdrr.io/r/stats/glm.html) does under the default
`na.action`, together with their `weights`, their per-observation `p01`,
`p10` and `pi_z` and their entry in an internal `validation` sample
(whose `index` is renumbered); the fit is identical to one on the
complete rows, and `na.action` in the result lists the dropped rows (its
attribute `"missing"` counts them by source) and
[`print()`](https://rdrr.io/r/base/print.html) reports them. The matrix
interface says how many rows were dropped;
`options(na.action = "na.fail")` makes them an error. An
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object built on an internal validation sample cannot follow dropped rows
and is an error in that case. Missing `weights`, missing values in the
variables of `misclass_formula` or `prevalence_formula`, and missing
values in `newdata` of
[`predict()`](https://rdrr.io/r/stats/predict.html) remain errors.

*Auto-derivations performed by* `mcglm`*:*

- If `Pi` is supplied with `nrow(Pi) == 2`, `p01 = Pi[2, 1]` and
  `p10 = Pi[1, 2]` are extracted.

- If `Pi` and `z_hat` are available but `pi_z` is not, `pi_z` is
  estimated by maximum likelihood from the observed proxy frequencies
  (`.mcglm_estimate_pi_z`).

- From `p01`, `p10`, and `pi_z`, the drift parameters \\c_1 =
  p\_{01}(1 - \pi)\\ and \\c_2 = c_1 - p\_{10}\pi\\ are computed
  automatically.

The formula interface (`y ~ mc(z, Pi) + ...`) extracts `Pi`
automatically and is the recommended entry point.

## Covariate-dependent misclassification

*Known probabilities (K = 2).* `p01`, `p10` and `pi_z` may be given as
one value per observation, \\p\_{01}(x_i)\\, \\p\_{10}(x_i)\\ and
\\\rho(x_i) = \Pr(Z_i = 1 \mid x_i)\\, for example predictions from a
model fitted elsewhere; scalars and vectors can be mixed. Each method
then uses them row by row: `"bca"`, `"bcm"` and `"cs"` the drift with
\\c_1(x_i) = p\_{01}(x_i)\\1 - \rho(x_i)\\\\ and \\c_2(x_i) = c_1(x_i) -
p\_{10}(x_i)\rho(x_i)\\, which is the conditional mean of the naive
score given \\x_i\\ under nondifferential misclassification; `"sub"`,
`"ec"` and `"il"` the predictive probabilities \\\Pr(Z_i = \ell \mid
\hat Z_i, x_i)\\; and `"cs_akn"` the surrogate \\(\hat Z_i -
p\_{01}(x_i)) / (1 - p\_{01}(x_i) - p\_{10}(x_i))\\, which needs only
the two rates. With a constant prevalence these methods (except
`"cs_akn"`) are biased when \\Z\\ depends on \\x\\; supplying
\\\rho(x_i)\\ removes that bias. The probabilities are treated as known:
the standard errors do not include their estimation uncertainty. Not
available for `"onestep"` (use `"il"`) or for `family = "multinomial"`;
per-observation rates cannot be combined with `Pi`, and with
`validation` they are estimated instead (below).

*Estimated probabilities.* With `validation`, `misclass_formula = ~ v`
fits, for each true category \\\ell\\, a multinomial logit of \\\hat Z\\
on \\v\\ with the correct classification as baseline, on the validation
rows with \\Z = \ell\\: for K = 2 the logits of \\p\_{01}(v)\\ and
\\p\_{10}(v)\\; for K \> 2 the slopes are shared by the errors of a
category unless `control_mc(misclass_slopes = "separate")`.
`prevalence_formula = ~ v` fits a multinomial logit of \\\Pr(Z = \ell
\mid v)\\. Both use the audit's design weights, which matter when the
audit is stratified on \\\hat Z\\. The methods then use the per-row
probabilities (for K \> 2, per-row matrices \\\Pi(v_i)\\ and
prevalences), and the coefficients of both models enter the stacked
sandwich (`variance = "bootstrap"` refits them); `"il"` estimates them
jointly with the regression. The covariates \\v\\ may include variables
outside the outcome model; this assumes \\Y \perp v \mid (Z, x)\\ and
misclassification that is nondifferential given \\(Z, x, v)\\. Every
corrected method except `"onestep"` accepts both formulas (the
prevalence model is not used by `"cs_akn"`, which suits accurate
classifiers only; see `method`).

## References

Nakamura, T. (1990). Corrected score function for errors-in-variables
models: methodology and application to generalized linear models.
*Biometrika*, 77(1), 127–137.
[doi:10.1093/biomet/77.1.127](https://doi.org/10.1093/biomet/77.1.127) .
Originating reference for the corrected-score concept.

Akazawa, K., Kinukawa, N. and Nakamura, T. (1998). A note on the
corrected score function adjusting for misclassification. *Journal of
the Japan Statistical Society*, 28(1), 115–123.
[doi:10.14490/jjss1995.28.115](https://doi.org/10.14490/jjss1995.28.115)
. Establishes the existence of a corrected score for misclassified
discrete covariates and gives explicit forms for normal, Poisson and
binary logistic GLMs; source of the `"cs_akn"` method.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002.
[doi:10.1515/ijb-2017-0002](https://doi.org/10.1515/ijb-2017-0002) .
Source of the subtraction correction (`"sub"`), expectation correction
(`"ec"`) and induced likelihood (`"il"`), and of their main
study/validation study designs.

Battaglia, L., Christensen, T., Hansen, S. and Sacher, S. (2025).
Inference for regression with variables generated by AI or machine
learning. *arXiv preprint arXiv:2402.15585*.
[doi:10.48550/arXiv.2402.15585](https://doi.org/10.48550/arXiv.2402.15585)
. Drifting-asymptotics framework for linear models with AI/ML-generated
covariates; originating reference for the BCA/BCM and one-step
estimators.

Warmuz, M. and Beręsewicz, M. (2026). Mass imputation inference for
non-probability samples with misclassified auxiliary variables. Working
paper. Extends the drifting-regime BCA/BCM to GLMs, derives the
corrected-score estimator under fixed misclassification probabilities
for binary and multicategory latent regressors with explicit drift
formulas, and gives the plug-in robustness conditions used here when
\\(\Pi, \pi)\\ are estimated from auxiliary data.

## See also

[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md) for
SIMEX and MC-SIMEX corrections;
[`mc`](https://ojalab.github.io/mismeasured/reference/mc.md) for the
formula-interface marker;
[`summary.mcglm`](https://ojalab.github.io/mismeasured/reference/summary.mcglm.md),
[`vcov.mcglm`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md),
[`confint.mcglm`](https://ojalab.github.io/mismeasured/reference/confint.mcglm.md).

## Examples

``` r
# --- Formula interface (binary misclassification, Poisson) ---
set.seed(42)
n  <- 2000
Pi <- matrix(c(0.90, 0.10,    # Pi[2,1] = p01 = 0.10
               0.15, 0.85),   # Pi[1,2] = p10 = 0.15
             nrow = 2, byrow = FALSE)
z      <- rbinom(n, 1, 0.4)               # latent Z, prevalence pi = 0.4
z_hat  <- z
z_hat[z == 0] <- rbinom(sum(z == 0), 1, 0.10)        # flip 0 -> 1
z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.15)    # flip 1 -> 0
x1 <- rnorm(n)
y  <- rpois(n, exp(0.8 * z + -0.5 + 0.7 * x1))
df <- data.frame(y = y, z = factor(z_hat), x1 = x1)

fit <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
             method = c("naive", "bca", "bcm", "cs"))
fit
#> 
#> Call:
#> mcglm(formula = y ~ mc(z, Pi) + x1, data = df, family = "poisson", 
#>     method = c("naive", "bca", "bcm", "cs"))
#> 
#> Family: poisson  |  n = 2000, K = 2, p = 3
#> Methods: naive, bca, bcm, cs
#> 
#> Coefficients:
#>              NAIVE    BCA      BCM      CS     
#> gamma         0.5653   0.7056   0.7538   0.7541
#> (Intercept)  -0.3709  -0.4394  -0.4629  -0.4675
#> x1            0.7121   0.7110   0.7107   0.7107
#> 
#> Degrees of Freedom: 2000 Total (i.e. Null);  1997 Residual
#> Null Deviance:     3663 
#> Residual Deviance: 2265  | AIC (naive): 5026 
summary(fit)
#> 
#> Call:
#> mcglm(formula = y ~ mc(z, Pi) + x1, data = df, family = "poisson", 
#>     method = c("naive", "bca", "bcm", "cs"))
#> 
#> Family: poisson  |  n = 2000, K = 2, p = 3
#> Methods: naive, bca, bcm, cs
#> z categories (Pi assumed in this order): 0 (baseline), 1
#> 
#> --- NAIVE ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.56529    0.04385   12.89   <2e-16 ***
#> (Intercept) -0.37092    0.03535  -10.49   <2e-16 ***
#> x1           0.71207    0.02039   34.92   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- BCA ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.70558    0.05499   12.83   <2e-16 ***
#> (Intercept) -0.43937    0.04024  -10.92   <2e-16 ***
#> x1           0.71102    0.02031   35.00   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- BCM ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.75378    0.05886   12.81   <2e-16 ***
#> (Intercept) -0.46289    0.04206  -11.01   <2e-16 ***
#> x1           0.71065    0.02036   34.91   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- CS ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.75410    0.05931   12.71   <2e-16 ***
#> (Intercept) -0.46751    0.04312  -10.84   <2e-16 ***
#> x1           0.71067    0.02035   34.92   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual deviance (naive): 2265  on 1997 degrees of freedom
#> AIC (naive): 5026
#> 
#> Bias correction (difference from naive):
#>              bca        bcm        cs       
#> gamma         0.140293   0.188490   0.188810
#> (Intercept)  -0.068454  -0.091968  -0.096587
#> x1           -0.001052  -0.001418  -0.001403
confint(fit, method = "cs")
#>                  2.5 %     97.5 %
#> gamma        0.6378614  0.8703408
#> (Intercept) -0.5520145 -0.3830021
#> x1           0.6707755  0.7505572

# Same problem with the AKN98 unbiased-surrogate corrected score
# (needs only Pi, not pi_z). The two CS variants give population-
# equivalent estimators and agree closely in large samples.
fit_akn <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
                 method = c("cs", "cs_akn"))
coef(fit_akn, method = "cs_akn")
#>       gamma (Intercept)          x1 
#>   0.7533845  -0.4645779   0.7088654 

# --- Subtraction correction with an external validation sample ---
# Pi and pi_z are estimated from (z_val, z_hat_val); mc() takes no matrix.
z_val     <- rbinom(300, 1, 0.4)
z_hat_val <- ifelse(z_val == 1, rbinom(300, 1, 0.85), rbinom(300, 1, 0.10))
fit_v <- mcglm(y ~ mc(z) + x1, data = df, family = "poisson",
               method = c("naive", "sub"),
               validation = list(z = z_val, z_hat = z_hat_val))
summary(fit_v)
#> 
#> Call:
#> mcglm(formula = y ~ mc(z) + x1, data = df, family = "poisson", 
#>     method = c("naive", "sub"), validation = list(z = z_val, 
#>         z_hat = z_hat_val))
#> 
#> Family: poisson  |  n = 2000, K = 2, p = 3
#> Methods: naive, sub
#> z categories (Pi assumed in this order): 0 (baseline), 1
#> 
#> --- NAIVE ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.56529    0.04385   12.89   <2e-16 ***
#> (Intercept) -0.37092    0.03535  -10.49   <2e-16 ***
#> x1           0.71207    0.02039   34.92   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- SUB ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.76592    0.07494  10.220   <2e-16 ***
#> (Intercept) -0.49920    0.05589  -8.933   <2e-16 ***
#> x1           0.71207    0.02039  34.917   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual deviance (naive): 2265  on 1997 degrees of freedom
#> AIC (naive): 5026
#> 
#> Bias correction (difference from naive):
#>              sub       
#> gamma         2.006e-01
#> (Intercept)  -1.283e-01
#> x1            2.586e-10
fit_v$nuisance$sub$Pi
#>      z
#> z_hat          0         1
#>     0 0.91573034 0.1803279
#>     1 0.08426966 0.8196721

# --- Matrix interface, supplying p01/p10/pi_z directly ---
x_mat <- cbind(1, x1)
fit2 <- mcglm(y, z_hat = as.integer(z_hat), x = x_mat,
              family = "poisson", method = c("naive", "cs"),
              p01 = 0.10, p10 = 0.15, pi_z = 0.4)

# --- Multicategory misclassification (K = 3) ---
# \donttest{
set.seed(3)
n   <- 1000
Pi3 <- matrix(c(0.8, 0.1, 0.1,
                0.1, 0.8, 0.1,
                0.1, 0.1, 0.8), 3, 3, byrow = TRUE)
pi3 <- c(0.5, 0.3, 0.2)
Z   <- sample(0:2, n, replace = TRUE, prob = pi3)
Zh  <- vapply(Z, function(z) sample(0:2, 1, prob = Pi3[, z + 1]), 0L)
x1  <- rnorm(n)
y   <- rpois(n, exp(c(0, 1.0, -0.9)[Z + 1] + 0.8 - 0.7 * x1))
fit3 <- mcglm(y, z_hat = Zh, x = cbind(1, x1), family = "poisson",
              method = c("naive", "cs"), Pi = Pi3, pi_z = pi3)
coef(fit3, method = "cs")
#>     gamma1     gamma2     alpha0     alpha1 
#>  1.0131271 -1.1437257  0.8162136 -0.7088909 
# }
```
