# Bias-Corrected Linear Model with Misclassified Covariates

Convenience wrapper around
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md) that
fixes the family to `"gaussian"` (identity link), giving a
misclassification-corrected linear-regression interface analogous to
[`lm`](https://rdrr.io/r/stats/lm.html). All arguments other than
`family` are forwarded to `mcglm` and carry the same meaning.

## Usage

``` r
mclm(
  formula,
  data = NULL,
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

## See also

[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md) for
the general GLM interface and the underlying methodology;
[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md) for
SIMEX/MC-SIMEX alternatives.

## Examples

``` r
set.seed(33)
n  <- 1000
Pi <- matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)
z  <- rbinom(n, 1, 0.4)
z_hat <- z
z_hat[z == 0] <- rbinom(sum(z == 0), 1, 0.1)
z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.1)
x1 <- rnorm(n)
y  <- -0.5 + 0.8 * z + 0.7 * x1 + rnorm(n, 0, 0.5)
df <- data.frame(y = y, z = factor(z_hat), x1 = x1)

fit <- mclm(y ~ mc(z, Pi) + x1, data = df)
summary(fit)
#> 
#> Call:
#> mclm(formula = y ~ mc(z, Pi) + x1, data = df)
#> 
#> Family: gaussian  |  n = 1000, K = 2, p = 3
#> Methods: naive, bca, bcm, sub
#> z categories (Pi assumed in this order): 0 (baseline), 1
#> 
#> --- NAIVE ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.61931    0.03542   17.48   <2e-16 ***
#> (Intercept) -0.44109    0.02203  -20.03   <2e-16 ***
#> x1           0.69747    0.01758   39.66   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- BCA ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.75130    0.04303   17.46   <2e-16 ***
#> (Intercept) -0.48301    0.02362  -20.45   <2e-16 ***
#> x1           0.69865    0.01777   39.31   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- BCM ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.78706    0.04516   17.43   <2e-16 ***
#> (Intercept) -0.49436    0.02407  -20.54   <2e-16 ***
#> x1           0.69897    0.01786   39.13   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> --- SUB ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.78699    0.04529   17.38   <2e-16 ***
#> (Intercept) -0.49432    0.02432  -20.32   <2e-16 ***
#> x1           0.69747    0.01758   39.66   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual deviance (naive): 299.1  on 997 degrees of freedom
#> AIC (naive): 1639
#> 
#> Bias correction (difference from naive):
#>              bca        bcm        sub      
#> gamma         0.131998   0.167752   0.167683
#> (Intercept)  -0.041921  -0.053276  -0.053230
#> x1            0.001178   0.001498   0.000000
```
