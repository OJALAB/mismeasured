# Changelog

## mismeasured (development version)

### Bug fixes

- [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  warns when `misclass_formula` uses a variable that
  `prevalence_formula` lacks and a method that uses the prevalence
  (`"sub"`, `"ec"`, `"il"`, `"bca"`, `"bcm"`, `"cs"`) is requested.
  Those methods then compute `P(Z | Z_hat, v)` with a prevalence that
  ignores `v` and are biased when the true category depends on `v`
  (`"sub"` +0.39 in a simulation); `"cs_akn"` does not use the
  prevalence ([\#32](https://github.com/OJALAB/mismeasured/issues/32)).

- `il` no longer reports non-convergence at a root. With an error cell
  that the audit did not see, `nleqslv` can stop on its step criterion
  (termination code 4 or 5) with the score just above its tolerance; 11%
  of such fits were reported as not converged. A fit is now accepted
  whatever the termination code when its score per unit is below 1e-6
  and a further Newton step would move no regression coefficient by more
  than 0.1% of its standard error, which still rejects fits stopped on a
  likelihood ridge towards a boundary solution
  ([\#35](https://github.com/OJALAB/mismeasured/issues/35)).

- The constant-prevalence EM (`control_mc(prevalence = "em")` and the
  prevalence estimated from proxy frequencies) now finishes on the
  boundary of the simplex with the face solver used for cell
  prevalences. When the maximum-likelihood prevalence has a zero class,
  EM converges very slowly and used to stop at a small positive value
  with `converged = FALSE`, `boundary = FALSE` and no warning. The class
  is now exactly 0, the Karush-Kuhn-Tucker conditions decide
  `converged`, the boundary is flagged (with the diagnostics’ warning),
  and
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  warns when the EM does not converge
  ([\#33](https://github.com/OJALAB/mismeasured/issues/33)).

- `ec` and `il` with a binomial or Poisson outcome no longer report a
  diverged solution as converged. When a class contrast exceeds 15 in
  absolute value (a class mean numerically at 0 or 1, so the estimating
  equation has no finite root), the fit gets `converged = FALSE`,
  `status = "boundary"`, `NA` standard errors and a warning; the
  boundary solution itself is kept. In a simulation of Yi et
  al.’s (2019) designs, 209 of 12 000 `ec` fits were reported as
  converged with \|gamma\| \> 10 or a standard error above 10 (\|gamma\|
  up to 1.5e5, standard errors from 0 to 4e11), 27 of them without any
  warning; 139 had \|gamma\| \> 15. The warm start of `ec` with a
  validation sample no longer raises its own “EC solver did not
  converge” warning
  ([\#31](https://github.com/OJALAB/mismeasured/issues/31)).

- **Bootstrap replicates count frequency weights as units**
  ([\#29](https://github.com/OJALAB/mismeasured/issues/29)). A row with
  frequency weight `w`, including the 0/1 rows of a grouped binomial
  response, was one unit in the replicates of
  `control_mc(variance = "bootstrap")`. Its fractional random weight
  (`bootstrap = "frw"`) is now a Gamma(`w`) draw, and
  `bootstrap = "resample"` draws `N = sum(w)` units (Multinomial
  counts). Before, the same data gave a bootstrap SE of 0.144 as unit
  rows and 1.67 as aggregated rows (up to 6e14 for `"ec"`); the four
  layouts (unit rows, aggregated rows, proportions with trial weights,
  [`cbind()`](https://rdrr.io/r/base/cbind.html)) now agree. A
  `cbind(successes, failures)` response no longer stops
  `variance = "bootstrap"` or `"posterior"`. Unweighted fits draw as
  before.

- **Bootstrap replicates without a root**
  ([\#30](https://github.com/OJALAB/mismeasured/issues/30)). A replicate
  or posterior draw in which `"sub"`, `"cs"` or `"cs_akn"` had no root
  was dropped silently (`$replicates$failed` stayed 0), so the bootstrap
  covariance and the percentile limits came from a selected subset; with
  `on_no_root = "bound"` the coefficient 1e-12 inside the bound (about
  -27 on the logit scale) entered both instead. Such a replicate is now
  refitted with the class means held in the range of the outcome,
  counted in `$replicates$no_root` and reported in a warning; a
  coefficient of a class held where its link is infinite is `-Inf` or
  `Inf` in that replicate, so its bootstrap standard error is `NA` and
  the percentile interval has an infinite end where the inversion
  interval has one. Inversion intervals with a bootstrap or posterior
  covariance use the replicates’ unconstrained class means: the
  class-mean interval of the audit’s example is \[0, 0.031\] (delta
  method \[0, 0.030\]) where it was \[0, 0.176\].

- **Percentile intervals**
  ([\#30](https://github.com/OJALAB/mismeasured/issues/30)).
  `confint(type = "percentile")` refuses posterior draws, which carry
  only the uncertainty of the misclassification probabilities, and warns
  when it has fewer than 1000 replicates (the default `B` is 200). A
  replicate with an unknown coefficient counts as lying beyond either
  limit.

- [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  with a `prevalence_formula` and `prevalence = "em"` honours
  `control_mc(em_maxit, em_tol)` in the EM that starts the joint solve
  ([\#48](https://github.com/OJALAB/mismeasured/issues/48)); it stopped
  after 300 iterations with a fixed tolerance. Whether it converged is
  in `$prevalence$em$converged`. The EM works on the distinct proxy x
  covariate patterns with their summed weights, with the same result: 11
  times faster for 20 000 rows with six covariate patterns.

- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  names the dummy of a single
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term by
  variable and level, as [`glm()`](https://rdrr.io/r/stats/glm.html) and
  several [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  terms do: `z1`, not `1`
  ([\#1](https://github.com/OJALAB/mismeasured/issues/1)). Code that
  selected `coef(fit)["1"]` must use `coef(fit)["z1"]`.

- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  with a misclassification matrix given as a number that has no valid
  fractional powers
  ([`check.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md)),
  which the simulation needs for `lambda > 0`, uses the nearest valid
  matrix from
  [`build.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
  with a warning that gives the largest change, as it already did for an
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result ([\#18](https://github.com/OJALAB/mismeasured/issues/18)). It
  stopped with “Powered misclassification matrix contains negative
  probabilities” from the C++ code; an estimated K = 10 matrix with 100
  audited units per class typically has no valid powers.

- Documentation and messages
  ([\#44](https://github.com/OJALAB/mismeasured/issues/44)):

  - [`?mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
    no longer attributes the comparison of `sub` and `cs` to Yi et
    al. (2019, Section 3.2); the argument is the package’s. Yi et al.
    (Section 3.5) compare `sub` with their corrected score, `cs_akn`.
  - `control_mc(variance = "conditional")` treats the prevalence as
    known too, not only the misclassification probabilities; the help
    says so.
  - The no-root message no longer says that a class mean within sampling
    noise of the bound is “probably at the bound”: the noise of an
    estimated Pi can push it across as well, and the message says so.
  - [`?mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
    and the vignettes state that `ec` and `il` assume the response
    distribution within every class (one sigma in the Gaussian case) and
    are inconsistent when it is wrong (overdispersed counts, skewed or
    heteroscedastic errors), and recommend `sub` when it is in doubt.

- A prevalence estimated from the proxies is no longer treated as known
  ([\#34](https://github.com/OJALAB/mismeasured/issues/34)):

  - With a known `Pi` and no `pi_z`,
    [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
    estimates the prevalence by EM from the proxy shares. The standard
    errors of `sub`, `cs`, `ec`, `il` and `onestep` (fixed mixture
    weights) now include its sampling variance, through its influence
    rows Pi^{-1}(e_i - p_hat). So do the range test of
    [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
    and the no-root message. `estfun()` includes the same term, so that
    `sandwich()` and `vcovCL()` agree with
    [`vcov()`](https://rdrr.io/r/stats/vcov.html). When the EM estimate
    lies on the boundary of the simplex it is still treated as known.
    Without other covariates, `sub`, `cs` and `cs_akn` give the same
    estimate with `pi = Pi^{-1} p_hat`, and now also the same standard
    errors, where the gamma_2 SE in the issue’s example was 0.0775,
    0.0806 and 0.0827. `bca` and `bcm` keep their drifting-regime
    variance.
  - `control_mc(variance = "posterior")` with `prevalence = "em"` or
    `"inverse"` now draws the main-study proxy shares from their
    Dirichlet posterior in every draw instead of holding them fixed.

## mismeasured 0.8.0

### Breaking changes

- **Latent prevalence from proxy frequencies** (when `pi_z` is not
  supplied) is now the maximum-likelihood (EM) estimate of Saerens,
  Latinne and Decaestecker (2002). It equals `Pi^{-1} p` when that is a
  valid probability vector, as before; otherwise it returns the boundary
  estimate with a warning instead of clamping to `[0.01, 0.99]`.

- **[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  now fit `method = c("naive", "bca", "bcm", "sub")` by default**
  instead of `c("naive", "bca", "bcm", "cs")`. Request `"cs"` explicitly
  to keep the previous corrected estimator.

- **The `c1` and `c2` arguments of
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  are removed.** The drift constants are always derived from `p01`,
  `p10` and `pi_z` (or `Pi`). They cannot determine `P(Z | Z_hat)`,
  which `"sub"`, `"ec"` and `"il"` need, and supplying them bypassed the
  input checks.

- **`"sub"`, `"cs"` and `"cs_akn"` return `NA` when they find no root.**
  Their solvers used to stop at a diverged iterate (coefficients near
  -44 000 in a K = 3 example) with only a “did not converge” warning.
  The estimates and covariance of such a method are now `NA`, and one
  warning explains the failure with a range test of the class means
  implied by `Pi` (see
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md));
  `control_mc(on_no_root = "error")` stops instead.

- **[`confint()`](https://rdrr.io/r/stats/confint.html) for `"sub"`,
  `"cs"` and `"cs_akn"` with the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term as
  the only covariate inverts a test of the class means** instead of
  giving Wald intervals on the link scale (`type = "auto"`;
  `type = "wald"` keeps the old ones). Far from a bound the two agree to
  about 0.01; near a bound the Wald intervals undercover. In a K = 3
  simulation with an external audit, the coverage of the coefficient of
  a class with mean 0.005, 0.01 or 0.02 was 59%, 70% and 86% for Wald
  and 94-95% for the new intervals.

- **Prevalence parameters of factor formulas are class shares.** With a
  `prevalence_formula` made of factors (e.g. `~ region`), or with
  `misclass_formula` and no prevalence formula,
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  reports the prevalence as the class shares of each cell
  (`pi[l,region]`, `pi[l]`) instead of multinomial logits
  (`alpha[l,...]`), and so does `fit$nuisance$il`. Estimates and
  standard errors of the regression are unchanged.

- **`vcov_corrected = TRUE` is now the default of
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and
  [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md).**
  The standard errors of `"bca"` and `"bcm"` are the sandwich of their
  estimating equations stacked with the naive score, which is valid at
  fixed misclassification probabilities. With `p01 = 0.15` and
  `p10 = 0.20` the previous default gave standard errors 59-77% of the
  sampling standard deviation of the coefficient of the misclassified
  covariate (coverage 76-88%); the new one gives 97-103% for gaussian,
  binomial and Poisson outcomes, K = 2 and 3, with and without
  `iterate = TRUE`. `vcov_corrected = FALSE` keeps the drifting-regime
  variance of Battaglia et al., which is adequate at error rates of a
  few percent and is now evaluated at the naive estimate (it equals
  `vcov(fit, "naive")`).

- **`"onestep"` uses the misclassification probabilities it is given.**
  `fix_omega` defaults to `NULL`: fixed mixture weights when `Pi` (or
  `p01`/`p10`, or a validation sample) is available, free weights
  otherwise. A `Pi` in `mc(z, Pi)` used to be ignored without a message.
  `fix_omega = FALSE` with supplied probabilities says so, and free
  weights with a binomial or multinomial response warn: such a response
  does not identify the mixture (median estimate 3.1, range 0.5-14.8,
  for a true 0.8 in a simulation).

- **A `Pi` with dimnames is matched to the levels of a factor proxy by
  name in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)**,
  as in
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md);
  names that are not the levels are an error. It used to be read by
  position, so a `Pi` labelled in another order than the factor levels
  gave wrong estimates silently. A `pi_z` named by the levels (K \> 2)
  is matched the same way.

- **Improved MC-SIMEX (`simex(method = "improved")`) is a
  corrected-moment estimator**, with a sandwich covariance that accounts
  for the estimated prevalence. Without other covariates and with
  `lambda = 0` it equals the correction factor of Sevilimedu and Yu
  times the naive estimate. With other covariates the estimates change:
  the method stays exact for the identity link when the misclassified
  covariate is correlated with them (the factor gave 0.82, 1.07, 0.70
  for a true 1, 1, 0.5), at the price of a less precise coefficient for
  an independent covariate. Standard errors ignored the estimation of
  the prevalence (64-79% of the sampling standard deviation in one
  setting; 100% now).

- **`lambda` of the improved method is the added misclassification**:
  the exponent of Sevilimedu and Yu is `1 + lambda`. The default is now
  `lambda = 0` with `B = 1` (the observed data, no simulation) instead
  of `lambda = 1`, whose variance was 2.6 to 5.2 times larger in
  simulations; `lambda = "optimal"` returns 0 instead of the lower edge
  of its grid.

- **`me(type = "berkson")` stops.** Remeasurement SIMEX does not correct
  Berkson error: the previous result was the classical correction (2.75
  for a true slope of 2 where the naive fit gave 2.01).

- **`control_mc(beta_equation = "auto")` chooses the unweighted equation
  only for audit designs known to keep the method’s score unbiased**: a
  simple random audit for every method, and an internal audit stratified
  by the proxy for `"sub"` and `"ec"`. `"cs_akn"` with a
  proxy-stratified internal audit was inconsistent (1.17 for a true 1 at
  n = 200 000) and now uses the design-weighted equation; internal
  audits with user-supplied strata or weights use it for `"sub"`, `"ec"`
  and `"cs_akn"`, which removes a bias of +0.20 in `"sub"` when the
  strata depend on the outcome and costs precision when they do not.
  `beta_equation = "yi"` restores the previous fit; with `"cs_akn"` and
  a proxy-stratified audit it warns.

- **[`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md)
  keeps the sampling fractions of a proxy-stratified audit.** It
  recomputed the design weights at the merged strata, which biased the
  merged `Pi` (by up to +0.15) and prevalence (by up to 0.09) when the
  strata were sampled at different rates. The merged audit keeps its
  unmerged strata; for an internal audit pass the unmerged main-study
  proxies in the new argument `z_hat` (`main_weights` for frequency
  weights).

- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  stops for a formula without an intercept that contains
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) terms
  (the reference dummy was dropped silently) and for
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) on a
  response that is not two-level with
  [`binomial()`](https://rdrr.io/r/stats/family.html).

### New features

- **[`confint()`](https://rdrr.io/r/stats/confint.html) for
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  objects** (also `fit$mc_estimate`). Wald intervals for the
  misclassification parameters, and an interval for the prevalence of
  every class in every cell of a factor `prevalence_formula` (one cell
  without a formula), including the reference class and classes fixed
  at 0. With `prevalence = "em"` each cell’s maximum likelihood is
  re-solved without the bound at 0 (with a constant `Pi` this is
  `Pi^{-1} p`), and its Wald interval, whose sandwich includes the
  estimation of `Pi`, is kept inside \[0, 1\]: a class at 0 gets \[0,
  upper\], an interior class the usual Wald interval, and an interval
  that misses \[0, 1\] is `NA` with a warning (the proxies do not fit
  the audit’s `Pi` there). With `prevalence = "validation"` the audit’s
  shares get Clopper-Pearson intervals at the effective sample size in
  the cell. In a K = 3 simulation with an external audit and a class
  with prevalence 0, 0.005, 0.01 or 0.03 in one cell (estimated at 0 in
  44%, 44%, 38% and 10% of samples under `"em"`), the new intervals
  covered 94%, 95%, 95% and 96% (`"em"`) and 100%, 99%, 99% and 97%
  (`"validation"`), where Wald intervals, which do not exist for a class
  at 0, covered 51-87% and 0-86%.

- **Pseudo-units for a misclassification model:
  `control_mc(misclass_prior = c)`.** When an error type never occurs at
  one level of a covariate (separation), or a level has no audited unit
  of a class, the maximum-likelihood logits of `misclass_formula`
  diverge or are not identified and every standard error is `NA`. With
  `c > 0`, each true class gets `c` pseudo-units per coefficient, spread
  over the distinct covariate patterns of the audit and the main study
  by their leverage (with factors, `c` per cell) and classified as the
  class’s audited units are overall: a Dirichlet-type penalty towards
  the class’s constant misclassification probabilities. The pseudo-units
  weigh as much as an audited unit of the class and also enter the
  sandwich’s meat, so a cell the audit says nothing about keeps the
  uncertainty of `c` units.
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
  every
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  method (including `"il"`, its analytic Jacobian and the transport
  test) and the bootstrap use them. In a K = 3 simulation with an
  external audit in which one class is never misclassified at one level
  and another has no audited unit there, `"ec"` had `NA` standard errors
  in all 200 samples without the prior; with `c = 1` they were finite
  and the class coefficients covered 99% and 96% (the first
  conservatively: mean standard error 0.080 against a standard deviation
  of 0.065). On data without these problems `c = 1` left coverage at
  95-96% and the bias below 0.011. The default `c = 0` keeps maximum
  likelihood.

- **Bounded refit with covariates.** `control_mc(on_no_root = "bound")`
  now also refits `"sub"`, `"cs"` and `"cs_akn"` in models with
  covariates besides the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term.
  The classes whose implied mean the range test places beyond the range
  of the outcome are held at the bound on every row (their coefficient
  sits where the mean is 1e-12 on every row, with no standard error),
  and the other coefficients solve the method’s estimating equations by
  iterated GMM with the method’s own optimal weight; with an audit the
  standard errors include the estimation of the probabilities. In a K =
  3 binary example with one covariate the three methods came within half
  a standard error of `"ec"`’s boundary solution. A reference class at
  the bound still gives `NA` (relevel the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable).

- **Bounded refit when `"sub"`, `"cs"` or `"cs_akn"` find no root.**
  With `control_mc(on_no_root = "bound")` and the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term as
  the only covariate, the method’s own estimating equations (linear in
  the class means there) are solved by weighted least squares with the
  class means held in the range of the outcome, as in the BCH method
  with bounds. Classes at a bound are listed in the warning,
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  `fit$convergence`; standard errors condition on them (with the
  uncertainty of estimated probabilities, as for the unconstrained
  methods). The least squares use
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
  when the suggested package quadprog is installed and
  `optim(method = "L-BFGS-B")` otherwise
  (`control_mc(bound_solver = )`); the class means not at a bound are
  then solved exactly, so both give the same estimate. In a K = 3
  example where the moment solution puts class 1 at -0.012, the three
  methods return class means within 0.0012 of `"ec"`’s boundary solution
  (0.298, 0, 0.597).

- **Intervals at a bound: `confint(type = "inversion")`.** In a model
  whose only covariate is the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term,
  the intervals of `"sub"`, `"cs"` and `"cs_akn"` invert the Wald test
  of the unconstrained class means (the solution of their linear system)
  and keep the class means in the range of the outcome; a coefficient of
  a class whose mean can be 0 gets an infinite lower limit. They also
  cover methods refitted with `on_no_root = "bound"`, whose coefficients
  at a bound have no standard error, and are `NA` with a warning when no
  class means in the range fit the data. The attribute `class_means`
  holds the intervals of the class means. Inverting the test keeps
  94-96% coverage for class means from 0 to 0.1, where the numerical
  delta method of the projection and subsampling fell to 52-87% near the
  bound.

- **Percentile intervals: `confint(type = "percentile")`** from the
  replicates of `control_mc(variance = "bootstrap")`. The warning for an
  ill-conditioned `Pi` now points to them.

- **`il` with `Pi` from the audit alone:
  `control_mc(il_feedback = 0)`.** The misclassification probabilities
  (or model) come from the audit and the regression and prevalence from
  the main study given them, the two-step estimator of latent-class
  analysis, so a misspecified outcome model cannot distort `Pi`; the
  standard errors cover both steps. The fit carries a score test of
  whether the main study agrees with the audit’s `Pi`
  (`fit$transport_test`, overall and by true class, also in
  [`summary()`](https://rdrr.io/r/base/summary.html)). In simulations it
  held its size (4.5% at 5% with a Gaussian outcome, 1.5% with a binary
  one) and rejected a drop in one class’s accuracy from 0.85 to 0.75 in
  78% (Gaussian) and 22% (binary) of samples; a bootstrap comparison of
  `"ec"` and `"il"` rejected 0-13%, because the two differ only at
  second order when both use the outcome to classify.

- **Faster `il`.** The Jacobian of the induced-likelihood score is
  analytic (Louis’ identity over the outcome, `Pi` and prevalence
  parameters, matching the numerical one to 1e-9), and the EM hands over
  to Newton steps at a looser tolerance: 10.7 s to 2.0 s for K = 5, n =
  20 000 with a prevalence formula, with estimates unchanged to 3e-9.

- **Dirichlet prior for cell prevalences.**
  `control_mc(prevalence_prior = c)` adds `c` pseudo-units, spread by
  the pooled prevalence, to every cell of a factor `prevalence_formula`
  (the posterior mode, in the audit’s shares and in the EM of
  `prevalence = "em"`). A class seen in any cell is then positive in
  every cell, so no cell is fixed at 0; the standard errors include the
  penalty. The default 0 keeps the per-cell maximum likelihood.

- **Shrinkage target weighted by the main study.**
  `control_mc(estimator = "eb", target = "main")` shrinks towards the
  pooled target with the accuracy averaged over the main study’s class
  shares (estimated by EM from its proxies) instead of the audit’s. When
  an external audit over-represents the classes that are hard to
  classify, the pooled target pulls the accurate classes down: in a K =
  5 simulation the main study’s average accuracy was underestimated by
  0.12 and `"sub"` found no root in 45 of 60 samples, against a bias of
  0.02 and no failure with `target = "main"`.

- **Fractional-random-weight bootstrap.**
  `control_mc(variance = "bootstrap", bootstrap = "frw")` multiplies
  every unit’s weight by an Exp(1) draw scaled to mean 1 (within each
  stratum of an external audit) instead of resampling, so no replicate
  loses a rare class of the audit.

- **The range test counts the audit’s uncertainty with a prevalence or
  misclassification model.** Its standard errors used to cover only the
  main study then, so a class mean at the bound within noise could be
  reported as “outside” (in an occupation example, -0.021 with SE 0.010
  instead of 0.030).

- **Prevalence by cell with exact zeros.** A `prevalence_formula` made
  of factors is saturated, and its prevalence is now estimated cell by
  cell on the probability scale: the design-weighted class shares of the
  audit, or with `control_mc(prevalence = "em")` the maximum-likelihood
  prevalence of each cell with exact zeros. A class that the audit never
  shows in a cell, or whose maximum-likelihood prevalence is 0, is fixed
  at 0 there with a warning;
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  list these cells. Sparse audits (e.g. K = 7 with one empty
  class-by-level cell) used to end with a non-converged prevalence model
  and `NA` standard errors; every free parameter now has a finite
  standard error. A cell of the main study without validation units is
  an error.

- **Range test of the implied class means.**
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  accepts an
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  fit and solves `E{Y 1(Z_hat = j)} = sum_l Pi_jl pi_l mu_l` for the
  class means `mu` (no link, no covariates), with delta-method standard
  errors that include the estimation of `Pi` and `pi`. A class mean
  outside the range of the outcome by more than two standard errors
  means that `Pi` does not fit the study (it does not transport, or the
  errors are differential); one outside by less is a mean at the bound
  within sampling noise. `"sub"`, `"cs"` and `"cs_akn"` have no root in
  either case, while `"ec"` returns the boundary solution.

- **Faster `"il"` with `misclass_formula`.** The prevalence step of its
  EM uses the closed-form class shares of each cell (one cell without a
  prevalence formula) instead of
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html):
  about 40% less time for K = 5 and K = 7 in the package tests, with the
  same estimates.

- **External audits under label shift.** The documentation of
  `control_mc(prevalence = )`,
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and the validation vignette recommends `"ec"` with
  `prevalence = "em"`, a two-step estimator that transports only `Pi`,
  for an external audit whose class shares differ from the main study’s.

- **Covariate-dependent misclassification with known probabilities (K =
  2).** `p01`, `p10` and `pi_z` accept one value per observation,
  `p01(x_i)`, `p10(x_i)` and `P(Z_i = 1 | x_i)`, for example predictions
  from a model fitted elsewhere. `"bca"`, `"bcm"` and `"cs"` use the
  drift with `c1(x_i) = p01(x_i) {1 - rho(x_i)}` and
  `c2(x_i) = c1(x_i) - p10(x_i) rho(x_i)`; `"sub"`, `"ec"` and `"il"`
  use `P(Z_i | Z_hat_i, x_i)` row by row; `"cs_akn"` uses the surrogate
  `(Z_hat_i - p01(x_i)) / (1 - p01(x_i) - p10(x_i))`. With a constant
  prevalence these methods (except `"cs_akn"`) are biased when `Z`
  depends on `x`; the per-observation prevalence removes that bias. Not
  available for `"onestep"` or the multinomial family; with `validation`
  the probabilities are estimated through `misclass_formula` and
  `prevalence_formula` instead.

- **Subtraction correction (`method = "sub"`)** following Yi, Yan, Liao
  and Spiegelman (2019, *Int. J. Biostat.*, <doi:10.1515/ijb-2017-0002>,
  Section 3.2). It solves `sum_i xi_hat_i {Y_i - nu_i(psi)} = 0`, where
  `nu_i` averages the class means over `P(Z | Z_hat_i)`, for any K, the
  poisson/binomial/ gaussian families and frequency weights. `"cs"`
  subtracts the conditional expectation of the naive score given `x`
  only; `"sub"` conditions on `(Z_hat, x)`, has the same Jacobian and a
  smaller middle matrix, and is therefore at least as efficient. Solver
  status is stored in `fit$convergence`.
  [`sandwich::estfun()`](https://zeileis.codeberg.page/sandwich/reference/estfun.html)
  and
  [`sandwich::bread()`](https://zeileis.codeberg.page/sandwich/reference/bread.html)
  support `"sub"` with known probabilities.

- **Expectation correction (`method = "ec"`) and induced likelihood
  (`method = "il"`)** following Yi et al. (2019, Sections 3.1, 3.3 and
  4). Both use the full response distribution (Poisson, Bernoulli, or
  normal with a jointly estimated sigma; `fit$nuisance$<method>$sigma`).
  The EC estimating function is the posterior mean of the complete-data
  score and equals the induced-likelihood score, so with known
  probabilities the two coincide (and equal `onestep` with
  `fix_omega = TRUE`, without needing RTMB). With a validation sample,
  `"ec"` plugs in the estimated probabilities (two-stage, stacked
  sandwich, design weights and both beta equations as for `"sub"`),
  whereas `"il"` maximises the joint likelihood of the main study and
  the validation sample over the regression and misclassification
  parameters (EM followed by Newton steps; sandwich variance). For
  internal audits `"il"` needs no design weights when selection depends
  on the observed outcome, proxy and covariates.

- **Sparse validation samples.** `control_mc(estimator = "eb")` shrinks
  each column of the estimated misclassification matrix towards a
  target, `Pi[, l] = (C[, l] + c T[, l]) / (n_l + c)` (Dirichlet
  posterior mean), with targets `"pooled"`, `"groups"` (`groups =`,
  e.g. ISCO major groups), `"loglinear"` (Poisson quasi-independence fit
  of the table) or `"matrix"` (`target_matrix =`), and the concentration
  `c` fixed or chosen by the Dirichlet-multinomial marginal likelihood
  (`concentration = "ml"`). Ill-conditioned targets are refused.
  `"dirichlet"` adds `alpha` to every cell. Inference uses the
  estimating function `C + c T - Pi (n + c)`, zero at the shrunk
  estimate, in the stacked sandwich; `"il"` adds the matching Dirichlet
  log-prior. `control_mc(on_ill = "regularize")` switches to `"eb"` when
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  flags the MLE.

- **[`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
  and
  [`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md).**
  When the classifier cannot separate two categories, shrinkage cannot
  help.
  [`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
  takes an
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result and proposes merges greedily. Each merge collapses `Pi`
  exactly: proxy rows are summed and true columns are averaged with the
  prevalences. The pair chosen is the one whose merge gives the largest
  smallest singular value (`criterion = "sigma_min"`, recommended) or
  the smallest condition number (`"kappa"`), restricted to `groups` when
  given. Merging continues while the
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  thresholds fail or the pair’s proxy distributions are not
  significantly different (likelihood-ratio homogeneity test, `alpha`).
  The second rule matters because sampling noise makes nearly identical
  columns of the estimated `Pi` look separated. It only suggests.
  [`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md)
  applies a mapping to the data’s proxy and to a
  [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md),
  including z_hat stratum sizes, keeping the baseline category first.

- **[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  accepts
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  results in
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md).**
  `mc(z, estimate)` and `mc(y, estimate)` (response misclassification)
  use the estimated matrix; categories are matched to the levels of the
  variable and an estimate built from the main study’s proxies must
  match the rows. Matrices without valid fractional powers are replaced
  by
  [`build.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
  with a warning. The improved method takes the prevalence from the
  estimate. The new `mc_variance = "draws"` (default) propagates the
  estimation uncertainty: the misclassification parameters are drawn
  `mc_draws` times from their estimated sampling distribution, SIMEX is
  rerun with common random numbers, and the results are combined by
  Rubin’s rule (`fit$vcov.conditional` keeps the conditional
  covariance). In simulations the propagated standard errors are
  calibrated (SE/SD 0.96) while the conditional ones understate (0.79).

- The improved MC-SIMEX prevalence from proxy frequencies is now the EM
  (maximum-likelihood) estimate, with a warning at the boundary instead
  of a silent floor.

- **Bootstrap and posterior variances.**
  `control_mc(variance = "bootstrap")` resamples the regression rows
  (keeping internal-audit membership) and external audits within strata
  and refits `B` times; `variance = "posterior"` (external audits,
  constant prevalence) draws `Pi` from its Dirichlet posterior and
  combines refits by Rubin’s rule (`"il"`, `"bca"` and `"bcm"` keep the
  delta-method covariance). `control_mc(seed = )` makes both
  reproducible without changing the global random-number state;
  `fit$replicates` holds the replicates.

- `"ec"` posterior weights are computed on the probability scale, so an
  empty cell in the estimated `Pi` no longer produces non-finite
  standard errors.

- **Estimated probabilities propagated for every plug-in method.** With
  a validation sample, `"cs"`, `"bca"`, `"bcm"` and `"onestep"`
  (`fix_omega = TRUE`) keep their point estimates but their covariance
  now includes the uncertainty of the estimated probabilities, through
  the stacked estimating functions of
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  (column-conditional `Pi` and the prevalence). `"bca"` and `"bcm"` are
  written as estimating equations stacked with the naive score, so the
  sampling variability of every average they use is included; previously
  their variance treated the probabilities as known and understated the
  standard errors (by up to 40% in simulations).
  `control_mc(variance = "conditional")` restores the conditional
  covariances.

- **`"cs"` validation covariance re-implemented.** The joint-cell
  formula (`(n/n_V) D Sigma_eta D'` plus the internal overlap terms) is
  replaced by the stacked sandwich. For an unweighted audit with the
  prevalence taken from it, the two are exact reparametrisations and
  give the same standard errors; in addition `"cs"` now accepts design
  weights, strata, Horvitz-Thompson prevalence, `prevalence = "em"` and
  frequency weights. Probabilities supplied together with a validation
  sample must equal the audit’s estimates (checked against the estimate
  object instead of the joint cells).

- **Covariate-dependent prevalence.**
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md),
  [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md) and
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  gain `prevalence_formula = ~ x1 + region`, which replaces the constant
  prevalence by a multinomial logit `P(Z | x)` (Yi et al., 2019, Section
  4.3), fitted with
  [`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) (now in
  Imports): on the validation sample (`prevalence = "validation"`,
  design-weighted; external audits supply covariates through
  `validation_sample(data = )`), by maximum likelihood from the main
  study’s proxies given `Pi` (`prevalence = "em"`), or jointly in
  `"il"`. Its coefficients enter the stacked sandwich. Every corrected
  method except `"onestep"` accepts it, for any K; for K \> 2, `"bca"`,
  `"bcm"` and `"cs"` use the per-row prevalence in their drift.
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  gains a `data` argument for the model’s variables.

- **Covariate-dependent misclassification estimated from an audit.**
  `misclass_formula = ~ x1` fits, for each true category, a logit of the
  proxy with the correct classification as baseline on the audited units
  of that category (design-weighted): for K = 2 the logits of `p01(v)`
  and `p10(v)`. The methods use the per-row probabilities:
  per-observation rates for K = 2, per-row misclassification matrices
  for K \> 2 (the predictive weights of `"sub"` and `"ec"`, the drift of
  `"bca"`, `"bcm"` and `"cs"`, a per-row `Q` in `"cs_akn"`). `"il"`
  maximises the joint likelihood over the regression and model
  coefficients. Without `prevalence_formula`, the prevalence is the
  audit’s (intercept-only model). The coefficients enter the stacked
  sandwich (internal and external audits, strata, design and frequency
  weights, `prevalence = "em"`, bootstrap). Not available for
  `"onestep"`, shrinkage estimators, `variance = "posterior"` or
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md).

- **Shared slopes for K \> 2.** By default the covariates of
  `misclass_formula` have one slope per true category, shared by its
  errors, and each error type has its own intercept: K(K - 1) + K(q - 1)
  coefficients for q design columns instead of K(K - 1)q, so covariates
  change how often a category is misclassified but not where its errors
  go. `control_mc(misclass_slopes = "separate")` fits slopes per error
  type. The shared model needs an intercept in the formula.

- **Errors missing from the audit are structural zeros.** With
  `misclass_formula`, an error type that no validation unit shows (true
  category l, proxy j) is fixed at probability 0 with a warning, instead
  of stopping
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md);
  [`print()`](https://rdrr.io/r/base/print.html) lists the fixed errors.
  Every true category still needs correctly classified validation units.

- **Averages of a covariate-dependent estimate are weighted.** The
  average `Pi` and `pi` that
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  (and `"il"`) report weight the main-study rows by `main_weights`, so
  frequency-weighted (aggregated) data give the same averages as the
  expanded data; averages over validation rows use their design weights.

- **`"cs_akn"` stops on a near-singular per-row transform.** With rates
  that vary by row (estimated, or supplied per observation), `"cs_akn"`
  stops when `|1 - p01(x) - p10(x)|` (K = 2), or the smallest singular
  value of `Q(x)` (K \> 2), falls below `control_mc(sigma_min = )` in
  any row, or the condition number of `Q(x)` exceeds `kappa_max`
  (`on_ill = "none"` fits anyway): a few such rows dominate its
  corrected score and inflate its standard errors. With
  `misclass_formula`, `"cs_akn"` is documented as suitable only for
  accurate classifiers: in a simulation with K = 3 and error rates
  reaching about 0.5 at extreme covariate values the stop fired in about
  a third of the samples, and the fits it let through still had
  heavy-tailed standard errors; `"sub"`, `"ec"` and `"il"` with a
  prevalence model were unaffected.

- **Checks of the constant-probability assumptions.** With an internal
  audit without design weights,
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  runs likelihood-ratio tests of `Z ~ x` (when a method needs the
  prevalence and there is no prevalence model) and of `Z_hat ~ x` within
  each true category (when there is no misclassification model), and
  warns at `p < 0.01`. The table is `fit$covariate_tests` and is printed
  by [`summary()`](https://rdrr.io/r/base/summary.html);
  `control_mc(covariate_check = "warn"/"error"/"none")` sets the action.
  In a `z_hat`-stratified audit the prevalence test is not interpretable
  when the misclassification check fails, and its warning is withheld.

- **`"cs_akn"` with validation samples.** The corrected score of
  Akazawa, Kinukawa and Nakamura (Yi et al., 2019, eq. 17) estimates
  `Pi` from an internal or external audit and propagates its uncertainty
  through the stacked sandwich (design weights and both beta equations
  as for `"sub"`). It needs only `Pi`, so it remains consistent when the
  latent category depends on the covariates, where `"cs"`, `"sub"`,
  `"ec"` and `"il"` are biased. The ill-conditioning warning for its
  matrix `Q`, which fired only above a condition number of 1e8, is
  replaced by the
  [`control_mc()`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  thresholds (`kappa_max`, or `sigma_min` for `|1 - p01 - p10|` when K
  = 2) and `on_ill`.

- **Validation samples for `"sub"`.** With a validation sample, `"sub"`
  estimates `Pi` and `pi_z` from it; internal validation rows enter
  through their true category. Standard errors come from a stacked
  sandwich over the regression and misclassification parameters; the
  latter are returned in `fit$nuisance$sub` and `fit$mc_estimate`, and
  `fit$validation_design` records the design. Supplying `Pi` (also
  inside
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)),
  `p01`, `p10` or `pi_z` together with a validation sample is an error
  for `"sub"`; use `mc(z)` without a matrix, or `mc(z, estimate)`.

- **Estimated misclassification matrices as objects.**
  [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  describes an internal (`index`) or external (`z_hat`) audit sample
  with optional design weights (inverse inclusion probabilities, e.g. an
  audit subsample of a nonprobability sample), strata
  (`strata = "z_hat"` for audits stratified by the predicted class) and
  a Hajek or Horvitz-Thompson estimator.
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  estimates `Pi`, the prevalence and `P(Z | Z_hat)` with a sandwich
  covariance;
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  flags ill-conditioned or thinly validated matrices. Pass the result as
  `mc(z, estimate)` or `validation = estimate`; the old list form is
  still accepted
  ([`as_validation_sample()`](https://ojalab.github.io/mismeasured/reference/as_validation_sample.md)).
  Audit categories may be factors, character vectors or numbers and are
  matched to the levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable by label, never by position; numeric codes for a model with
  non-numeric labels, and labels that are not categories of the model,
  are errors. Estimated matrices and prevalences are labelled by
  category.

- **`mc_control = control_mc()`** controls the prevalence source
  (`"validation"`, `"em"` from the main study’s proxies, `"inverse"`),
  whether the nuisance uncertainty is propagated (`variance = "delta"`)
  or conditioned on, and the regression equation for internal audits
  (`beta_equation`: Yi et al.’s true-score swap, or a design-weighted
  augmentation that stays unbiased for any known inclusion
  probabilities; the default picks the latter when design weights are
  given).

- **Documentation.** The mcglm vignette is rewritten for the full set of
  estimators: their estimating functions, what each needs and assumes,
  how they relate (`"sub"` dominates `"cs"`; `"ec"` and `"il"` coincide
  with known probabilities; structural versus functional methods), and
  how to choose. Two new vignettes cover validation samples and sparse
  audits, and
  [`vignette("cheatsheet")`](https://ojalab.github.io/mismeasured/articles/cheatsheet.md)
  compares the estimators side by side: what each conditions on, what it
  needs and what it costs. `"cs"` is no longer described as a corrected
  score, nor as population-equivalent to `"cs_akn"`; the Akazawa,
  Kinukawa and Nakamura

  1998. reference (<doi:10.14490/jjss1995.28.115>) is attributed to
        `"cs_akn"`. README and DESCRIPTION describe the new methods.

- When a validation sample is given without probabilities, `"bca"`,
  `"bcm"` and `"cs"` use the validation-sample proportions (for `"cs"`
  these are the empirical probabilities its validation covariance
  requires).

- [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  gains `validation` and `mc_control`, forwarded to
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md).

- `"cs"` and `"cs_akn"` with known probabilities record their solver
  status in `fit$convergence`, as `"sub"`, `"ec"` and `"il"` do.

### Bug fixes

- With `control_mc(variance = "posterior")`, `bca` and `bcm` now keep
  the stacked (delta-method) covariance that the documentation
  describes; they kept the conditional drifting-regime one, which
  ignores the estimation of `Pi` and `pi`.
- `estfun()` and `bread()` for `"cs"` with K \> 2 and
  `misclass_formula`/`prevalence_formula` now use the per-row
  probabilities the fit used, not their averages (the scores did not sum
  to zero at the estimate).
- An internal audit with `validation_sample(estimator = "ht", N = )` and
  `N` different from the main study’s total: the prevalence estimating
  function now has the point estimate as its root, so the sandwich is
  evaluated at the estimate.
- A non-saturated `prevalence_formula` without a maximum likelihood
  estimate (a class that no audited unit has at some level of a factor)
  now gives a warning that names the cells, instead of silent logits
  near -25 with meaningless standard errors.
- README: the Poisson MC-SIMEX example said “improved (default)”; the
  default outside the Gaussian family is “standard”. The Battaglia et
  al. and Israel et al. references now carry their DOIs.
- **Frequency weights.** When `pi_z` is estimated from the proxy
  frequencies it now uses the weighted frequencies (the weights were
  ignored). [`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the
  sum of the weights, so [`BIC()`](https://rdrr.io/r/stats/AIC.html)
  equals that of the expanded data; the naive Gaussian
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) treats the weights
  as frequencies ([`glm()`](https://rdrr.io/r/stats/glm.html) reads them
  as precisions); [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) report the degrees
  of freedom of the expanded data. Coefficients and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) of every method already
  equalled those of the expanded data.
- **Large frequency weights with a binomial outcome.**
  [`glm()`](https://rdrr.io/r/stats/glm.html) reads binomial weights as
  trial counts when it picks starting values, so weights in the
  thousands made the naive fit diverge (coefficients near 1e15), and
  every method of
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  that starts from it diverged too; the starting values of the
  multinomial `"onestep"` failed already at weights in the hundreds.
  Starting values now come from the weights rescaled to mean 1, so
  estimates no longer depend on the scale of the weights, and standard
  errors still treat them as frequencies.
- **Shared slopes for K \> 2 with large design weights** (new in this
  version) gave wrong misclassification rates for the same reason; the
  binary fit behind them now uses the weights rescaled to mean 1.
- Internal validation stratified by the proxy (`strata = "z_hat"`) with
  main-study frequency weights: the default stratum weights `N_h / n_h`
  now count the validated units with their frequency weights, as `N_h`
  does; `n_h` counted rows, which biased the estimated `Pi` used by
  `"bca"`, `"bcm"`, `"cs"` and `"cs_akn"` (`"sub"`, `"ec"` and `"il"`
  were unaffected).
- The likelihood-ratio test of association between the true category and
  the covariates in an internal validation sample counts the validated
  rows with their frequency weights.
- [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) gain `method`. A `method`
  argument was ignored before, and the one-step likelihood was used
  whenever it had been fitted.
- **Poisson MC-SIMEX at larger counts.** The C++ IRLS started from
  `log(mean(y))` in the first column of the design, which is a dummy and
  not the intercept in
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  designs, and never checked convergence: with mean counts around 50
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  returned coefficients such as 66.9 and -62.0 for a true 4 and 0.5,
  without a warning. It now starts as
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) does, checks the
  deviance with step-halving and warns when a simulated refit does not
  converge.
- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  with [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  terms no longer resets the caller’s random-number stream
  (`set.seed(seed)` made the data sets of a simulation loop identical
  after the first call); `seed` still makes a call reproducible.
- `me(mean = )` is subtracted before the noise is added, which corrects
  the intercept (1.13 instead of 1.00 in an example).
- Standard MC-SIMEX standard errors with a
  [`cbind()`](https://rdrr.io/r/base/cbind.html) response were too small
  by the square root of the number of trials.
- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  with `mc(z, estimate)` and the improved method takes the latent
  prevalence from the main-study proxies, not from the audit, so a
  different prevalence in the audit no longer biases it.
- Negative jackknife variances in
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  are reported as `NA` with a warning instead of a standard error of 0;
  [`refit()`](https://ojalab.github.io/mismeasured/reference/refit.md)
  keeps the Rubin-combined covariance after `mc(z, estimate)` draws;
  [`check.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md)
  and
  [`misclass()`](https://ojalab.github.io/mismeasured/reference/misclass.md)
  handle matrices with complex eigenvalues.
- `vcov_corrected = TRUE` omitted the dependence of the estimated
  information on the naive estimate (non-identity links) and used the
  one-step formula with `iterate = TRUE`. Iterated `"bcm"` reports the
  `"cs"` sandwich. Iterated `"bca"` and `"bcm"` record their convergence
  and return `NA` with a warning instead of a diverged iterate (values
  near 1e16 in small samples without a root).
- [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  with a grouped binomial response fits the equivalent 0/1 rows with
  frequency weights, for every method: `cbind(successes, failures)`
  (also with arithmetic inside, e.g. `cbind(s, total - s)`), or a
  proportion of successes with `weights` = trials. Estimates and
  standard errors equal those of the ungrouped data. A proportion with
  weights gave standard errors too small by about the square root of the
  number of trials and stopped for `"ec"` and `"il"`;
  [`cbind()`](https://rdrr.io/r/base/cbind.html) was not accepted.
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) stay per data
  row.
- The left-hand side of an
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  formula may be an expression, as in
  [`glm()`](https://rdrr.io/r/stats/glm.html) (`log(y) ~ ...`,
  `I(s / total) ~ ...`); only column names were accepted.
- Rows with a missing value in the response, the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable or a covariate are dropped in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  as in [`glm()`](https://rdrr.io/r/stats/glm.html), with their weights,
  per-observation probabilities and internal validation units
  (`fit$na.action`; [`print()`](https://rdrr.io/r/base/print.html)
  reports the counts by source, the matrix interface in a message;
  `options(na.action = "na.fail")` is honoured). A missing response used
  to give a wrong `n` and `NA` standard errors without an error; a
  missing proxy or covariate stopped.
- `estfun()` and `bread()` default to the method of
  [`coef()`](https://rdrr.io/r/stats/coef.html), and are now available
  for `"cs_akn"`, `"ec"`, `"il"` and fixed-weight `"onestep"` with known
  misclassification probabilities: `sandwich::sandwich(fit)` reproduces
  `vcov(fit)` for the first three and gives the robust covariance for
  `"onestep"` (whose [`vcov()`](https://rdrr.io/r/stats/vcov.html) is
  the inverse Hessian). Where the default method still has none (fits
  with a validation sample, free-weight `"onestep"`) they use the last
  fitted method that has them and name it in a message, so the result is
  not silently another method’s.
- One-step `"bcm"` with a numerically singular Jacobian warns and
  returns `NA` instead of estimates of the order of 1e14.
- `control_mc(il_feedback = 0)` respects the design of an internal
  audit: `Pi` is the design-weighted estimate of
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md).
  With an audit stratified by the proxy it was the unweighted audit
  proportion (diagonal 0.69/0.94 for a true 0.90/0.80) and the transport
  test rejected a `Pi` that transports by design.
- The transport score test of `il_feedback = 0` is evaluated at the fit
  under the null hypothesis. At the restricted fit it rejected too often
  with a small audit (13% at the 5% level for K = 3, n = 1500 and 400
  audited units; about 8% now, with a note when an error type has fewer
  than ten audited units). The null fit is now also found when the audit
  missed an error type (6.7% instead of 9.5% in such a design). With a
  0/1 outcome the test has little power and
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  warns.
- `control_mc(variance = "posterior")` follows the design of an external
  audit with unequal weights or strata, and no longer stops when `"il"`
  is the only corrected method.
- `estimate_mc(estimator = "eb")`: the covariance includes the estimated
  target and concentration. The standard errors collapsed as the
  estimate approached its target (12-18% of the sampling standard
  deviation in a K = 3 example with 300 audited units, 99-112% now), and
  the regression methods inherited it; `on_ill = "regularize"` is
  covered too.
- Internal audits drawn as simple random or proxy-stratified subsamples
  use the two-phase stratified variance in
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and the regression
  stack of `"sub"`, `"cs"`, `"cs_akn"`, `"bca"`/`"bcm"`, `"ec"` and
  `"il"`, including `estimator = "ht"`; the unit-level variance
  overstated the standard error of the prevalence by up to a factor of
  2.
- [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  gains `sampling = c("fixed", "poisson")`. An external audit drawn unit
  by unit with unequal probabilities has a random size, and the
  Horvitz-Thompson prevalence then needs the Poisson-sampling variance:
  the standard error was 78% of the sampling standard deviation when the
  default fixed size was assumed, 99.5% when `"poisson"` is declared
  (delta method, bootstrap and posterior).
- `method = "il"` with `estimator = "eb"` propagates the estimated
  target and concentration into its standard errors (for `Pi`, 13-20% of
  the sampling standard deviation before, 104-112% now).
- `estimator = "eb"` with a given `target_matrix` reported standard
  errors of zero when the concentration was estimated at its upper
  bound; it now reports those of the unshrunk estimate, which is
  conservative when the target holds.
- `control_mc(variance = "posterior")` with `estimator = "ht"` draws the
  prevalence as weighted totals over the frame size; the draws were
  Hajek ratios, off-centre and too dispersed.
- The range test of
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  uses the joint covariance of the class means and the misclassification
  estimate for internal audits and `prevalence = "em"`; its standard
  errors were overstated by 13-56%.
- [`confint()`](https://rdrr.io/r/stats/confint.html) for
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  objects gives Clopper-Pearson intervals for cells of `Pi` estimated as
  zero (the Wald interval was \[0, 0\]) and Beta-posterior intervals for
  `estimator = "dirichlet"`; the test of independence counts linearly
  independent covariate columns in its degrees of freedom.
- Documentation: `"sub"`, `"cs"` and `"cs_akn"` solve the same
  class-mean equations only when the prevalence is `Pi^{-1}` times the
  proxy shares; `"bcm"` is close to `"cs"` at fixed misclassification
  only for K = 2 or the identity link;
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) say what they return
  for corrected methods.
- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  with frequency weights: whole-number weights give exactly the
  estimates and standard errors of the expanded data for
  [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) terms
  and standard MC-SIMEX (the standard errors were 1.1 to 1.9 times too
  large); fractional weights use the degrees of freedom and simulation
  scale of the expanded data.
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) is the sum of the
  weights.
- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  with `mc(z, estimate)` gains `mc_variance = "delta"`, the default
  (`"auto"`) for the improved method with `lambda = 0`: the estimation
  of `Pi` enters by the delta method, with the covariance with the main
  study for internal audits. The draws were 50 to 300 times too
  dispersed when the prevalence of the audit differed from the main
  study’s. `"draws"` remains for standard MC-SIMEX and `lambda > 0`.
- `lambda = "optimal"` works for
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) terms
  with more than two categories.
- [`build.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
  returned, by default, a matrix whose columns did not sum to one (by up
  to 0.06) and that failed
  [`check.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md).
- A per-row
  [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) error
  standard deviation no longer fails when rows with missing values are
  dropped.
- Internal helpers whose help-page file names differed only by case are
  no longer documented separately (the pages overwrote each other on
  case-insensitive file systems).

## mismeasured 0.7.1

### New features

- **Estimated misclassification probabilities for the corrected score.**
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  gains a `validation` argument describing the sample used to estimate
  `Pi`/`pi_z` for `method = "cs"`: `list(z = , z_hat = )` for an
  independent external validation sample or `list(z = , index = )` for
  an internal simple random subsample of the regression rows. The CS
  sandwich then adds the validation term `(n / n_V) D Sigma_eta D'` and,
  for internal validation, the overlap terms `Gamma D' + D Gamma'`;
  point estimates and the other methods are unchanged. The supplied
  probabilities must be the empirical proportions from the validation
  sample.

## mismeasured 0.7.0

### New features

- **Safe factor handling.** Fitted `mcglm` objects store the factor
  levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable (`$z_levels`) and of the covariates (`$x_levels`);
  `predict(newdata)` recodes new data *against the training levels*
  (like `predict.lm`’s `xlev`), so subset or reordered factor levels in
  `newdata` no longer silently mis-map categories, and unseen levels
  raise an error.
  [`mc_parse_formula()`](https://ojalab.github.io/mismeasured/reference/mc_parse_formula.md)
  gains `z_levels` and `x_levels` arguments for the same purpose.

- **Informative coefficient names for formula fits**: alphas carry the
  `model.matrix` column names (`(Intercept)`, `x1`, `x2b`, …) and, for K
  \> 2 factor
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variables, gammas are labelled by level (`gamma_mid`, `gamma_high`).
  The matrix interface keeps the positional `gamma1`/`alpha0` names.
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the assumed
  category order (`z categories (Pi assumed in this order): ...`).

- **Empty-category guard**: a category declared in `Pi` (or `K`) with no
  observations in `z_hat` now fails immediately with an actionable error
  (its gamma is not identifiable and the drift correction depends on it)
  instead of producing an `NA` coefficient, a singular-matrix warning
  and a cryptic downstream failure. `pi_z` auto-estimation likewise
  refuses to fabricate a prevalence for an empty proxy category, and
  warns when the Pi-inversion needs material clamping.

- The rows/columns of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) matrix
  are documented to follow the factor level order
  ([`?mc`](https://ojalab.github.io/mismeasured/reference/mc.md),
  section “Category order”).

- **Ecosystem integration for `mcglm` fits.** `estfun()` and `bread()`
  methods are registered on the **sandwich** generics (note the
  corrected-score bread `(I + M)^{-1}` is not symmetric — see
  [`?estfun.mcglm`](https://ojalab.github.io/mismeasured/reference/estfun.mcglm.md)
  before assembling with
  [`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html);
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) already returns the
  correct sandwich `J^{-1} S J^{-T}/n`).
  [`lmtest::coeftest()`](https://rdrr.io/pkg/lmtest/man/coeftest.html)
  works out of the box, and **marginaleffects** (`avg_comparisons()`,
  `avg_slopes()`, …) is supported for formula-interface fits via
  registered `get_*`/`set_coef` methods.

- **[`predict.mcglm()`](https://ojalab.github.io/mismeasured/reference/predict.mcglm.md)
  gains `newdata`**: a data frame for formula fits (pass the true
  category to predict at it, e.g. on a validation or probability sample)
  or `list(z_hat = , x = )` for matrix fits.

- **[`mc_parse_formula()`](https://ojalab.github.io/mismeasured/reference/mc_parse_formula.md)
  exported**: public access to the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) formula
  parsing used by
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md),
  for packages building on mismeasured.

- The fitted `mcglm` object now stores the misclassification parameters
  (`$misclass`: `c1`, `c2`, `p01`, `p10`, `pi_z`, `Pi`).

### Breaking changes

- **[`coef.mcglm()`](https://ojalab.github.io/mismeasured/reference/coef.mcglm.md)
  without `method` now returns the default method’s coefficient vector**
  (consistent with [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html), and as required
  by `coeftest`/marginaleffects) instead of the list of all fitted
  methods. Use `coef(fit, method = "all")` for the previous behavior.

- **[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  default `method` is now family-dependent**: `method = NULL` resolves
  to `"improved"` only for
  [`gaussian()`](https://rdrr.io/r/stats/family.html) models with a
  single misclassified covariate, where the Sevilimedu & Yu (2026)
  correction is exact, and to `"standard"` otherwise. For non-identity
  links the improved correction is a first-order approximation that can
  be visibly biased when the misclassified variable’s effect is large;
  request it explicitly with `method = "improved"` if you want the
  previous behavior.

### Bug fixes

- **Improved MC-SIMEX variance rewritten.** The reported vcov previously

  1.  shrank to zero as `B` grew, (b) used the naive (lambda = 0) vcov
      instead of `Var(theta(lambda))`, and (c) applied only the first
      lambda’s correction transform. It is now the average over lambda
      of `T_l V(theta(lambda_l)) T_l'` (with per-lambda refits on
      `Pi^lambda` resampled designs) plus a between-replicate
      Monte-Carlo correction. SE/Monte-Carlo-SD calibration is ~1.0 for
      gaussian and binomial.

- **Grouped binomial `cbind(succ, fail)` responses** now propagate trial
  counts into every refit instead of fitting proportions with weight 1.

- **`NA` handling**:
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  drops incomplete rows (and their weights) once, up front, with a
  warning; previously the naive fit and the simulated refits could
  silently misalign rows.

### Minor fixes

- `confint.simex()` now uses t quantiles on `n - p` degrees of freedom,
  consistent with the t-based p-values in `summary.simex()`.
- `misclass(..., k = 0)` now returns the data unchanged; previously an
  elementwise `d^0` turned the eigenvalue matrix into a matrix of ones.
- The C++ gaussian dispersion estimate divides by `n - p` (matching
  [`stats::glm`](https://rdrr.io/r/stats/glm.html) residual df) instead
  of `sum(weights) - p`.
- Jackknife variance for MC-SIMEX uses the sample covariance across
  replicates, matching the continuous SIMEX jackknife.
- [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  gives an informative error when `Pi` is singular and `pi_z` must be
  estimated; estimated `pi_z` is now clamped on both sides.

### New guards (previously silent misbehavior)

- [`offset()`](https://rdrr.io/r/stats/offset.html) terms are rejected
  by
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  and
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  (they were honored by the naive fit but dropped by every refit).
- Non-canonical links (e.g. `binomial("probit")`) are rejected; they
  were silently fitted with the canonical link.
- [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  validates `z_hat` coding (integers in `{0, ..., K-1}`; no factors; `K`
  taken from `Pi` when a category is unobserved).
- [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  matrices are checked against the factor: `Pi` must be K x K for a
  K-level factor, and column names (when present) must match the levels.
- [`me()`](https://ojalab.github.io/mismeasured/reference/me.md)/[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variables may enter the formula only as bare main effects;
  interactions or transforms of them are rejected instead of silently
  using the unperturbed values.

## mismeasured 0.6.2

### Bug fixes

- **Standard MC-SIMEX now handles asymmetric K-level misclassification
  matrices with complex eigenvalues**. The C++ matrix-power routine now
  uses complex-safe eigendecomposition and validates powered transition
  matrices before resampling.

- **One-step [`logLik()`](https://rdrr.io/r/stats/logLik.html) now
  reports the full optimized parameter count** for AIC/BIC penalties,
  including estimated mixture weights and Gaussian residual scale
  parameters.

### Documentation

- Clarified that improved MC-SIMEX variance is conditional on the
  supplied, fixed misclassification matrix, and that K \> 2 Gaussian
  one-step heteroskedastic fits use a baseline versus pooled-nonbaseline
  variance parameterization.

## mismeasured 0.6.1

### Documentation

- **Vignettes split into three.**
  [`vignette("mismeasured")`](https://ojalab.github.io/mismeasured/articles/mismeasured.md)
  is now a brief getting-started overview; new
  [`vignette("simex")`](https://ojalab.github.io/mismeasured/articles/simex.md)
  covers SIMEX/MC-SIMEX in depth (continuous ME, Berkson, multiple
  covariates, response misclassification, weights, C++ backend, variance
  estimation); new
  [`vignette("mcglm")`](https://ojalab.github.io/mismeasured/articles/mcglm.md)
  covers
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  with the underlying drift / corrected-score / one-step theory, the two
  CS formulations (drift vs AKN98 unbiased surrogate), the multicategory
  case, and a method-selection guide.

## mismeasured 0.6.0

### New features

- **`method = "cs_akn"`**: a new corrected-score formulation following
  Akazawa, Kinukawa & Nakamura (1998). The unbiased-surrogate
  construction produces an unbiased estimating equation that needs only
  the misclassification matrix – not the latent prevalence . Supports
  binary and multicategory misclassification for Gaussian (closed form),
  Poisson, and Binomial families; complements the existing
  `method = "cs"` (drift-corrected score). The two methods are
  population-equivalent and agree closely in finite samples; `cs_akn` is
  preferable when is unknown or unreliable.

- **References updated**:
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  now cites Nakamura (1990), Akazawa, Kinukawa & Nakamura (1998),
  Battaglia et al. (2025), and the package theory note (Warmuz &
  Beręsewicz, 2026).

## mismeasured 0.5.4

### New features

- **Analytical Jacobian for K-class drift in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)**:
  the BCM and CS estimators in the multicategory case () now use a
  closed-form block expression for by default, matching the binary case.
  The previous forward-difference numerical Jacobian remains available
  as `jacobian = "numerical"` (e.g. for cross-checking). No change to
  the binary case.

### Bug fixes

- **Variance for binary `cs` / corrected `bca`/`bcm` works under the
  `c1`/`c2`-only path**. Previously the variance helpers recomputed from
  individual probabilities, so users who supplied `c1`/`c2` directly
  (without `p01`/`p10`/`pi_z`) silently lost the standard errors with a
  warning. The helpers now accept `c1`/`c2` directly and fall back to
  deriving them from the probabilities only when needed.

- **`R/RcppExports.R` regeneration is stable across Rcpp versions**. The
  C++ default arguments `Rcpp::IntegerVector(0)` /
  `Rcpp::NumericVector(0)` on `simex_sim_cpp()` and
  `mcsimex_multi_sim_cpp()` were translated by some versions of
  [`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html)
  to undefined R identifiers (`integerVector(0)` / `numericVector(0)`),
  breaking the multi-mc SIMEX path whenever a contributor ran
  `devtools::document()`. The C++ defaults were removed; R-side callers
  now always pass empty vectors / matrices explicitly.

### Test coverage

- Line coverage raised from 73.3% to 91.3%. New tests cover frequency
  weights across all
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  methods and families, `vcov_corrected = TRUE`, the multinomial
  response family, the multicategory one-step estimator,
  `iterate = TRUE` for K 3, the direct `c1`/`c2` path, Gaussian /
  Berkson / loglinear extrapolation paths in
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md),
  and the S3 surface (`plot`/`print`/`summary`/`formula`) of both
  estimators.

## mismeasured 0.5.3

- Interim build (source tarball only; never tagged in the repository).
  Introduced the analytical Jacobian for K-class drift in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md),
  released and documented under 0.5.4 above.

## mismeasured 0.5.2

### Bug fixes

- **Improved MC-SIMEX no longer crashes on asymmetric** : the internal
  helper
  [`.mat_power_r()`](https://ojalab.github.io/mismeasured/reference/dot-mat_power_r.md)
  raised whenever the eigendecomposition of produced complex
  eigenvalues. This was triggered by K-level estimated- workflows
  (e.g. multicategory misclassification with a small validation sample).
  Two underlying bugs were fixed:
  - `sign(d)` was called on complex eigenvalues, which is undefined.
  - `abs(d)^power * sign(d)` is not equal to `d^power` for negative or
    complex `d`; the principal branch `d^power` is now used instead.
    Integer powers (e.g. , the only one needed for the default lambda =
    1 in improved MC-SIMEX) are now computed by exact matrix
    multiplication, avoiding eigendecomposition entirely. In a
    reproducer (Scenario III of the paper, K = 4, n = 5000, validation
    subsample of 500), the number of successful Monte Carlo replicates
    went from 1/30 to 30/30.

## mismeasured 0.5.1

### New features

- **Asymptotic inference for
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)**:
  each fitted method (`naive`, `bca`, `bcm`, `cs`, `onestep`) now
  carries its own asymptotic variance-covariance matrix and standard
  errors. Variance estimators follow Battaglia, Christensen, Hansen and
  Sacher (2025): the drifting-regime sandwich for naive/BCA/BCM
  (Theorems on two-step and BC), the Z-estimator sandwich for CS, and
  the inverse Hessian for the one-step mixture-likelihood estimator.

- **`vcov_corrected` argument**: when set to `TRUE`, the BCA/BCM
  variance accounts for the additional uncertainty due to the estimated
  drift correction (joint score-and-drift sandwich). The default
  (`FALSE`) returns the asymptotic variance from the paper’s theorems.

- **glm-style S3 methods for `mcglm` objects**:
  [`summary()`](https://rdrr.io/r/base/summary.html) (Wald table per
  method with z-values and p-values),
  [`print()`](https://rdrr.io/r/base/print.html) (call / family /
  coefficient table / null + residual deviance / AIC),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html)
  (response/pearson/deviance),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) (naive and onestep),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`family()`](https://rdrr.io/r/stats/family.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html), plus
  [`se.mcglm()`](https://ojalab.github.io/mismeasured/reference/se.mcglm.md)
  for standard errors. All accept a `method = ...` argument to select
  the estimator.

## mismeasured 0.5.0

### Bug fixes

- **`RcppExports.R` invalid defaults**: `compileAttributes()` generated
  `integerVector(0)`, `numericVector(0)`, and `matrix(0, 0)` as default
  argument values in the R wrappers for `mcsimex_multi_sim_cpp` and
  `simex_sim_cpp`. These are not valid R expressions, causing runtime
  errors when the functions were called with default arguments. Fixed to
  `integer(0)`, `numeric(0)`, and `matrix(0, nrow = 0, ncol = 0)`.

### Documentation

- Updated README to use the
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  formula interface (`y ~ mc(z, Pi) + x1`) instead of the matrix
  interface.

## mismeasured 0.4.0

### New features

- **[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  for bias-corrected GLMs**: added
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  implementing analytical bias correction for GLMs with misclassified
  covariates following Battaglia, Christensen, Hansen and Sacher (2025).
  Supports five estimation methods (naive, BCA, BCM, corrected score,
  one-step), binary and multicategory misclassified covariates,
  Poisson/Binomial/Gaussian families, and multinomial response models.

- **Formula interface for
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)**:
  `y ~ mc(z, Pi) + x1 + x2` syntax with automatic extraction of the
  misclassification matrix and optional auto-estimation of true
  prevalence `pi_z` from observed data and Pi.

## mismeasured 0.3.0

### New features

- **K-level improved MC-SIMEX**: `method = "improved"` now supports a
  single K-level misclassified covariate with a fixed, known
  misclassification matrix. The implementation estimates latent category
  probabilities from observed category frequencies, builds the K-level
  dummy-coefficient correction matrix, and applies the corresponding
  intercept adjustment. Binary fits keep the existing `c.lambda` output;
  K-level fits expose `pi.vec` and `correction.matrix`.

## mismeasured 0.2.1

### Bug fixes

- **MC design-matrix construction preserves formula semantics**: the
  MC-SIMEX path previously used
  [`all.vars()`](https://rdrr.io/r/base/allnames.html) +
  [`reformulate()`](https://rdrr.io/r/stats/delete.response.html) to
  build the non-mc covariate matrix, which silently dropped
  [`I()`](https://rdrr.io/r/base/AsIs.html) transformations,
  interactions, offsets, and explicit intercept choices. For example,
  `y ~ mc(z, Pi) + I(x^2)` was fitted as `y ~ z + x`. Now uses
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) on the
  clean formula and removes mc-variable columns via the `assign`
  attribute, preserving all formula semantics.
  ([\#6](https://github.com/OJALAB/mismeasured/issues/6))

- **`predict.simex()` factor level mismatch**: predicting with `newdata`
  containing only a subset of mc factor levels (e.g., only level `"1"`)
  could misassign the baseline, producing wrong predictions. Now
  enforces training factor levels stored on the fitted object. The
  multi-mc predict path also switched from
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) (wrong
  column order) to the same manual dummy construction used during
  fitting. ([\#6](https://github.com/OJALAB/mismeasured/issues/6))

- **[`refit()`](https://ojalab.github.io/mismeasured/reference/refit.md)
  design-matrix mismatch for multi-MC models**:
  [`refit()`](https://ojalab.github.io/mismeasured/reference/refit.md)
  used `naive.model$x` for multi-mc and response+mc fits, but that
  matrix has different column ordering than the package’s manual
  `[dummies | x_mat]` layout. Fitted values and variance estimates could
  be computed against the wrong columns. Now uses stored `xi.hat`
  directly. ([\#6](https://github.com/OJALAB/mismeasured/issues/6))

### Improvements

- **MC matrix validation**: misclassification matrices now reject
  entries outside `[0, 1]` (previously only checked column sums).
  ([\#6](https://github.com/OJALAB/mismeasured/issues/6))

### Packaging

- Removed tracked object files (`src/*.o`) from git.
- Added `theory/`, `src/symbols.rds`, `.DS_Store` to
  `.Rbuildignore`/`.gitignore`.
- Lowered `CXX_STD` from `CXX17` to `CXX11` for broader platform
  portability.

## mismeasured 0.2.0

### Documentation

- Added package vignette “Correcting measurement error and
  misclassification with mismeasured” with 10 worked examples covering
  all error types, families, and features.

### New features

- **Multiple
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  terms**: formulas like `y ~ mc(z1, Pi1) + mc(z2, Pi2) + x` are now
  supported with the standard MC-SIMEX method. Each misclassified
  covariate is resampled independently. A new C++ function
  `mcsimex_multi_sim_cpp` handles the multi-variable simulation.

- **Response misclassification**:
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) can now
  be used on the left-hand side of the formula,
  e.g. `mc(y, Pi_y) ~ mc(z, Pi_z) + x`. The response is resampled
  alongside covariates at each simulation replicate. Supports
  response-only mc, or combined response + covariate mc. Runs in C++.

- **Berkson measurement error**: `me(x, sd, type = "berkson")`
  implements the Berkson SIMEX correction, where the simulation step
  subtracts noise instead of adding it.

- **Non-zero mean measurement error**: `me(x, sd, mean = mu)` supports
  systematic (non-zero mean) measurement error in the SIMEX simulation.

- **Frequency weight tests**: added test suite for the `weights`
  argument covering expanded-data equivalence and family-specific cases.

### Bug fixes

- **ME-SIMEX jackknife variance**: the variance estimator for
  [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) terms
  was using the naive model’s vcov at all lambda levels instead of the
  mean of model-based vcov across B simulation refits. This caused
  severe SE underestimation (~63% CI coverage). Fixed by computing
  `(X_sim' W X_sim)^{-1}` in C++ at each replicate and accumulating the
  average. SE ratio vs CRAN `simex` is now ~1.0.

- **[`glm()`](https://rdrr.io/r/stats/glm.html) weights NSE bug**:
  passing `weights` to [`glm()`](https://rdrr.io/r/stats/glm.html)
  inside `.simex_continuous()` and `.simex_discrete()` failed because
  [`glm()`](https://rdrr.io/r/stats/glm.html) uses non-standard
  evaluation and found
  [`stats::weights`](https://rdrr.io/r/stats/weights.html) (a function)
  instead of the local variable. Fixed by storing weights as `.wt` in
  the data frame.

### Internal

- `mcsimex_multi_sim_cpp` extended with optional response mc parameters
  (`y_z_hat_r`, `Pi_y_r`, `K_y`) for C++-level response resampling.
- `simex_sim_cpp` extended with `error_type_r` and `me_mean_r`
  parameters for Berkson and non-zero mean error.
- `simex_sim_cpp` now returns a list with `theta` (coefficient matrix)
  and `vcov_model` (per-lambda average model vcov) for correct jackknife
  variance.
- [`refit()`](https://ojalab.github.io/mismeasured/reference/refit.md)
  refactored via
  [`.refit_build_xi_hat()`](https://ojalab.github.io/mismeasured/reference/dot-refit_build_xi_hat.md)
  to handle single-mc, multi-mc, and response-mc configurations.
