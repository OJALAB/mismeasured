# Changelog

## mismeasured (development version)

### New features

- **Subtraction-correction estimator (`method = "sub"`).** Implements
  the subtraction-correction method of Yi, Yan, Liao and Spiegelman
  (2019, <doi:10.1515/ijb-2017-0002>) in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  for binary (`K = 2`) and multicategory (`K >= 3`) misclassified
  covariates across Gaussian, Poisson, and Binomial families. By
  conditioning the subtracted expectation on both the surrogate and
  error-free covariates, `"sub"` achieves lower asymptotic variance than
  `"cs"` while preserving the numerical stability of corrected-score
  estimating equations. Includes exact analytical sandwich variance
  estimators (with constant-cell and regressed-`eta` external and
  internal validation adjustments), frequency weights, and
  [`sandwich::estfun()`](https://zeileis.codeberg.page/sandwich/reference/estfun.html)
  /
  [`sandwich::bread()`](https://zeileis.codeberg.page/sandwich/reference/bread.html)
  support.
- **Covariate-dependent misclassification (`eta`, `w`, `validation`).**
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
  support covariate-dependent prevalence and misclassification logistic
  models for binary covariates in `"cs"`, `"cs_akn"`, and `"sub"`,
  estimated from internal or external validation data or supplied
  directly via `eta` and `w`, with exact validation-adjusted sandwich
  covariance matrices. Whenever any block of the validation Hessian
  `H_eta` (`rho`, `p01`, or `p10`) is singular or near-singular (e.g.,
  exact classification with `p01 = 0` or `p10 = 0`, separation, or rank
  deficiency), that block automatically falls back to the standard
  sample proportion estimator with its exact influence function, keeping
  estimation and variance computation finite and convergent.

### Breaking changes

- Removed the legacy `c1` and `c2` user-facing arguments from
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  and
  [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md).
  Supply `p01`/`p10`/`pi_z`, `Pi`, `eta`, or `validation` directly;
  drift constants are derived internally.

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
  Beresewicz, 2026).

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
