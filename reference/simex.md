# SIMEX estimator for GLMs with measurement error or misclassification

Fits a generalized linear model corrected for measurement error or
misclassification using the Simulation-Extrapolation (SIMEX) method.
Error-prone variables are specified directly in the formula using
[`me`](https://ojalab.github.io/mismeasured/reference/me.md) (continuous
measurement error) or
[`mc`](https://ojalab.github.io/mismeasured/reference/mc.md) (discrete
misclassification).

## Usage

``` r
simex(
  formula,
  family = gaussian(),
  data,
  method = NULL,
  lambda = NULL,
  B = NULL,
  extrapolation = c("quadratic", "linear", "loglinear"),
  jackknife = TRUE,
  weights = NULL,
  seed = 42L,
  mc_variance = c("auto", "delta", "draws", "conditional"),
  mc_draws = 50L
)
```

## Arguments

- formula:

  a formula with
  [`me`](https://ojalab.github.io/mismeasured/reference/me.md) and/or
  [`mc`](https://ojalab.github.io/mismeasured/reference/mc.md) terms.
  See Examples.

- family:

  a GLM family (default:
  [`gaussian()`](https://rdrr.io/r/stats/family.html)).

- data:

  a data frame.

- method:

  character: correction method for
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) terms.
  `NULL` (default) auto-selects `"improved"` for
  [`gaussian()`](https://rdrr.io/r/stats/family.html) models with a
  single misclassified covariate (where the correction is exact) and
  `"standard"` otherwise. Ignored for
  [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) terms.
  See Details.

- lambda:

  numeric vector of SIMEX exponents: the amount of error *added* to the
  observed data, so `0` is the observed data itself. Default:
  `c(0.5, 1, 1.5, 2)` for SIMEX and standard MC-SIMEX, and `0` for
  improved MC-SIMEX. For improved MC-SIMEX, `"optimal"` picks the
  exponent with the smallest correction (the factor \\\|c(\lambda)\|\\
  for two categories, the largest singular value of the correction
  matrix for more; always `0`, see Details), and the exponent of
  Sevilimedu and Yu (2026) is `1 + lambda`.

- B:

  integer number of simulation replicates. Default: 200, and 1 for
  improved MC-SIMEX.

- extrapolation:

  extrapolation method: `"quadratic"` (default), `"linear"`, or
  `"loglinear"`. Ignored for improved MC-SIMEX.

- jackknife:

  logical: compute variance estimates? Default `TRUE`. A jackknife
  variance that comes out negative is reported with a warning and its
  standard error is `NA`.

- weights:

  optional frequency weights (one positive value per row): a row with
  weight `w` stands for `w` independent units. Whole-number weights give
  exactly the fit of the expanded data, estimates and standard errors
  (for [`me()`](https://ojalab.github.io/mismeasured/reference/me.md)
  terms and standard MC-SIMEX the rows are expanded internally, in the
  order `rep(seq_len(n), weights)`, so that every unit gets its own
  simulated error; the improved method needs no expansion). Fractional
  weights, and weights that sum to more than
  `getOption("mismeasured.simex_max_rows", 1e6)`, enter every fit as
  [`glm`](https://rdrr.io/r/stats/glm.html) prior weights with one
  simulated error per row; their standard errors use the degrees of
  freedom of the expanded data and rescale the simulation variance by
  \\\sum w / \sum w^2\\, an approximation that is accurate when the
  weights are unrelated to the error-prone variable.
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) have one value
  per data row, and [`nobs()`](https://rdrr.io/r/stats/nobs.html) is the
  sum of the weights. With a `cbind(successes, failures)` response the
  trial counts are handled separately from `weights`.

- seed:

  seed of the simulation step (default: 42), so that a call is
  reproducible. The caller's random-number stream is not changed.

- mc_variance:

  For `mc(z, estimate)` terms whose matrix is an
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result, how the estimation uncertainty of \\\Pi\\ enters the
  covariance. `"delta"`: the delta method, \\V + J V\_\eta J^\top\\ with
  \\J\\ the Jacobian of the coefficients with respect to the parameters
  of the estimate and \\V\_\eta\\ their covariance (which carries the
  audit's sampling design), plus the covariance between the two parts
  when the audit is internal or the estimate used the main study's
  proxies; available for the improved method with `lambda = 0`, where
  the coefficients are a smooth function of \\\Pi\\. `"draws"`: the
  misclassification parameters are drawn from their estimated sampling
  distribution, \\N(\hat\eta, \hat V\_\eta)\\ (draws giving invalid
  matrices are rejected), SIMEX is rerun for each draw with the same
  simulation seed, and the results are combined by Rubin's rule, \\\bar
  V + (1 + 1/M)\widehat{\mathrm{Var}}(\hat\theta^{(m)})\\; it treats the
  audit as independent of the main study, which is conservative for an
  internal audit, and with the improved method a few draws near a
  singular correction can dominate the covariance when the audit is
  small. `"auto"` (default) uses `"delta"` where it is available and
  `"draws"` otherwise. `"conditional"` treats the estimate as known.
  Requires variance estimates (`jackknife = TRUE` or the improved
  method).

- mc_draws:

  Number of draws \\M\\ for `mc_variance = "draws"`.

## Value

An object of class `"simex"`.

## Details

The function auto-detects the error type from the formula:

- **Continuous measurement error**
  ([`me()`](https://ojalab.github.io/mismeasured/reference/me.md)
  terms): Uses the SIMEX algorithm of Cook and Stefanski (1994). Extra
  noise is added to the error-prone variable, the model is refitted B
  times per lambda level, and coefficients are extrapolated to lambda =
  -1. Only classical error is handled: `me(type = "berkson")` stops with
  an error, because adding noise to the observed variable does not
  reproduce Berkson error. A non-zero error mean, `me(x, sd, mean = m)`,
  is subtracted from the variable before fitting, so the naive
  coefficients, the fitted values and
  [`predict()`](https://rdrr.io/r/stats/predict.html) all refer to the
  centred variable.

- **Discrete misclassification**
  ([`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  terms): Uses the MC-SIMEX algorithm. With `method = "improved"` (the
  default for [`gaussian()`](https://rdrr.io/r/stats/family.html)), the
  fixed-matrix correction of Sevilimedu and Yu (2026) and its K-level
  dummy-vector extension are applied for one misclassified covariate. It
  needs no extrapolation and, at the default `lambda = 0`, no
  simulation.

  *Exactness.* The corrected coefficients solve the moment equations of
  the linear model with the cross-moments of the unobserved category
  replaced by their values implied by \\\Pi\\ and the observed data. For
  an identity-link linear model this is exact under nondifferential
  misclassification, whether or not the misclassified covariate is
  correlated with the other covariates. Without other covariates it
  equals the factor \\c(\lambda)\\ of Sevilimedu and Yu (2026), who
  assume independence of the other covariates; under that assumption the
  two agree asymptotically, and `c.lambda` and `correction.matrix`
  report their factor (the transformation actually applied is in
  `transform`). With correlated covariates the factor alone is biased
  (versions up to 0.7.1 applied it). Not assuming independence has a
  price: the coefficients of the other covariates are corrected with
  estimated cross-moments, so when the misclassified covariate has a
  large effect their variance is larger than under the factor alone (the
  standard errors account for it; the coefficient of the misclassified
  covariate is not affected). For other links the correction is a
  first-order approximation that can be visibly biased when the
  misclassified variable's effect is large \\--\\ for logistic or
  Poisson models with strong effects, consider
  [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  with `method = "sub"`, `"il"` or `"cs_akn"` as a consistent
  alternative.

  *Choice of lambda.* `lambda` counts the misclassification added to the
  observed proxy: the pseudo-proxy is misclassified through \\\Pi^{1 +
  \lambda}\\, which is the exponent called \\\lambda\\ by Sevilimedu and
  Yu (2026). Their recommended \\\lambda = 1\\ (the observed proxy, no
  simulation) is `lambda = 0` here and is the default; their \\\lambda =
  2\\ is `lambda = 1`, the default up to version 0.7.1, whose variance
  is several times larger. Exponents below 1 in their notation describe
  a proxy with less misclassification than the observed one, which
  cannot be simulated from the observed data. Over the available range
  the correction factor never decreases in `lambda` (added
  misclassification is a garbling of the proxy), so
  `lambda = "optimal"`, which minimises it (for more than two
  categories: the largest singular value of the correction matrix),
  returns `0`.

  *Variance.* The covariance of the improved method is the sandwich of
  the influence functions of the corrected coefficients. It includes the
  sampling error of the estimated latent prevalence and cross-moments
  and, for `lambda > 0`, the resampling noise left by the average over
  `B` and `lambda`. A matrix given as a number is treated as known; for
  an
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result the estimation of \\\Pi\\ is added (`mc_variance`).

  With `method = "standard"`, the original Kuechenhoff et al. (2006)
  extrapolation-based approach is used. A matrix given as a number is
  treated as known. When the matrix was estimated from an audit, pass
  the
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result, `mc(z, estimate)`: its categories must be the levels of `z`;
  an estimate that used the main study's proxies must come from the same
  rows; a matrix without valid fractional powers
  ([`check.mc.matrix`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md))
  is replaced by the nearest valid one
  ([`build.mc.matrix`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md))
  with a warning (so is a matrix given as a number when the simulation
  needs its powers, `lambda > 0`); the improved method takes the latent
  prevalence from the main study's proxies and the estimated matrix (not
  from the audit, whose prevalence may differ); and the estimation
  uncertainty of the matrix is added to the variance (`mc_variance`: the
  delta method for the improved method with `lambda = 0`, draws
  otherwise).

  Formulas with
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  covariates need an intercept, and
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) on the
  response needs a two-level response with `family = binomial()`.

## References

Cook, J.R. and Stefanski, L.A. (1994). Simulation-extrapolation
estimation in parametric measurement error models. *Journal of the
American Statistical Association*, 89(428), 1314–1328.
[doi:10.1080/01621459.1994.10476871](https://doi.org/10.1080/01621459.1994.10476871)

Kuechenhoff, H., Mwalili, S.M. and Lesaffre, E. (2006). A general method
for dealing with misclassification in regression: The misclassification
SIMEX. *Biometrics*, 62(1), 85–96.
[doi:10.1111/j.1541-0420.2005.00396.x](https://doi.org/10.1111/j.1541-0420.2005.00396.x)

Sevilimedu, V. and Yu, L. (2026). An improved misclassification
simulation extrapolation (MC-SIMEX) algorithm. *Statistics in Medicine*,
45, e70418. [doi:10.1002/sim.70418](https://doi.org/10.1002/sim.70418)

## Examples

``` r
# --- Continuous measurement error ---
set.seed(42)
n <- 500
x_true <- rnorm(n)
y <- 1 + 2 * x_true + rnorm(n, sd = 0.5)
x_obs <- x_true + rnorm(n, sd = 0.5)
df <- data.frame(y = y, x = x_obs)

fit_me <- simex(y ~ me(x, 0.5), data = df, B = 50)
summary(fit_me)
#> 
#> Call:
#> simex(formula = y ~ me(x, 0.5), data = df, B = 50)
#> 
#> Family: gaussian 
#> SIMEX variable(s): x 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 50 , n = 500 
#> 
#> Residuals:
#>       Min        1Q    Median        3Q       Max 
#> -3.481486 -0.731792 -0.005704  0.676633  3.281053 
#> 
#> Naive coefficients:
#> (Intercept)           x 
#>      1.0094      1.5814 
#> 
#> SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)  1.02100    0.03932   25.96   <2e-16 ***
#> x            1.93753    0.04507   42.99   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 

# --- Misclassification (standard MC-SIMEX by default for non-gaussian) ---
Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
z <- rbinom(n, 1, 0.4)
y2 <- rpois(n, exp(0.5 + 0.8 * z + 0.3 * x_true))
z_star <- z
z_star[z == 0] <- rbinom(sum(z == 0), 1, 0.1)
z_star[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.15)
df2 <- data.frame(y = y2, z = factor(z_star), x = x_true)

fit_mc <- simex(y ~ mc(z, Pi) + x, family = poisson(), data = df2)
summary(fit_mc)
#> 
#> Call:
#> simex(formula = y ~ mc(z, Pi) + x, family = poisson(), data = df2)
#> 
#> Family: poisson 
#> MC-SIMEX variable: z 
#> Method: standard 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 500 
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -4.3669 -1.2547 -0.2293  0.9761  6.2984 
#> 
#> Naive coefficients:
#>          z1 (Intercept)           x 
#>      0.5258      0.6865      0.2914 
#> 
#> MC-SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> z1           0.67768    0.08567   7.910 1.68e-14 ***
#> (Intercept)  0.60318    0.05759  10.473  < 2e-16 ***
#> x            0.28533    0.03092   9.227  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
