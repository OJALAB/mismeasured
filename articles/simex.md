# SIMEX and MC-SIMEX with mismeasured

## Scope

This vignette covers the simulation-extrapolation family of corrections
in **mismeasured**: classical SIMEX for continuous measurement error
(Cook & Stefanski, 1994), MC-SIMEX for discrete misclassification
(Kuechenhoff, Mwalili & Lesaffre, 2006), and the improved fixed-matrix
correction of Sevilimedu & Yu (2026). All are accessed through the
single
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
function with a formula interface.

For analytical bias-correction estimators under misclassification
(subtraction correction, expectation correction, induced likelihood,
corrected scores, BCA/BCM, one-step), see the companion vignette
[`vignette("mcglm", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/mcglm.md);
for misclassification matrices estimated from an audit,
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md).

### Supported error types

| Type | Formula syntax | Method |
|----|----|----|
| Continuous measurement error | `me(x, sd)` | SIMEX (Cook & Stefanski, 1994) |
| Systematic (non-zero mean) ME | `me(x, sd, mean = mu)` | SIMEX on the mean-corrected variable |
| Discrete misclassification | `mc(z, Pi)` | MC-SIMEX (Kuechenhoff et al., 2006) |
| Improved misclassification | `mc(z, Pi)`, `method = "improved"` | Sevilimedu & Yu (2026) |
| Response misclassification | `mc(y, Pi_y) ~ ...` | MC-SIMEX on response |

Berkson error ($`X = W + U`$) is not supported; see Example 7.

### Supported families

[`gaussian()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html),
[`binomial()`](https://rdrr.io/r/stats/family.html) (canonical links).

## Background: the SIMEX algorithm

When a covariate $`X`$ is measured with additive error $`W = X + U`$,
$`U \sim N(0, \sigma_u^2)`$, regression coefficients are biased toward
zero (attenuation bias). SIMEX corrects this in two steps:

1.  **Simulation.** For $`\lambda \in \{0.5, 1, 1.5, 2\}`$ and
    $`b = 1, \ldots, B`$, generate
    $`W^*_{b,\lambda} = W + \sqrt{\lambda} \cdot U_b`$ with
    $`U_b \sim N(0, \sigma_u^2)`$. Refit the model on each
    pseudo-dataset.

2.  **Extrapolation.** Fit a polynomial (quadratic, linear, or
    loglinear) to $`\bar{\hat\beta}(\lambda)`$ as a function of
    $`\lambda`$ and extrapolate to $`\lambda = -1`$, the value implying
    no measurement error.

For misclassification, the MC-SIMEX algorithm replaces additive noise
with resampling from $`\Pi^\lambda`$, the misclassification matrix
raised to fractional powers. The improved method replaces the parametric
extrapolation by a closed-form correction (the factor $`c(\lambda)`$ of
Sevilimedu & Yu for a binary covariate).

[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
fixes the seed of its simulation step (`seed`, default 42) so that a
call is reproducible, and it leaves the random-number stream of the
session as it found it: data generated after a call to
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md) do
not depend on that call.

## Example 1: Continuous measurement error

``` r

n <- 2000
x_true <- rnorm(n)
y <- 1 + 2 * x_true + rnorm(n, sd = 0.5)
x_obs <- x_true + rnorm(n, sd = 0.5)
df <- data.frame(y = y, x = x_obs)

naive <- lm(y ~ x, data = df)
fit   <- simex(y ~ me(x, 0.5), data = df, B = 200, seed = 42)

cat("True slope:  2.000\n")
#> True slope:  2.000
cat("Naive slope:", round(coef(naive)["x"], 3), "\n")
#> Naive slope: 1.578
cat("SIMEX slope:", round(coef(fit)["x"], 3), "\n")
#> SIMEX slope: 1.915
```

### Summary, inference, and trajectory

``` r

summary(fit)
#> 
#> Call:
#> simex(formula = y ~ me(x, 0.5), data = df, B = 200, seed = 42)
#> 
#> Family: gaussian 
#> SIMEX variable(s): x 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 2000 
#> 
#> Residuals:
#>      Min       1Q   Median       3Q      Max 
#> -3.38970 -0.78080 -0.02356  0.79428  3.25930 
#> 
#> Naive coefficients:
#> (Intercept)           x 
#>      0.9843      1.5779 
#> 
#> SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)  0.98948    0.02418   40.92   <2e-16 ***
#> x            1.91518    0.02453   78.08   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
confint(fit)
#>                 2.5 %   97.5 %
#> (Intercept) 0.9420577 1.036895
#> x           1.8670721 1.963281
```

``` r

plot(fit)
```

![](simex_files/figure-html/me-plot-1.png)![](simex_files/figure-html/me-plot-2.png)

The plot shows coefficient estimates at each $`\lambda`$ level (solid
points), the naive estimate at $`\lambda = 0`$ (open circle), the
extrapolation curve, and the corrected estimate at $`\lambda = -1`$ (red
cross).

### Refitting with a different extrapolation

``` r

fit_lin <- refit(fit, extrapolation = "linear")
cat("Quadratic:", round(coef(fit)["x"], 3), "\n")
#> Quadratic: 1.915
cat("Linear:   ", round(coef(fit_lin)["x"], 3), "\n")
#> Linear:    1.78
```

## Example 2: Multiple error-prone covariates

``` r

x1_true <- rnorm(n); x2_true <- rnorm(n)
y <- 1 + 1.5 * x1_true - 0.8 * x2_true + rnorm(n, sd = 0.5)
df2 <- data.frame(
  y  = y,
  x1 = x1_true + rnorm(n, sd = 0.3),
  x2 = x2_true + rnorm(n, sd = 0.5)
)
fit2 <- simex(y ~ me(x1, 0.3) + me(x2, 0.5), data = df2, B = 200, seed = 42)
summary(fit2)
#> 
#> Call:
#> simex(formula = y ~ me(x1, 0.3) + me(x2, 0.5), data = df2, B = 200, 
#>     seed = 42)
#> 
#> Family: gaussian 
#> SIMEX variable(s): x1, x2 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 2000 
#> 
#> Residuals:
#>       Min        1Q    Median        3Q       Max 
#> -2.431169 -0.525458  0.008814  0.508883  2.844247 
#> 
#> Naive coefficients:
#> (Intercept)          x1          x2 
#>      0.9901      1.3756     -0.6430 
#> 
#> SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)  0.99644    0.01751   56.92   <2e-16 ***
#> x1           1.48999    0.01691   88.13   <2e-16 ***
#> x2          -0.77492    0.01739  -44.55   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Example 3: Misclassification (standard MC-SIMEX)

A binary covariate $`Z`$ is misclassified with known matrix $`\Pi`$,
$`\Pi_{j\ell} = \Pr(Z^* = j \mid Z = \ell)`$.

``` r

z <- rbinom(n, 1, 0.4)
y3 <- 1 + 2 * z + 0.5 * rnorm(n) + rnorm(n)

z_star <- z
z_star[z == 0] <- rbinom(sum(z == 0), 1, 0.10)
z_star[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.15)

Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
df3 <- data.frame(y = y3, z = factor(z_star))

fit3 <- simex(y ~ mc(z, Pi), data = df3, method = "standard",
              B = 200, seed = 42)

cat("True z effect:     2.000\n")
#> True z effect:     2.000
cat("Naive z effect:   ", round(fit3$naive.coefficients[1], 3), "\n")
#> Naive z effect:    1.485
cat("MC-SIMEX z effect:", round(coef(fit3)[1], 3), "\n")
#> MC-SIMEX z effect: 1.962
```

## Example 4: Improved MC-SIMEX (closed-form correction)

The improved method (Sevilimedu & Yu, 2026) computes a closed-form
fixed-matrix correction instead of extrapolation. It is the default for
a single misclassified covariate in
[`gaussian()`](https://rdrr.io/r/stats/family.html) models and, at its
default `lambda = 0`, needs no simulation at all: the naive coefficients
are transformed directly. For binary covariates the correction factor of
Sevilimedu & Yu is reported as `c.lambda`; for $`K`$-level factors the
dummy-coefficient correction matrix is stored in `correction.matrix`.

``` r

fit4 <- simex(y ~ mc(z, Pi), data = df3)  # default: improved, lambda = 0

cat("Method:", fit4$method, "\n")
#> Method: improved
cat("Correction factor c(lambda):", round(fit4$c.lambda, 4), "\n")
#> Correction factor c(lambda): 1.341
cat("Improved z effect:", round(coef(fit4)[1], 3), "\n")
#> Improved z effect: 1.991
```

### When the correction is exact

Without other covariates the correction is the factor $`c(\lambda)`$
applied to the naive coefficient. With other covariates,
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
solves the moment equations of the linear model, with the cross-moments
of the unobserved category replaced by the values implied by $`\Pi`$ and
the observed data. For an identity-link linear model this is exact under
nondifferential misclassification, also when the misclassified covariate
is correlated with the other covariates. The factor $`c(\lambda)`$ alone
assumes that it is independent of them; under that assumption the two
agree in large samples, and otherwise the factor alone is biased
(versions up to 0.7.1 applied it; `fit$transform` holds the
transformation that is applied now).

``` r

x4 <- rnorm(n)
z4 <- rbinom(n, 1, plogis(-0.5 + 1.2 * x4))     # z depends on x
z4_star <- z4
z4_star[z4 == 0] <- rbinom(sum(z4 == 0), 1, 0.10)
z4_star[z4 == 1] <- 1 - rbinom(sum(z4 == 1), 1, 0.15)
df4 <- data.frame(y = 1 + 2 * z4 + 0.5 * x4 + rnorm(n),
                  z = factor(z4_star), x = x4)
fit4c <- simex(y ~ mc(z, Pi) + x, data = df4)
round(rbind(truth = c(2, 1, 0.5), naive = fit4c$naive.coefficients,
            improved = coef(fit4c)), 3)
#>              1 (Intercept)     x
#> truth    2.000       1.000 0.500
#> naive    1.348       1.266 0.721
#> improved 1.957       1.016 0.528
```

Not assuming independence has a price. The coefficients of the other
covariates are corrected with estimated cross-moments, so when the
misclassified covariate has a large effect they are estimated less
precisely than under the factor alone (in a simulation with independent
covariates, $`n = 1000`$, $`\pi = 0.7`$ and an effect of 3, the standard
deviation of the other covariate’s coefficient was 0.074 against 0.047).
The standard errors account for it, and the coefficient of the
misclassified covariate itself is not affected.

For other links the correction is a first-order approximation that can
be visibly biased when the misclassified variable’s effect is large, so
non-gaussian families default to `method = "standard"`; see Example 9.

### The choice of lambda

`lambda` counts the misclassification *added* to the observed proxy: the
pseudo-proxy is misclassified through $`\Pi^{1 + \lambda}`$. That total
exponent is what Sevilimedu & Yu call $`\lambda`$, so their recommended
$`\lambda = 1`$ (use the observed proxy, simulate nothing) is
`lambda = 0` here, the default. Exponents below 1 in their notation
describe a proxy with less misclassification than the observed one,
which cannot be simulated from the observed data.

Added misclassification is a garbling of the proxy, so the correction
factor never decreases in `lambda`, and neither does the variance.
`lambda = "optimal"` minimises the factor (for more than two categories,
the largest singular value of the correction matrix) and therefore
returns 0:

``` r

fit4_opt <- simex(y ~ mc(z, Pi), data = df3, lambda = "optimal")
cat("Optimal lambda:", fit4_opt$lambda[-1], "\n")
#> Optimal lambda: 0
cat("Optimal c(lambda):", round(fit4_opt$c.lambda, 4), "\n")
#> Optimal c(lambda): 1.341

fit4_l1 <- simex(y ~ mc(z, Pi), data = df3, lambda = 1, seed = 42)
round(rbind("lambda = 0" = c(c = unname(fit4$c.lambda),
                             se = sqrt(vcov(fit4)[1, 1])),
            "lambda = 1" = c(c = unname(fit4_l1$c.lambda),
                             se = sqrt(vcov(fit4_l1)[1, 1]))), 3)
#>                c    se
#> lambda = 0 1.341 0.082
#> lambda = 1 1.795 0.131
```

## Example 5: Multiple misclassified covariates

``` r

z1 <- rbinom(n, 1, 0.4); z2 <- rbinom(n, 1, 0.6)
y5 <- 1 + 2 * z1 + 1.5 * z2 + rnorm(n)

z1_star <- z1
z1_star[z1 == 0] <- rbinom(sum(z1 == 0), 1, 0.10)
z1_star[z1 == 1] <- 1 - rbinom(sum(z1 == 1), 1, 0.15)
z2_star <- z2
z2_star[z2 == 0] <- rbinom(sum(z2 == 0), 1, 0.08)
z2_star[z2 == 1] <- 1 - rbinom(sum(z2 == 1), 1, 0.12)

Pi1 <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
Pi2 <- matrix(c(0.92, 0.08, 0.12, 0.88), 2, 2)
df5 <- data.frame(y = y5, z1 = factor(z1_star), z2 = factor(z2_star))

fit5 <- simex(y ~ mc(z1, Pi1) + mc(z2, Pi2), data = df5,
              method = "standard", B = 200, seed = 42)
summary(fit5)
#> 
#> Call:
#> simex(formula = y ~ mc(z1, Pi1) + mc(z2, Pi2), data = df5, method = "standard", 
#>     B = 200, seed = 42)
#> 
#> Family: gaussian 
#> MC-SIMEX variables: z1, z2 
#> Method: standard 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 2000 
#> 
#> Residuals:
#>      Min       1Q   Median       3Q      Max 
#> -4.52069 -0.76883  0.02697  0.84565  4.85523 
#> 
#> Naive coefficients:
#>         z11         z21 (Intercept) 
#>      1.5051      1.1765      1.4740 
#> 
#> MC-SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> z11          1.96099    0.07558   25.95   <2e-16 ***
#> z21          1.46591    0.07681   19.08   <2e-16 ***
#> (Intercept)  1.08104    0.06375   16.96   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

With multiple
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) terms,
the standard method is used automatically; each variable is resampled
independently via its own misclassification matrix.

## Example 6: Response misclassification

When the outcome itself is misclassified, use
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) on the
left-hand side:

``` r

x6 <- rnorm(n)
y6_true <- rbinom(n, 1, plogis(-0.5 + 1.2 * x6))
y6_obs <- y6_true
y6_obs[y6_true == 0] <- rbinom(sum(y6_true == 0), 1, 0.10)
y6_obs[y6_true == 1] <- 1 - rbinom(sum(y6_true == 1), 1, 0.08)

Pi_y <- matrix(c(0.90, 0.10, 0.08, 0.92), 2, 2)
df6 <- data.frame(y = factor(y6_obs), x = x6)

fit6 <- simex(mc(y, Pi_y) ~ x, family = binomial(), data = df6,
              B = 200, seed = 42)

cat("True x effect:     1.200\n")
#> True x effect:     1.200
cat("Naive x effect:   ", round(fit6$naive.coefficients["x"], 3), "\n")
#> Naive x effect:    0.852
cat("MC-SIMEX x effect:", round(coef(fit6)["x"], 3), "\n")
#> MC-SIMEX x effect: 1.105
```

Response misclassification can be combined with covariate
misclassification:

``` r

z6 <- rbinom(n, 1, 0.4)
y6b_true <- rbinom(n, 1, plogis(-0.5 + 1.0 * z6 + 0.5 * x6))
y6b_obs <- y6b_true
y6b_obs[y6b_true == 0] <- rbinom(sum(y6b_true == 0), 1, 0.10)
y6b_obs[y6b_true == 1] <- 1 - rbinom(sum(y6b_true == 1), 1, 0.08)

z6_star <- z6
z6_star[z6 == 0] <- rbinom(sum(z6 == 0), 1, 0.10)
z6_star[z6 == 1] <- 1 - rbinom(sum(z6 == 1), 1, 0.15)

df6b <- data.frame(y = factor(y6b_obs), z = factor(z6_star), x = x6)
fit6b <- simex(mc(y, Pi_y) ~ mc(z, Pi) + x, family = binomial(),
               data = df6b, B = 200, seed = 42)
summary(fit6b)
#> 
#> Call:
#> simex(formula = mc(y, Pi_y) ~ mc(z, Pi) + x, family = binomial(), 
#>     data = df6b, B = 200, seed = 42)
#> 
#> Family: binomial 
#> MC-SIMEX variable: z 
#> Method: standard 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 2000 
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -0.8861 -0.4266 -0.1024  0.4622  0.9242 
#> 
#> Naive coefficients:
#>          z1 (Intercept)           x 
#>      0.5951     -0.2432      0.4754 
#> 
#> MC-SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> z1           0.92959    0.14575   6.378 2.23e-10 ***
#> (Intercept) -0.42568    0.08036  -5.297 1.31e-07 ***
#> x            0.59657    0.06330   9.425  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Example 7: Berkson error is not a SIMEX problem

In the Berkson model the true value is a noisy version of the observed
(assigned) value: $`X = W + U`$, with $`U`$ independent of $`W`$. SIMEX
adds noise to the observed variable, which simulates *classical* error
in $`W`$ whatever the sign of the noise, so it cannot undo Berkson
error. In a linear model there is also nothing to undo: the naive fit is
consistent for the slope. Applying SIMEX to Berkson data makes things
worse.

``` r

w <- rnorm(n)
u <- rnorm(n, sd = 0.5)
x_true_b <- w + u
y7 <- 1 + 2 * x_true_b + rnorm(n, sd = 0.5)
df7 <- data.frame(y = y7, x = w)

fit7_naive <- lm(y ~ x, data = df7)
fit7_class <- simex(y ~ me(x, 0.5), data = df7, B = 200, seed = 42)

cat("True slope:                         2.000\n")
#> True slope:                         2.000
cat("Naive slope (consistent):          ", round(coef(fit7_naive)["x"], 3), "\n")
#> Naive slope (consistent):           1.996
cat("Classical SIMEX slope (too large): ", round(coef(fit7_class)["x"], 3), "\n")
#> Classical SIMEX slope (too large):  2.525
```

`me(x, sd, type = "berkson")` therefore stops with an error. (Up to
version 0.7.1 it ran the classical correction with the sign of the noise
flipped, which gives the inflated slope above.)

``` r

tryCatch(simex(y ~ me(x, 0.5, type = "berkson"), data = df7),
         error = function(e) cat(strwrap(conditionMessage(e)), sep = "\n"))
#> me(x, type = "berkson") is not supported: SIMEX adds classical error to
#> the observed variable and cannot correct Berkson error (X = W + U).
#> Earlier versions returned the classical-error correction here, which is
#> biased for Berkson data (in a linear model it inflates a slope that the
#> naive fit already estimates consistently). For an identity-link model
#> use the naive glm() fit; its slopes are consistent under Berkson error.
```

For non-linear models the naive fit is not consistent under Berkson
error, and a likelihood that integrates over $`U`$ or regression
calibration is needed; neither is provided by
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md).

## Example 8: Non-zero mean measurement error

When measurement error has a systematic component
$`U \sim N(\mu, \sigma^2)`$ with $`\mu \neq 0`$, the variable is shifted
as well as noisy. `me(x, sd, mean = mu)` subtracts $`\mu`$ from the
variable before fitting, so $`W - \mu`$ has classical zero-mean error.
The slope is the same as when the mean is ignored; the intercept is not:

``` r

x_true_m <- rnorm(n)
x_obs_m <- x_true_m + rnorm(n, mean = 0.3, sd = 0.5)
y8 <- 1 + 2 * x_true_m + rnorm(n, sd = 0.5)
df8 <- data.frame(y = y8, x = x_obs_m)

fit8_std <- simex(y ~ me(x, 0.5), data = df8, B = 200, seed = 42)
fit8_nzm <- simex(y ~ me(x, 0.5, mean = 0.3), data = df8, B = 200, seed = 42)

round(rbind(truth = c(1, 2), "ignoring the mean" = coef(fit8_std),
            "mean = 0.3" = coef(fit8_nzm)), 3)
#>                   (Intercept)     x
#> truth                   1.000 2.000
#> ignoring the mean       0.424 1.966
#> mean = 0.3              1.014 1.966
```

The naive coefficients, fitted values and
[`predict()`](https://rdrr.io/r/stats/predict.html) of such a fit refer
to the mean-corrected variable.

## Example 9: Poisson regression with misclassification

For non-gaussian families
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
defaults to the standard MC-SIMEX. You can still request
`method = "improved"`, but for non-identity links the closed-form
correction is only a first-order approximation and its bias grows with
the effect size of the misclassified variable. For logistic or Poisson
models with strong effects,
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
with `method = "sub"`, `"il"` or `"cs_akn"` is the consistent
alternative.

``` r

z9 <- rbinom(n, 1, 0.4)
y9 <- rpois(n, exp(0.5 + 0.8 * z9))

z9_star <- z9
z9_star[z9 == 0] <- rbinom(sum(z9 == 0), 1, 0.10)
z9_star[z9 == 1] <- 1 - rbinom(sum(z9 == 1), 1, 0.15)

df9 <- data.frame(y = y9, z = factor(z9_star))
fit9 <- simex(y ~ mc(z, Pi), family = poisson(), data = df9, seed = 42)
summary(fit9)
#> 
#> Call:
#> simex(formula = y ~ mc(z, Pi), family = poisson(), data = df9, 
#>     seed = 42)
#> 
#> Family: poisson 
#> MC-SIMEX variable: z 
#> Method: standard 
#> Extrapolation: quadratic 
#> Lambda grid: 0, 0.5, 1, 1.5, 2 
#> B = 200 , n = 2000 
#> 
#> Residuals:
#>    Min     1Q Median     3Q    Max 
#> -3.744 -0.744  0.256  1.256  7.304 
#> 
#> Naive coefficients:
#>           1 (Intercept) 
#>      0.6043      0.6319 
#> 
#> MC-SIMEX corrected coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> 1            0.79173    0.04003   19.78   <2e-16 ***
#> (Intercept)  0.52843    0.02967   17.81   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Example 10: Frequency weights

The `weights` argument takes frequency weights: a row with weight $`w`$
stands for $`w`$ independent units. Whole-number weights give exactly
the fit of the expanded data, estimates and standard errors. For
[`me()`](https://ojalab.github.io/mismeasured/reference/me.md) terms and
standard MC-SIMEX the rows are expanded internally (in the order
`rep(seq_len(n), weights)`), because each unit needs its own simulated
error: one error shared by the $`w`$ copies of a row makes the
between-replicate variance too large by about $`\sum w^2 / \sum w`$. The
improved method needs no expansion. Fractional weights, and weights that
sum to more than `getOption("mismeasured.simex_max_rows", 1e6)`, enter
the fits as [`glm()`](https://rdrr.io/r/stats/glm.html) prior weights;
their standard errors use the degrees of freedom of the expanded data
and rescale the simulation variance by $`\sum w / \sum w^2`$, which is
accurate when the weights are unrelated to the error-prone variable.
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) have one value
per data row and [`nobs()`](https://rdrr.io/r/stats/nobs.html) is the
sum of the weights. Trial counts of a `cbind(successes, failures)`
response are handled separately from `weights`.

``` r

df10_agg <- data.frame(
  y = c(2.5, 3.1, 4.2, 5.0),
  x = c(1.0, 2.0, 3.0, 4.0),
  freq = c(100, 150, 120, 130)
)
fit10 <- simex(y ~ me(x, 0.3), data = df10_agg, weights = df10_agg$freq,
               B = 100, seed = 42)
coef(fit10)
#> (Intercept)           x 
#>   1.3258191   0.9426371

# the same fit as the expanded data
df10_long <- df10_agg[rep(1:4, df10_agg$freq), ]
fit10_long <- simex(y ~ me(x, 0.3), data = df10_long, B = 100, seed = 42)
all.equal(coef(fit10), coef(fit10_long))
#> [1] TRUE
all.equal(vcov(fit10), vcov(fit10_long))
#> [1] TRUE
c(nobs = nobs(fit10), fitted = length(fitted(fit10)))
#>   nobs fitted 
#>    500      4
```

## Utility functions

### Building misclassification matrices

[`build.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
finds the nearest valid misclassification matrix (one that can be raised
to fractional powers without negative probabilities). Its result is
column-stochastic and passes
[`check.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md):

``` r

Pi_empirical <- matrix(c(0.85, 0.10, 0.05,
                          0.10, 0.80, 0.10,
                          0.05, 0.10, 0.85), 3, 3, byrow = TRUE)
check.mc.matrix(list(Pi_empirical))
#> [1] TRUE

Pi_valid <- build.mc.matrix(Pi_empirical)
check.mc.matrix(list(Pi_valid))
#> [1] TRUE
```

### Checking matrix validity

``` r

P1 <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2)
P2 <- matrix(c(0.4, 0.6, 0.6, 0.4), 2, 2)  # too much error
check.mc.matrix(list(P1, P2))
#> [1]  TRUE FALSE
```

## Implementation details

### C++ backend

The simulation step of SIMEX and standard MC-SIMEX runs in C++ via
Rcpp/RcppEigen:

- `simex_sim_cpp` — continuous ME with IRLS fitting plus model-vcov
  accumulation
- `mcsimex_sim_cpp` — single-variable MC-SIMEX
- `mcsimex_multi_sim_cpp` — multi-variable MC-SIMEX with optional
  response `mc`

The IRLS solver supports Gaussian, Poisson, and Binomial canonical
links. It starts from the response as
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) does, stops on the
relative change in deviance, halves a step that increases the deviance,
and [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
warns when a simulated refit does not converge. Matrix exponentiation
for $`\Pi^\lambda`$ uses eigendecomposition. The improved MC-SIMEX
refits (one, by default) use
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) in R.

### Variance estimation

- **ME-SIMEX.** Jackknife variance following Stefanski & Cook (1995).
  The model-based variance $`\bar V_{\mathrm{model}}(\lambda)`$ is the
  average of $`(X_{\mathrm{sim}}'WX_{\mathrm{sim}})^{-1}\phi`$ across
  $`B`$ refits, computed in C++.
  $`V_{\mathrm{jk}}(\lambda) = \bar V_{\mathrm{model}} - \widehat{\mathrm{Cov}}(\hat\theta_b)`$
  is then extrapolated to $`\lambda = -1`$.
- **MC-SIMEX standard.** The same jackknife approach with sandwich
  variance at the mean estimate per lambda.
- **MC-SIMEX improved.** Influence-function sandwich. For each replicate
  the corrected coefficients are $`T\hat\theta`$, with $`\hat\theta`$
  the naive coefficients of the (resampled) design and $`T`$ built from
  $`\Pi`$ and sample moments. Each observation’s contribution to
  $`T\hat\theta`$ collects its score in the naive fit and its share of
  the moments in $`T`$ (the proxy frequencies that give the latent
  prevalence, and the cross-moments with the other covariates). The
  contributions are averaged over the replicates and their outer
  products summed. The variance thus includes the sampling error of the
  estimated prevalence and, for $`\lambda > 0`$, the resampling noise
  that the average over $`B`$ and the lambda grid leaves. A numeric
  $`\Pi`$ is treated as known.
- **Estimated $`\Pi`$.** With an
  [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  result in
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md), the
  uncertainty of the matrix is added (`mc_variance`). For the improved
  method with $`\lambda = 0`$ the coefficients are a smooth function of
  the estimate $`\hat\eta`$, and the delta method gives
  $`V + J V_\eta J^\top + C J^\top + J C^\top`$: $`J`$ is the Jacobian
  of the coefficients with respect to $`\hat\eta`$, $`V_\eta`$ the
  covariance of the estimate with its sampling design, and $`C`$ the
  covariance between the main-study part and the estimate, which is zero
  for an external audit and not for an internal one. Standard MC-SIMEX,
  whose simulated refits are not smooth in $`\Pi`$, reruns the fit for
  draws of $`\hat\eta`$ and combines them by Rubin’s rule
  (`mc_variance = "draws"`).

## When to use what

- **Continuous additive error, known $`\sigma_u`$.** `me(x, sd)`.
  Quadratic extrapolation is the default; use `extrapolation = "linear"`
  for stability when the curvature is poorly estimated.
- **Berkson assignment error.** Not a SIMEX problem (Example 7): in a
  linear model use the naive fit.
- **Systematic bias on top of additive noise.** `me(x, sd, mean = mu)`.
- **Single misclassified factor.** `mc(z, Pi)`. For
  [`gaussian()`](https://rdrr.io/r/stats/family.html) models the default
  is the improved fixed-matrix correction (exact there); other families
  default to the standard Kuechenhoff et al. extrapolation, since the
  improved correction is only a first-order approximation for
  non-identity links. For logistic/Poisson models with strong effects,
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  with `method = "cs"` or `"cs_akn"` is a consistent alternative.
- **Multiple misclassified factors or misclassified response.**
  [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
  automatically falls back to the standard MC-SIMEX path.

## References

Cook, J. R. and Stefanski, L. A. (1994). Simulation-extrapolation
estimation in parametric measurement error models. *J. Amer. Statist.
Assoc.* 89(428), 1314–1328.

Kuechenhoff, H., Mwalili, S. M. and Lesaffre, E. (2006). A general
method for dealing with misclassification in regression: the
misclassification SIMEX. *Biometrics* 62(1), 85–96.

Sevilimedu, V. and Yu, L. (2026). An improved misclassification
simulation extrapolation (MC-SIMEX) algorithm. *Statistics in Medicine*
45, e70418.

Stefanski, L. A. and Cook, J. R. (1995). Simulation-extrapolation: the
measurement error jackknife. *J. Amer. Statist. Assoc.* 90(432),
1247–1256.
