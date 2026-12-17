# Bias-corrected GLMs with misclassified covariates: mcglm() and mclm()

## Scope

This vignette describes the analytical estimators of
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
(and [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md),
its Gaussian wrapper) for GLMs in which a discrete covariate is observed
only through a misclassified proxy: the naive fit, the additive and
multiplicative bias corrections (BCA, BCM), the drift-corrected score
(CS), the subtraction correction (SUB, the default), the expectation
correction (EC), the induced likelihood (IL), the corrected score of
Akazawa, Kinukawa and Nakamura (CS-AKN) and a one-step mixture
likelihood.

For a one-page comparison of the estimators, what each conditions on,
needs and costs, see
[`vignette("cheatsheet", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/cheatsheet.md).

Here the misclassification probabilities are taken as known. When they
are estimated from an audit, see
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md);
for many categories and small audits,
[`vignette("sparse", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/sparse.md);
for simulation-extrapolation,
[`vignette("simex", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/simex.md).

## Setup and notation

Let $`Y_i`$ be a scalar response, $`x_i \in \mathbb{R}^r`$ a vector of
cleanly observed covariates (typically including an intercept), and
$`Z_i \in \{0, 1, \dots, K-1\}`$ a latent categorical regressor observed
only through a proxy $`\hat Z_i`$. For $`K = 2`$ take
$`\xi_i = (Z_i, x_i^\top)^\top`$ and
$`\hat\xi_i = (\hat Z_i, x_i^\top)^\top`$; for $`K \ge 3`$, $`Z_i`$ is
dummy-encoded with baseline $`0`$. The parameter is
$`\psi = (\gamma^\top, \alpha^\top)^\top`$, and
$`\mathbb{E}[Y_i \mid Z_i, x_i] = \mu(\psi^\top \xi_i)`$ with $`\mu`$
the inverse canonical link.

**Misclassification.** $`\Pi_{j\ell} = \Pr(\hat Z = j \mid Z = \ell)`$
(for $`K = 2`$: $`p_{01} = \Pi_{21}`$, $`p_{10} = \Pi_{12}`$),
prevalence $`\pi_\ell = \Pr(Z = \ell)`$, and predictive probabilities
$`W_{j\ell} = \Pr(Z = \ell \mid \hat Z = j) =
\Pi_{j\ell}\pi_\ell / \sum_m \Pi_{jm}\pi_m`$. Misclassification is
nondifferential, $`\hat Z_i \perp\!\!\!\perp (Y_i, x_i) \mid Z_i`$.

**Prevalence.** By default all methods except CS-AKN use one prevalence
$`\pi`$ for every observation, i.e. they assume that $`Z`$ is
independent of $`x`$. When the latent category depends on the covariates
they are biased unless a covariate-dependent prevalence
$`\rho(x_i) = \Pr(Z_i = 1 \mid x_i)`$ is supplied (for $`K = 2`$, `pi_z`
with one value per observation; the rates `p01` and `p10` may vary with
$`x`$ in the same way, see
[below](#covariate-dependent-misclassification-k-2)) or modelled from a
validation sample (`prevalence_formula = ~ ...` and
`misclass_formula = ~ ...`; see below and the validation vignette).

## The naive estimator and its drift

The naive estimator solves the proxy score
``` math
\hat U_n(\psi) = \frac{1}{n} \sum_{i=1}^n \hat\xi_i \{Y_i - \mu(\psi^\top \hat\xi_i)\} = 0 ,
```
i.e. a GLM with $`\hat Z_i`$ in place of $`Z_i`$. For binary $`Z`$ its
expectation at the truth is $`\mathbb{E}[m_i(\psi_0)]`$, with the
per-observation drift
``` math
m_i(\psi) = \begin{pmatrix} -c_1\, \delta_i(\psi) \\ -c_2\, \delta_i(\psi)\, x_i \end{pmatrix},
\qquad
\delta_i(\psi) = \mu(\gamma + \alpha^\top x_i) - \mu(\alpha^\top x_i),
```
$`c_1 = p_{01}(1-\pi)`$ and $`c_2 = p_{01}(1-\pi) - p_{10}\pi`$ (Warmuz
and Beręsewicz, 2026; the multicategory drift uses $`(\Pi, \pi)`$ in the
same way). The drift is the conditional expectation of the naive score
given the covariates,
$`m_i(\psi) = \mathbb{E}_\psi[\hat\xi_i\{Y_i - \mu(\psi^\top\hat\xi_i)\} \mid x_i]`$.
The derivation needs only nondifferential misclassification given
$`x_i`$, so with covariate-dependent probabilities the same formula
holds with $`c_1(x_i) = p_{01}(x_i)\{1 - \rho(x_i)\}`$ and
$`c_2(x_i) = c_1(x_i) - p_{10}(x_i)\rho(x_i)`$.

## The estimators

| Method | Estimating function or idea | Needs | Assumes $`Z \perp x`$ |
|----|----|----|----|
| `naive` | proxy GLM | – | – (inconsistent) |
| `bca` | $`\hat\psi - \hat I^{-1}\hat m(\hat\psi)`$ | $`\Pi, \pi`$ | yes (or per-observation $`\pi`$) |
| `bcm` | $`\hat\psi - (\hat I + \hat M)^{-1}\hat m(\hat\psi)`$ | $`\Pi, \pi`$ | yes (or per-observation $`\pi`$) |
| `cs` | $`\sum_i [\hat\xi_i\{Y_i - \mu(\psi^\top\hat\xi_i)\} - m_i(\psi)] = 0`$ | $`\Pi, \pi`$ | yes (or per-observation $`\pi`$) |
| `sub` | $`\sum_i \hat\xi_i\{Y_i - \nu_i(\psi)\} = 0`$, $`\nu_i = \sum_\ell W_{\hat z_i\ell}\,\mu(\gamma_\ell + \alpha^\top x_i)`$ | $`\Pi, \pi`$ | yes (or per-observation $`\pi`$, or a prevalence model) |
| `ec` | $`\sum_i \sum_\ell \omega_{i\ell}(\psi) S_{i\ell}(\psi) = 0`$, $`\omega_{i\ell} \propto W_{\hat z_i\ell} f(Y_i \mid \ell, x_i)`$ | $`\Pi, \pi`$, response distribution | yes (or per-observation $`\pi`$, or a prevalence model) |
| `il` | maximise $`\prod_i \sum_\ell W_{\hat z_i\ell} f(Y_i \mid \ell, x_i)`$ | $`\Pi, \pi`$, response distribution | yes (or per-observation $`\pi`$, or a prevalence model) |
| `cs_akn` | corrected score: $`\sum_i \sum_\ell \tilde x_{i\ell} S_{i\ell}(\psi) = 0`$, $`\tilde x_{i\cdot}`$ the $`\hat z_i`$-th column of $`\Pi^{-1}`$ | $`\Pi`$ only | no |
| `onestep` | maximise $`\prod_i \sum_\ell \omega_{\hat z_i\ell} f(Y_i \mid \ell, x_i)`$ with free or fixed weights | – (`fix_omega = TRUE`: $`\Pi, \pi`$) | yes |

Here $`S_{i\ell}(\psi)`$ is the complete-data score at $`Z_i = \ell`$
and $`f(\cdot \mid \ell, x)`$ the response density (Poisson, Bernoulli,
or normal with an estimated $`\sigma`$). `ec`, `il` and `onestep` need a
count response for Poisson and a 0/1 response for the binomial family.

### How they relate

- **`sub` dominates `cs`.** `cs` subtracts the conditional expectation
  of the naive score given $`x`$; `sub` (Yi, Yan, Liao and Spiegelman,
  2019, Section 3.2) subtracts it given $`(\hat Z, x)`$. The two
  estimating functions differ by a term with conditional mean zero given
  $`x`$, so they have the same Jacobian and the middle matrix of `cs` is
  that of `sub` plus the variance of that term: `sub` is never less
  efficient. Despite its name, `cs` is not a corrected score in the
  sense of Nakamura (1990); the label is kept for compatibility.
- **`ec` and `il` coincide with known probabilities.** The EC estimating
  function, the posterior mean of the complete-data score (Section 3.3),
  is the score of the induced likelihood (Section 3.1; their Appendix
  A), and both equal `onestep` with `fix_omega = TRUE`. They use the
  full response distribution and are the efficient estimators when it is
  correctly specified. They differ once the probabilities are estimated:
  `ec` plugs them in, `il` estimates them jointly with $`\psi`$.
- **Structural versus functional.** `cs`, `sub`, `ec` and `il` are
  structural: they need the distribution of $`Z`$ given $`x`$ (here a
  constant prevalence, or a prevalence model). `cs_akn` (Akazawa,
  Kinukawa and Nakamura, 1998; Yi et al., 2019, eq. 17) is functional:
  its conditional expectation given $`(Y, Z, x)`$ is the complete-data
  score whatever the distribution of $`Z`$, so it needs only $`\Pi`$ and
  stays consistent when $`Z`$ depends on $`x`$. The price is a larger
  variance and an inversion of $`Q = [p_1 - p_0, \dots, p_{K-1} - p_0]`$
  that becomes unstable when the classifier is weak (Yi et al., 2019,
  Section 3.5).
- **`bca` and `bcm`** are one-step approximations to `cs` derived under
  misclassification probabilities that shrink with $`n`$ (Battaglia et
  al., 2025); with fixed misclassification `bcm` is close to `cs` and
  `bca` keeps a first-order bias.

### Inference

With known probabilities:

- naive, BCA, BCM: $`A^{-1} C A^{-1}`$ (drifting-regime formula);
  `vcov_corrected = TRUE` gives a more conservative BCA/BCM sandwich;
- CS, SUB, EC, CS-AKN: the Z-estimator sandwich $`J^{-1} S J^{-\top}`$
  (EC with the Louis-identity Jacobian);
- onestep: inverse Hessian of the integrated log-likelihood.

With a validation sample, every corrected method propagates the
uncertainty of the estimated probabilities through stacked estimating
functions (or the joint likelihood for `il`), and bootstrap or posterior
variances are available; see the validation vignette.

## Worked examples

### Binary misclassification, Poisson response

``` r

n  <- 5000
Pi <- matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)   # p01 = p10 = 0.10
z  <- rbinom(n, 1, 0.4)
z_hat <- z
z_hat[z == 0] <- rbinom(sum(z == 0), 1, 0.10)
z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.10)
x1 <- rnorm(n)
y  <- rpois(n, exp(0.8 * z - 0.5 + 0.7 * x1))

df <- data.frame(y = y, z = factor(z_hat), x1 = x1)

methods <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
fit <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
             method = methods, pi_z = 0.4)
gamma_hat <- sapply(methods, function(m) coef(fit, method = m)[["gamma"]])
se_gamma  <- sapply(methods, function(m) fit$se[[m]][["gamma"]])
round(rbind(estimate = gamma_hat, se = se_gamma), 3)
#>          naive   bca   bcm    cs   sub    ec    il cs_akn
#> estimate 0.680 0.818 0.854 0.855 0.855 0.853 0.853  0.856
#> se       0.028 0.029 0.029 0.036 0.036 0.032 0.032  0.036
```

The true effect is $`\gamma_0 = 0.8`$. The naive estimate, 0.680, is
attenuated; the corrected estimates lie between 0.818 and 0.856. Among
the estimators valid under fixed misclassification, the standard error
of `sub` (0.0362) is no larger than that of `cs` (0.0363); `ec` and `il`
coincide (0.853) and, using the Poisson distribution of the response,
have the smallest standard error (0.0322); `cs_akn` has 0.0364. The
standard errors of `bca` and `bcm` come from the
drifting-misclassification theory and are not comparable.

``` r

coef(summary(fit))$sub
#>               Estimate Std. Error   z value      Pr(>|z|)
#> gamma        0.8551573 0.03623851  23.59802 4.038479e-123
#> (Intercept) -0.5253316 0.02776330 -18.92180  7.543496e-80
#> x1           0.6905543 0.01553178  44.46073  0.000000e+00
```

### Binary misclassification, logistic response

``` r

n  <- 5000
Pi <- matrix(c(0.85, 0.15, 0.10, 0.90), 2, 2)
z  <- rbinom(n, 1, 0.4); zh <- z
zh[z == 0] <- rbinom(sum(z == 0), 1, 0.15)
zh[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.10)
x1 <- rnorm(n)
y  <- rbinom(n, 1, plogis(0.9 * z - 0.4 + 0.6 * x1))

dfb <- data.frame(y = y, z = factor(zh), x1 = x1)
fitb <- mcglm(y ~ mc(z, Pi) + x1, data = dfb, family = "binomial",
              method = c("naive", "sub", "il", "cs_akn"), pi_z = 0.4)
round(do.call(rbind, fitb$coefficients), 3)
#>        gamma (Intercept)    x1
#> naive  0.666      -0.336 0.530
#> cs_akn 0.928      -0.404 0.540
#> sub    0.926      -0.405 0.542
#> il     0.927      -0.406 0.542
```

### Multicategory misclassification ($`K = 3`$)

For $`K \ge 3`$ pass the misclassification matrix and the prevalence
vector; `cs_akn` needs only $`\Pi`$.

``` r

n   <- 5000
Pi3 <- matrix(0.1, 3, 3); diag(Pi3) <- 0.8
pi3 <- c(0.5, 0.3, 0.2)
Z  <- sample(0:2, n, replace = TRUE, prob = pi3)
Zh <- vapply(Z, function(z) sample(0:2, 1, prob = Pi3[, z + 1]), 0L)
x1 <- rnorm(n)
ym <- rpois(n, exp(c(0, 1.0, -0.9)[Z + 1] + 0.8 - 0.7 * x1))

fit3 <- mcglm(ym, z_hat = Zh, x = cbind(1, x1), family = "poisson",
              method = c("naive", "sub", "il", "cs_akn"),
              Pi = Pi3, pi_z = pi3)
round(do.call(rbind, fit3$coefficients), 3)
#>        gamma1 gamma2 alpha0 alpha1
#> naive   0.747 -0.354  0.886 -0.694
#> cs_akn  0.999 -1.243  0.807 -0.692
#> sub     1.001 -1.143  0.805 -0.694
#> il      1.004 -0.998  0.803 -0.694
```

The true effects are $`\gamma = (1.0, -0.9)`$.

### Covariate-dependent misclassification ($`K = 2`$)

For a binary latent category, `p01`, `p10` and `pi_z` may hold one value
per observation: $`p_{01}(x_i)`$, $`p_{10}(x_i)`$ and
$`\rho(x_i) = \Pr(Z_i = 1 \mid x_i)`$, for example predictions from
models fitted on an audit. `bca`, `bcm` and `cs` then use the drift with
$`c_1(x_i)`$ and $`c_2(x_i)`$, `sub`, `ec` and `il` use
$`\Pr(Z_i = \ell \mid \hat Z_i, x_i)`$, and `cs_akn` the surrogate
$`\{\hat Z_i - p_{01}(x_i)\} / \{1 - p_{01}(x_i) - p_{10}(x_i)\}`$. The
probabilities are treated as known. Below, $`Z`$ and both error rates
depend on $`x_1`$:

``` r

n   <- 5000
x1  <- rnorm(n)
rho <- plogis(-0.5 + 1.5 * x1)   # P(Z = 1 | x)
p01 <- plogis(-2.5 + 1.0 * x1)   # P(Z_hat = 1 | Z = 0, x)
p10 <- plogis(-1.5 - 0.8 * x1)   # P(Z_hat = 0 | Z = 1, x)
z   <- rbinom(n, 1, rho)
zh  <- ifelse(z == 1, 1 - rbinom(n, 1, p10), rbinom(n, 1, p01))
y   <- rpois(n, exp(0.6 * z - 0.4 + 0.5 * x1))
dfx <- data.frame(y = y, z = zh, x1 = x1)

mx <- c("naive", "cs", "sub", "il", "cs_akn")
fit_avg <- mcglm(y ~ mc(z) + x1, data = dfx, method = mx,
                 p01 = mean(p01), p10 = mean(p10), pi_z = mean(rho))
fit_x   <- mcglm(y ~ mc(z) + x1, data = dfx, method = mx,
                 p01 = p01, p10 = p10, pi_z = rho)
gx <- rbind(averaged        = sapply(mx, function(k) coef(fit_avg, method = k)[[1]]),
            per_observation = sapply(mx, function(k) coef(fit_x, method = k)[[1]]),
            se              = sapply(mx, function(k) sqrt(vcov(fit_x, method = k)[1, 1])))
round(gx, 3)
#>                 naive    cs   sub    il cs_akn
#> averaged        0.456 0.818 0.660 0.645  1.306
#> per_observation 0.456 0.650 0.646 0.650  0.652
#> se              0.034 0.051 0.050 0.046  0.051
```

The true effect is $`\gamma_0 = 0.6`$. With the averaged probabilities
`cs` (0.818) and especially `cs_akn` (1.306), whose surrogate relies on
the error rates alone, are far from it; with the per-observation
probabilities the corrected estimates lie between 0.646 and 0.652.

**Estimated from a validation sample.** In practice the three
probabilities are unknown. With an audit, `misclass_formula` fits logits
of $`p_{01}(v)`$ and $`p_{10}(v)`$ on the audited units of each true
category, and `prevalence_formula` a logit of $`\rho(v)`$; their
uncertainty enters the stacked sandwich. Here the first 800 rows are
audited:

``` r

idx_x <- 1:800
val_x <- validation_sample(z[idx_x], index = idx_x)
mv <- c("naive", "cs", "sub", "ec", "cs_akn")
fit_v <- mcglm(y ~ mc(z) + x1, data = dfx, method = mv, validation = val_x,
               misclass_formula = ~ x1, prevalence_formula = ~ x1)
fit_v0 <- suppressWarnings(
  mcglm(y ~ mc(z) + x1, data = dfx, method = mv, validation = val_x))
gv <- rbind(constant    = sapply(mv, function(k) coef(fit_v0, method = k)[[1]]),
            formulas    = sapply(mv, function(k) coef(fit_v, method = k)[[1]]),
            se_formulas = sapply(mv, function(k) fit_v$se[[k]][[1]]))
round(gv, 3)
#>             naive    cs   sub    ec cs_akn
#> constant    0.456 0.653 0.585 0.587  0.777
#> formulas    0.456 0.660 0.637 0.638  0.655
#> se_formulas 0.034 0.060 0.052 0.045  0.067
```

With constant probabilities `cs_akn` gives 0.777 and `sub` 0.585; with
the formulas the corrected estimates lie between 0.637 and 0.660, within
one standard error of 0.6. Without the formulas
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
estimates constant probabilities and warns that the audit contradicts
them; the tests are kept in the fit:

``` r

fit_v0$covariate_tests[, c("check", "part", "statistic", "df", "p.value")]
#>               check  part statistic df      p.value
#> 1        prevalence Z ~ x 206.40146  1 8.375215e-47
#> 2 misclassification   p01  35.77141  1 2.218803e-09
#> 3 misclassification   p10  12.11917  1 4.990620e-04
#> 4 misclassification   all  47.89058  2 3.987436e-11
```

`il` and `onestep` are not yet available with `misclass_formula`.

### Confidence intervals

``` r

confint(fit, method = "sub")
#>                  2.5 %     97.5 %
#> gamma        0.7841311  0.9261835
#> (Intercept) -0.5797466 -0.4709165
#> x1           0.6601126  0.7209960
confint(fit, method = "cs_akn")
#>                  2.5 %     97.5 %
#> gamma        0.7845970  0.9272574
#> (Intercept) -0.5803202 -0.4703317
#> x1           0.6521881  0.7176108
```

### One-step (joint mixture likelihood)

With `fix_omega = FALSE` (default) the one-step estimator estimates the
mixture weights jointly with $`\psi`$ from the main study alone, so it
needs no misclassification probabilities but relies on the mixture being
identified by the response distribution; with `fix_omega = TRUE` and
known probabilities it equals `il` and `ec`. It uses `RTMB`.

``` r

fit_os <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
                method = c("naive", "onestep"))
coef(fit_os, method = "onestep")
#>       gamma (Intercept)          x1 
#>   0.8492809  -0.5019135   0.6972155
```

## `mclm()`: Gaussian-fixed convenience wrapper

[`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md) is a
thin wrapper around
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
with `family = "gaussian"`, in the spirit of base R’s
[`lm()`](https://rdrr.io/r/stats/lm.html) versus
[`glm()`](https://rdrr.io/r/stats/glm.html). All other arguments forward
unchanged and the returned object remains of class `"mcglm"`.

``` r

n  <- 4000
Pi <- matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2)
z  <- rbinom(n, 1, 0.4); zh <- z
zh[z == 0] <- rbinom(sum(z == 0), 1, 0.10)
zh[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.10)
x1 <- rnorm(n)
yg <- 0.8 * z - 0.5 + 0.7 * x1 + rnorm(n, 0, 0.5)

dfg <- data.frame(y = yg, z = factor(zh), x1 = x1)
fitg <- mclm(y ~ mc(z, Pi) + x1, data = dfg,
             method = c("naive", "sub", "il", "cs_akn"), pi_z = 0.4)
round(do.call(rbind, fitg$coefficients), 3)
#>        gamma (Intercept)    x1
#> naive  0.601      -0.415 0.698
#> cs_akn 0.765      -0.466 0.700
#> sub    0.763      -0.468 0.698
#> il     0.776      -0.472 0.697
```

For the Gaussian family `sub` and `cs_akn` have closed forms (linear
estimating equations), and `il` estimates the residual standard
deviation jointly (`fitg$nuisance$il$sigma`).

## Choosing a method

- **Default: `sub`.** It needs only the mean model, is never less
  efficient than `cs`, and supports every validation design.
- **Response distribution trusted: `il` or `ec`.** They are the
  efficient estimators for a correctly specified Poisson, Bernoulli or
  normal response. With an estimated misclassification matrix `il` also
  lets the main study inform it, and for an internal audit it needs no
  design weights when selection depends only on observed variables.
- **$`Z`$ may depend on the covariates:** add a prevalence model
  (`prevalence_formula = ~ ...`), or use `cs_akn`, which needs only
  $`\Pi`$. Without either, all other methods are biased; with an
  internal audit
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  tests for this association and warns.
- **The error rates may depend on the covariates ($`K = 2`$):** add
  `misclass_formula = ~ ...` (all methods except `il` and `onestep`);
  `cs_akn` relies on the error rates and is biased without it.
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  tests this too in internal audits.
- **Only $`\Pi`$ is credible (e.g. an external benchmark with another
  prevalence):** `cs_akn`, or the other methods with the prevalence
  re-estimated from the main study (`control_mc(prevalence = "em")`).
- **Small, shrinking misclassification:** `bca`/`bcm` are valid in that
  regime; with fixed misclassification `bca` keeps a first-order bias.
- **No information on the misclassification:** `onestep` with free
  mixture weights, if the response distribution identifies the mixture.
- **Multinomial response:** `naive` and `onestep` only.

## Result object and S3 methods

[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md) and
[`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md)
return objects of class `"mcglm"`:

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) – coefficient
  tables per method;
- [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`se.mcglm()`](https://ojalab.github.io/mismeasured/reference/se.mcglm.md)
  – with `method =` to select the estimator; `fit$se` holds all standard
  errors;
- [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) – on the
  original (proxy) data;
- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) – for the naive and
  one-step fits;
- `fit$nuisance`, `fit$mc_estimate`, `fit$convergence` – estimated
  misclassification quantities and solver status.

## References

Akazawa, K., Kinukawa, N. and Nakamura, T. (1998). A note on the
corrected score function adjusting for misclassification. *Journal of
the Japan Statistical Society*, 28(1), 115–123.
<doi:10.14490/jjss1995.28.115>.

Battaglia, L., Christensen, T., Hansen, S. and Sacher, S. (2025).
Inference for regression with variables generated by AI or machine
learning. *arXiv preprint* arXiv:2402.15585.
<doi:10.48550/arXiv.2402.15585>.

Nakamura, T. (1990). Corrected score function for errors-in-variables
models: methodology and application to generalized linear models.
*Biometrika*, 77(1), 127–137. <doi:10.1093/biomet/77.1.127>.

Warmuz, M. and Beręsewicz, M. (2026). Mass imputation inference for
non-probability samples with misclassified auxiliary variables. Working
paper.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002. <doi:10.1515/ijb-2017-0002>.
