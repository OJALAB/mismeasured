# Specifying validation samples for misclassification correction

## Why a validation sample

[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
corrects a regression for a covariate $`Z`$ that is observed only
through a proxy $`\hat Z`$, for example an occupation code assigned to
online job ads by a classifier. The correction needs the
misclassification probabilities

``` math
\Pi_{j\ell} = \Pr(\hat Z = j \mid Z = \ell), \qquad
\pi_\ell = \Pr(Z = \ell),
```

or equivalently the predictive probabilities
$`W_{j\ell} = \Pr(Z = \ell \mid \hat Z = j)`$. When they are not known,
they are estimated from a **validation (audit) sample** in which the
true category $`Z`$ is recorded next to $`\hat Z`$. How the audit was
drawn decides how it must be described to the package. This vignette
walks through the common designs.

The workflow has three steps:

1.  describe the audit with
    [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md);
2.  optionally estimate and inspect the probabilities with
    [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
    and
    [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md);
3.  fit the model with `mc(z, estimate)` in the formula or with
    `validation =`.

The corrected estimators of
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md) use
the estimated probabilities in different ways:

| Method | Use of the validation sample |
|----|----|
| `"sub"` (default) | probabilities estimated from the audit; standard errors include their estimation uncertainty, for every design below |
| `"ec"` | as `"sub"`, with the expectation-corrected score (uses the full response distribution) |
| `"il"` | probabilities estimated *jointly* with the regression from the audit and the regression data (induced likelihood); for internal audits no design weights are needed |
| `"cs_akn"` | only $`\Pi`$ estimated from the audit; the prevalence is not used, so it remains valid when $`Z`$ depends on the covariates |
| `"cs"`, `"bca"`, `"bcm"`, `"onestep"` | estimated probabilities used as plug-ins (point estimates do not use the audit’s true categories); standard errors include their uncertainty, for every design below |

The examples below use `"sub"`; the last sections compare it with the
other estimators.

## The two basic designs

|  | Internal validation | External validation |
|----|----|----|
| Who is audited | a subsample of the rows used in the regression | units outside the regression data |
| What is recorded | true $`Z`$ for the audited rows | true $`Z`$ and proxy $`\hat Z`$ |
| Specification | `validation_sample(z, index = rows)` | `validation_sample(z, z_hat = proxies)` |
| What must carry over | nothing; the audit is part of the data | $`\Pi`$ (always) and $`\pi`$ (unless `prevalence = "em"`) |

**Categories are matched by label.** `z` and `z_hat` can be factors,
character vectors or numbers, and they are matched to the categories of
the [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
variable by their labels, never by position. If the proxy in the data is
a factor `occ` with levels `"clerk"`, `"manager"`, `"sales"`, pass the
audit as those labels, in any order:

``` r

validation_sample(z = audit$true_occ, index = audit$row)   # "clerk", "sales", ...
```

Numbers are compared as labels too. They fit an integer-coded proxy
(categories `0, 1, ...`) or a factor whose levels are those numbers
(e.g. ISCO major groups `1`, …, `9`), and are rejected with an
explanatory error for a proxy with other labels. A label that is not a
category of the model, such as a typo, is an error. The estimated
$`\Pi`$, $`\pi`$ and $`W`$ are labelled by category.

**Rows.** For internal validation, `index` gives row numbers of the data
passed to
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md).
Subset or remove missing values **before** building the index.

## A running example

``` r

Pi_true <- matrix(c(0.88, 0.12,     # column 1: P(z_hat | Z = 0)
                    0.15, 0.85),    # column 2: P(z_hat | Z = 1)
                  2, 2)
simulate <- function(n, prev = 0.35, Pi = Pi_true) {
  z     <- rbinom(n, 1, prev)
  z_hat <- ifelse(z == 1, rbinom(n, 1, Pi[2, 2]), rbinom(n, 1, Pi[2, 1]))
  x1    <- rnorm(n)
  y     <- rpois(n, exp(-0.3 + 0.8 * z + 0.5 * x1))
  data.frame(y, z_true = z, z = z_hat, x1)
}
df <- simulate(5000)
```

The regression data `df` contain the proxy `z`; the true category
`z_true` is used below only to create audits and for comparison. The
target is $`\gamma = 0.8`$ with intercept $`-0.3`$.

``` r

fit_naive <- mcglm(y ~ mc(z) + x1, data = df, method = "naive")
coef(summary(fit_naive))$naive
#>               Estimate Std. Error   z value      Pr(>|z|)
#> gamma        0.5473612 0.02716329 20.150773  2.649445e-90
#> (Intercept) -0.1936778 0.02049406 -9.450436  3.374228e-21
#> x1           0.4981278 0.01310380 38.013997 3.388816e-316
```

## Scenario 1: external validation from the same population

A separate gold-standard sample of 400 units, drawn the same way as the
regression data, has both the true and the predicted category.

``` r

df_gold <- simulate(400)
val1 <- validation_sample(z = df_gold$z_true, z_hat = df_gold$z)
val1
#> Validation sample (external): n = 400, simple random sample, Hajek estimator
#>      z
#> z_hat   0   1
#>     0 226  23
#>     1  31 120
fit1 <- mcglm(y ~ mc(z) + x1, data = df, method = c("naive", "sub"),
              validation = val1)
summary(fit1)
#> 
#> Call:
#> mcglm(formula = y ~ mc(z) + x1, data = df, method = c("naive", 
#>     "sub"), validation = val1)
#> 
#> Family: poisson  |  n = 5000, K = 2, p = 3
#> Methods: naive, sub
#> 
#> --- NAIVE ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.54736    0.02716   20.15   <2e-16 ***
#> (Intercept) -0.19368    0.02049   -9.45   <2e-16 ***
#> x1           0.49813    0.01310   38.01   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> --- SUB ---
#>             Estimate Std. Error z value Pr(>|z|)    
#> gamma        0.76430    0.05411  14.125   <2e-16 ***
#> (Intercept) -0.29442    0.03532  -8.336   <2e-16 ***
#> x1           0.49813    0.01310  38.014   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual deviance (naive): 5846  on 4997 degrees of freedom
#> AIC (naive): 13430
#> 
#> Bias correction (difference from naive):
#>              sub       
#> gamma         2.169e-01
#> (Intercept)  -1.007e-01
#> x1            8.230e-11
```

Note that `mc(z)` has no matrix: the probabilities come from the audit.
Supplying a matrix (or `pi_z`, `p01`, …) together with a validation
sample is an error, so the two sources cannot be mixed by accident.

The estimated quantities are kept in the fit:

``` r

fit1$nuisance$sub$Pi
#>      z
#> z_hat         0         1
#>     0 0.8793774 0.1608392
#>     1 0.1206226 0.8391608
fit1$nuisance$sub$pi_z
#>      0      1 
#> 0.6425 0.3575
```

## Scenario 2: external validation from a different population

Often the gold-standard data come from elsewhere, e.g. a labelled
benchmark with a different occupational mix. Then only the classifier’s
error rates $`\Pi`$ can be assumed to carry over, not the prevalence.
Use `prevalence = "em"`: $`\pi`$ is re-estimated by maximum likelihood
from the proxy frequencies in `df` given $`\hat\Pi`$ (the EM procedure
of Saerens, Latinne and Decaestecker, 2002).

``` r

df_bench <- simulate(400, prev = 0.6)          # different prevalence
val2 <- validation_sample(df_bench$z_true, df_bench$z)

fit2_audit <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                    validation = val2)
fit2_em    <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                    validation = val2,
                    mc_control = control_mc(prevalence = "em"))
fit2_ec    <- mcglm(y ~ mc(z) + x1, data = df, method = "ec",
                    validation = val2,
                    mc_control = control_mc(prevalence = "em"))
rbind(prevalence_from_audit    = coef(fit2_audit),
      prevalence_from_df       = coef(fit2_em),
      ec_prevalence_from_df    = coef(fit2_ec))
#>                           gamma (Intercept)        x1
#> prevalence_from_audit 0.8567109  -0.4414543 0.4981278
#> prevalence_from_df    0.7847017  -0.2998896 0.4981278
#> ec_prevalence_from_df 0.7761062  -0.2956776 0.4975137
```

Taking the prevalence from the benchmark gives $`\hat\pi = 0.573`$,
while the prevalence in the regression data is 0.341. The correction is
then miscalibrated, most visibly in the intercept (-0.441 against the
true $`-0.3`$). With `prevalence = "em"` the prevalence is re-estimated
from `df` as 0.347 and the intercept becomes -0.300. If
$`\hat\Pi^{-1}\hat p`$ falls outside the simplex, EM returns the
boundary estimate with a warning instead of clamping; the standard
errors are then not available.

For an external audit from another population, `"ec"` with
`prevalence = "em"` is the two-step estimator: $`\Pi`$ comes from the
benchmark alone, and the prevalence and the regression from `df`. Its
standard errors include the estimation of both. `"il"` also uses `df` to
estimate $`\Pi`$, which makes it more precise when the error rates carry
over exactly but biased when they do not, so `"ec"` is the safer choice
for an external audit. `control_mc(il_feedback = 0)` turns `"il"` into
the same two-step estimator, with $`\Pi`$ from the benchmark alone and
the prevalence estimated jointly with the regression, and adds a score
test of whether `df` agrees with the benchmark’s $`\Pi`$ (overall and
for the errors of each true class):

``` r

fit2_il0 <- mcglm(y ~ mc(z) + x1, data = df, method = "il",
                  validation = val2,
                  mc_control = control_mc(il_feedback = 0))
fit2_il0$transport_test
#> Score test of the audit's misclassification probabilities in the main study
#>   statistic = 19.4 on 2 df, p = 6.124e-05
#>   by true class (errors of that class):
#>  class statistic df   p_value
#>      0     10.90  1 0.0009613
#>      1     11.48  1 0.0007035
```

The test is evaluated at the joint fit (`il_feedback = 1`, the fit under
the null hypothesis that `df` shares the benchmark’s $`\Pi`$). It has
power when the outcome separates the classes; with a weak association
between $`y`$ and the category the regression data say little about
$`\Pi`$ and the test rarely rejects. A 0/1 outcome is the extreme case:
with $`K`$ proxy categories the regression data have $`2K - 1`$ free
cell probabilities per covariate pattern, which the $`K`$ class means
and $`K - 1`$ prevalences use up, so $`\Pi`$ is identified only through
the benchmark’s prevalence and the functional form of the covariates.
The test is then conservative and has little power,
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
warns, and a large p-value is not evidence that $`\Pi`$ transports. With
fewer than about ten audited units of an error type the chi-squared
approximation is rough and the test rejects somewhat too often (about 8%
at the 5% level for three categories and 400 audited units); the printed
test notes both cases.

With an internal audit, `il_feedback = 0` estimates $`\Pi`$ from the
audited rows with their design weights (the estimate of
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)),
so a declared design, such as `strata = "z_hat"`, is respected.

## Scenario 3: internal simple random subsample

A random 10% of the regression rows are sent for manual coding.

``` r

idx3 <- sample(nrow(df), 500)
val3 <- validation_sample(z = df$z_true[idx3], index = idx3)
fit3 <- mcglm(y ~ mc(z) + x1, data = df, method = "sub", validation = val3)
coef(summary(fit3))$sub
#>               Estimate Std. Error   z value     Pr(>|z|)
#> gamma        0.7931603 0.04944712 16.040576 6.653467e-58
#> (Intercept) -0.2945008 0.03135113 -9.393625 5.796993e-21
#> x1           0.4990998 0.01288884 38.723415 0.000000e+00
fit3$nuisance$sub$beta_equation
#> [1] "yi"
```

The proxies of the audited rows are read from `df`. The audited rows
also enter the regression with their **true** category, replacing the
corrected score (Yi, Yan, Liao and Spiegelman, 2019, eq. 23;
`beta_equation = "yi"`). This uses the extra information. It is valid
when the corrected score still has mean zero among the rows that were
*not* audited, which depends on the method:

- `"sub"`: selection into the audit may depend on $`(\hat Z, x)`$, but
  not on the outcome;
- `"ec"`: selection may depend on the observed $`(y, \hat Z, x)`$;
- `"cs_akn"`: selection must not depend on the proxy $`\hat Z`$ (given
  $`y`$, $`x`$ and the true category).

`beta_equation = "auto"` (the default) uses this equation only for
designs that are known to satisfy the method’s condition: a simple
random audit for every method, and an audit declared with
`strata = "z_hat"` for `"sub"` and `"ec"`. In every other case
(user-supplied strata or design weights, which may depend on the
outcome, and `"cs_akn"` with a proxy-stratified audit) it uses the
design-weighted equation of Scenario 5, which is valid for any known
inclusion probabilities. `"il"` uses the likelihood of the audited rows
and needs neither.

## Scenario 4: audit stratified by the predicted category

Audits are usually drawn per predicted class, e.g. 250 ads predicted as
each occupation, regardless of how common the class is. The audited
units are then **not** representative: rare predicted classes are
oversampled. Declare the stratification with `strata = "z_hat"`; the
weights $`N_j/n_j`$ are computed from the proxy counts in `df`.

``` r

idx4 <- unlist(lapply(0:1, function(j) sample(which(df$z == j), 250)))
val4 <- validation_sample(df$z_true[idx4], index = idx4, strata = "z_hat")
val4_ignored <- validation_sample(df$z_true[idx4], index = idx4)

est4 <- estimate_mc(val4, z_hat = df$z)
est4_ignored <- estimate_mc(val4_ignored, z_hat = df$z)
list(true = Pi_true, stratified = round(est4$Pi, 3),
     ignored = round(est4_ignored$Pi, 3))
#> $true
#>      [,1] [,2]
#> [1,] 0.88 0.15
#> [2,] 0.12 0.85
#> 
#> $stratified
#>      z
#> z_hat     0     1
#>     0 0.879 0.134
#>     1 0.121 0.866
#> 
#> $ignored
#>      z
#> z_hat     0     1
#>     0 0.811 0.084
#>     1 0.189 0.916
```

Ignoring the design distorts $`\hat\Pi`$ because column proportions are
computed over a sample with the wrong mix of predicted classes, and it
distorts the audit’s share of each true class:

``` r

rbind(stratified = est4$pi, ignored = est4_ignored$pi,
      truth = prop.table(table(df$z_true)))
#>                    0         1
#> stratified 0.6632784 0.3367216
#> ignored    0.5720000 0.4280000
#> truth      0.6586000 0.3414000
```

The predictive matrix $`W`$, however, is the within-stratum proportion
of each true class either way, because sampling within predicted classes
does not change $`\Pr(Z \mid \hat Z)`$:

``` r

all.equal(est4$W, est4_ignored$W)
#> [1] TRUE
```

`"sub"` with the prevalence taken from the audit uses only $`W`$, so for
it declaring or ignoring the strata gives the same fit. The design
matters as soon as $`\hat\Pi`$ or $`\hat\pi`$ are used on their own, for
instance when the prevalence is re-estimated from `df` with
`prevalence = "em"`:

``` r

fit4 <- mcglm(y ~ mc(z) + x1, data = df, method = "sub", validation = val4)
fit4_ignored <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                      validation = val4_ignored)
em <- control_mc(prevalence = "em")
fit4_em <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                 validation = val4, mc_control = em)
fit4_ignored_em <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                         validation = val4_ignored, mc_control = em)
rbind(declared = coef(fit4), ignored = coef(fit4_ignored),
      declared_em = coef(fit4_em), ignored_em = coef(fit4_ignored_em))
#>                 gamma (Intercept)        x1
#> declared    0.7545504  -0.2756795 0.4975407
#> ignored     0.7545504  -0.2756795 0.4975407
#> declared_em 0.7545504  -0.2756795 0.4975407
#> ignored_em  0.8248431  -0.2434772 0.4983762
```

Declaring the design is therefore always the safe choice.

## Scenario 5: audit with known, unequal inclusion probabilities

Suppose the audit is a subsample of a nonprobability sample
(e.g. scraped job ads) drawn with inclusion probabilities that depend on
the ad, for instance oversampling ads with a high response or a low
classifier confidence. Pass the design weights
$`d_i = 1/\text{inclusion probability}`$:

``` r

p_incl <- ifelse(df$y == 0, 0.04, 0.15)          # depends on the outcome
idx5   <- which(runif(nrow(df)) < p_incl)
val5 <- validation_sample(df$z_true[idx5], index = idx5,
                          weights = 1 / p_incl[idx5])
fit5 <- mcglm(y ~ mc(z) + x1, data = df, method = "sub", validation = val5)
coef(summary(fit5))$sub
#>               Estimate Std. Error   z value      Pr(>|z|)
#> gamma        0.7633875 0.10042541  7.601537  2.926347e-14
#> (Intercept) -0.3046695 0.05411061 -5.630495  1.796933e-08
#> x1           0.4825946 0.01961811 24.599446 1.280536e-133
fit5$nuisance$sub$beta_equation
#> [1] "weighted"
```

With design weights or user-supplied strata, `beta_equation = "auto"`
switches to the design-weighted estimating equation

``` math
\sum_{i} U_i(\psi) + \sum_{i \in V} d_i\{S_i(\psi) - U_i(\psi)\} = 0,
```

where the first sum runs over all rows of `df`, $`V`$ is the audit,
$`U`$ the corrected score and $`S`$ the score at the true category. It
is unbiased for any known inclusion probabilities, including selection
that depends on the outcome, and for any corrected score $`U`$. It is
less precise than the unweighted equation of Scenario 3, so when
user-supplied strata or weights depend only on the proxy and the model’s
covariates, request `control_mc(beta_equation = "yi")` for `"sub"` or
`"ec"`. `"cs_akn"` uses the design-weighted equation for every internal
audit selected on the proxy, including `strata = "z_hat"`: among the
rows left out of such an audit the proxy no longer follows $`\Pi`$ given
the true category, and the unweighted equation is biased (an explicit
`beta_equation = "yi"` warns).

### Hajek or Horvitz–Thompson

`estimator` chooses how weighted totals are turned into proportions:

``` r

val5_ht <- validation_sample(df$z_true[idx5], index = idx5,
                             weights = 1 / p_incl[idx5], estimator = "ht")
est5    <- estimate_mc(val5, z_hat = df$z)
est5_ht <- estimate_mc(val5_ht, z_hat = df$z)
rbind(hajek = est5$pi, ht = est5_ht$pi)
#>               0         1
#> hajek 0.6225187 0.3774813
#> ht    0.6133333 0.3866667
all.equal(est5$Pi, est5_ht$Pi)
#> [1] TRUE
fit5_ht <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                 validation = val5_ht)
```

The misclassification matrix is a ratio of two weighted totals and is
the same under both. The prevalence differs: Hajek divides by
$`\sum d_i`$, HT by the frame size $`N`$ (for an internal audit, the
number of rows of `df`). Hajek is the usual choice; HT is exactly
design-unbiased for totals when $`N`$ is known. The standard errors of
the HT prevalence treat the audit’s size as fixed. For an internal audit
drawn as a simple random or proxy-stratified sample they use the
finite-population (two-phase) variance; with `weights =` an internal
audit is taken as drawn independently unit by unit (Poisson sampling).
For an *external* audit with unequal weights the size is taken as fixed
by default. If it was itself random (each unit of the frame drawn
independently with its own probability), the HT total also varies with
the realised size and the default standard error is too small (by about
20% in our simulations): declare the design with
`validation_sample(..., sampling = "poisson")`, which gives the HT
prevalence the variance of Poisson sampling from the frame of `N` units
(delta method, bootstrap and posterior alike). The Hajek ratio does not
depend on the realised size and is the same under both declarations.

## Scenario 6: external audit stratified by predicted class

When a stratified audit was drawn from a separate frame (e.g. last
quarter’s ads), give the frame’s stratum sizes:

``` r

df_frame <- simulate(20000)
idx6 <- unlist(lapply(0:1, function(j) sample(which(df_frame$z == j), 200)))
val6 <- validation_sample(df_frame$z_true[idx6], df_frame$z[idx6],
                          strata = "z_hat",
                          N_strata = c(`0` = sum(df_frame$z == 0),
                                       `1` = sum(df_frame$z == 1)))
fit6 <- mcglm(y ~ mc(z) + x1, data = df, method = "sub", validation = val6)
coef(summary(fit6))$sub
#>               Estimate Std. Error   z value      Pr(>|z|)
#> gamma        0.7095546 0.04631175 15.321263  5.513571e-53
#> (Intercept) -0.2683041 0.03223636 -8.323026  8.574565e-17
#> x1           0.4981278 0.01310380 38.013997 3.388816e-316
```

User-defined strata work the same way (`strata = region`, with
`N_strata` named by stratum, or with explicit `weights`). For an
external sample, standard errors use a stratum-centred, with-replacement
variance.

## Estimate once, inspect, then fit

[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
can be run on its own to look at the estimates before any regression is
fitted:

``` r

est3 <- estimate_mc(val3, z_hat = df$z)
summary(est3)
#> Estimated misclassification (K = 2) from an internal validation sample (n = 500)
#> Prevalence: validation; estimator: Hajek
#> 
#> Pi = P(z_hat = row | z = column):
#>      z
#> z_hat      0      1
#>     0 0.8649 0.1617
#>     1 0.1351 0.8383
#> 
#> Latent prevalence pi:
#>     0     1 
#> 0.666 0.334 
#> 
#> Free parameters (indices are 0-based codes of 0, 1; row/category 0 implied):
#>         Estimate Std. Error
#> Pi[1,0]   0.1351     0.0187
#> Pi[1,1]   0.8383     0.0285
#> pi[1]     0.3340     0.0211
#> 
#> Misclassification diagnostics
#>   smallest singular value of Pi: 0.7027
#>   condition number of Pi:        1.424
#>   |1 - p01 - p10|: 0.7032
#>   validation units per true category: 0=333, 1=167 
#>   empty cells of Pi: 0 
#>   No problems detected.
```

[`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
reports the smallest singular value and condition number of $`\hat\Pi`$,
the number of audited units per true class, empty cells, and whether the
prevalence is on the boundary. Problems produce a warning by default;
use `control_mc(on_ill = "error")` to stop instead. A nearly
uninformative classifier is flagged:

``` r

weak <- validation_sample(z     = rep(0:1, each = 100),
                          z_hat = c(rep(0:1, c(51, 49)), rep(0:1, c(49, 51))))
diagnose_mc(estimate_mc(weak, control = control_mc(on_ill = "none")))
#> Misclassification diagnostics
#>   smallest singular value of Pi: 0.02
#>   condition number of Pi:        50
#>   |1 - p01 - p10|: 0.02
#>   validation units per true category: 0=100, 1=100 
#>   empty cells of Pi: 0 
#>   Problems:
#>    - smallest singular value of Pi 0.02 < 0.05
```

With many categories and a small audit, see
[`vignette("sparse", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/sparse.md)
for shrinkage estimators of $`\Pi`$ (`control_mc(estimator = "eb")`),
regularisation and bootstrap or posterior variances.

The estimate can then be passed in the formula:

``` r

fit3_est <- mcglm(y ~ mc(z, est3) + x1, data = df, method = "sub")
all.equal(coef(fit3_est), coef(fit3))
#> [1] TRUE
```

An estimate that used the proxies of `df` (internal audits, or
`prevalence = "em"`/`"inverse"`) belongs to that data set;
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
refuses to apply it to other data. An external estimate with
`prevalence = "validation"` can be reused across data sets.

## The estimate in `simex()`

The same estimate can be used by MC-SIMEX.
[`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md)
takes the estimated matrix and, with `mc_variance = "draws"` (default),
propagates its uncertainty by redrawing it from its sampling
distribution and combining the refits by Rubin’s rule:

``` r

est1 <- estimate_mc(val1)
fit_simex <- simex(y ~ mc(z, est1) + x1, data = transform(df, z = factor(z)),
                   family = poisson(), B = 30, mc_draws = 10)
round(rbind(estimate = coef(fit_simex),
            se = sqrt(diag(vcov(fit_simex))),
            se_conditional = sqrt(diag(fit_simex$vcov.conditional))), 3)
#>                    1 (Intercept)    x1
#> estimate       0.751      -0.285 0.499
#> se             0.051       0.033 0.014
#> se_conditional 0.041       0.027 0.014
```

The standard errors that account for the audit (`se`) exceed those that
treat the matrix as known. The point estimate of $`\gamma`$, 0.751,
reflects MC-SIMEX’s quadratic extrapolation, which is only approximate
for this Poisson model;
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
above is consistent.

## Propagating or ignoring the estimation uncertainty

By default (`variance = "delta"`), the regression and misclassification
estimating equations are stacked, so standard errors include the
uncertainty from a finite audit. `variance = "conditional"` treats the
estimates as known, which shows how much the audit size costs:

``` r

val_small <- validation_sample(df_gold$z_true[1:150], df_gold$z[1:150])
fit_small <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                   validation = val_small)
fit_small_cond <- mcglm(y ~ mc(z) + x1, data = df, method = "sub",
                        validation = val_small,
                        mc_control = control_mc(variance = "conditional"))
rbind(delta = fit_small$se$sub, conditional = fit_small_cond$se$sub)
#>                  gamma (Intercept)        x1
#> delta       0.07223423  0.03969122 0.0131038
#> conditional 0.03697476  0.02386751 0.0131038
```

## Comparing the designs

The table collects the estimates of $`\gamma`$ (true value 0.8) and the
intercept (true value $`-0.3`$) with their standard errors for the fits
above. Two benchmarks frame them: the infeasible regression on the true
category, and `"sub"` with the true misclassification probabilities.

``` r

fit_true  <- glm(y ~ z_true + x1, family = poisson, data = df)
fit_known <- mcglm(y ~ mc(z, Pi_true) + x1, data = df, method = "sub",
                   pi_z = 0.35)

estimates <- function(fit) {
  if (inherits(fit, "glm")) {
    cf <- coef(summary(fit))
    g  <- "z_true"
  } else {
    cf <- coef(summary(fit))[[fit$method[length(fit$method)]]]
    g  <- "gamma"
  }
  c(gamma = cf[g, 1], se_gamma = cf[g, 2],
    intercept = cf["(Intercept)", 1], se_intercept = cf["(Intercept)", 2])
}

fits <- list(
  "true Z (infeasible)"               = fit_true,
  "naive"                             = fit_naive,
  "known Pi and pi"                   = fit_known,
  "1 external, same population"       = fit1,
  "2 external, prevalence from audit" = fit2_audit,
  "2 external, prevalence by EM"      = fit2_em,
  "3 internal SRS"                    = fit3,
  "4 internal, strata declared"       = fit4,
  "4 internal, strata ignored"        = fit4_ignored,
  "4 strata declared, EM prevalence"  = fit4_em,
  "4 strata ignored, EM prevalence"   = fit4_ignored_em,
  "5 internal, weights (Hajek)"       = fit5,
  "5 internal, weights (HT)"          = fit5_ht,
  "6 external, strata"                = fit6,
  "small external audit"              = fit_small
)
n_audit <- c(NA, NA, NA, nrow(df_gold), nrow(df_bench), nrow(df_bench),
             length(idx3), rep(length(idx4), 4), length(idx5),
             length(idx5), length(idx6), 150)
comparison <- data.frame(n_audit, t(sapply(fits, estimates)))
knitr::kable(comparison, digits = 3)
```

|  | n_audit | gamma | se_gamma | intercept | se_intercept |
|:---|---:|---:|---:|---:|---:|
| true Z (infeasible) | NA | 0.771 | 0.026 | -0.288 | 0.020 |
| naive | NA | 0.547 | 0.027 | -0.194 | 0.020 |
| known Pi and pi | NA | 0.754 | 0.037 | -0.284 | 0.025 |
| 1 external, same population | 400 | 0.764 | 0.054 | -0.294 | 0.035 |
| 2 external, prevalence from audit | 400 | 0.857 | 0.076 | -0.441 | 0.064 |
| 2 external, prevalence by EM | 400 | 0.785 | 0.058 | -0.300 | 0.034 |
| 3 internal SRS | 500 | 0.793 | 0.049 | -0.295 | 0.031 |
| 4 internal, strata declared | 500 | 0.755 | 0.044 | -0.276 | 0.030 |
| 4 internal, strata ignored | 500 | 0.755 | 0.044 | -0.276 | 0.030 |
| 4 strata declared, EM prevalence | 500 | 0.755 | 0.044 | -0.276 | 0.030 |
| 4 strata ignored, EM prevalence | 500 | 0.825 | 0.057 | -0.243 | 0.024 |
| 5 internal, weights (Hajek) | 562 | 0.763 | 0.100 | -0.305 | 0.054 |
| 5 internal, weights (HT) | 562 | 0.764 | 0.101 | -0.305 | 0.054 |
| 6 external, strata | 400 | 0.710 | 0.046 | -0.268 | 0.032 |
| small external audit | 150 | 0.766 | 0.072 | -0.263 | 0.040 |

What the table shows for this draw:

- The naive estimate of $`\gamma`$ is attenuated (0.547).
- Even with the true probabilities, the correction costs precision: the
  standard error of $`\hat\gamma`$ rises from 0.026 with the true
  category to 0.037.
- Estimating the probabilities from an audit adds to it, and the smaller
  the audit, the larger the addition: 0.054 with 400 external units
  against 0.072 with 150.
- The internal SRS audit of 500 rows also contributes their true
  category to the regression; its standard error is 0.049.
- A misspecified design is not flagged by the standard errors; it moves
  the point estimates. With the benchmark’s prevalence the intercept is
  -0.441 against -0.300 with EM. Ignoring the stratification leaves the
  default fit unchanged (0.755), but with EM it moves $`\hat\gamma`$
  from 0.755 to 0.825.
- The audit with outcome-dependent inclusion probabilities (scenario 5)
  has the largest standard error, 0.100: the design-weighted equation
  protects against selection on the outcome at the price of variable
  weights.
- Scenario 6 lies 2.0 standard errors from the true $`\gamma`$, which a
  single draw can produce.

A single draw is shown; in repeated samples the correctly specified
designs are unbiased and their standard errors match the sampling spread
(see the package tests).

## Choice of estimator

The same audit can be used with the expectation correction and the
induced likelihood. Both use the whole response distribution; the
induced likelihood also lets the regression data inform the
misclassification probabilities.

``` r

gamma_table <- function(fit)
  rbind(estimate = sapply(fit$coefficients, function(b) b[["gamma"]]),
        se       = sapply(fit$se, function(b) b[["gamma"]]))
fit3_all <- mcglm(y ~ mc(z) + x1, data = df, method = c("sub", "ec", "il"),
                  validation = val3)
gamma_table(fit3_all)
#>               naive        sub        ec         il
#> estimate 0.54736121 0.79316028 0.7775898 0.77256867
#> se       0.02716329 0.04944712 0.0367963 0.03493473
```

With an outcome-dependent audit (scenario 5), `"ec"` and `"sub"` rely on
the design weights, while `"il"` does not need them because the
selection depends only on observed variables:

``` r

fit5_all <- mcglm(y ~ mc(z) + x1, data = df, method = c("sub", "ec", "il"),
                  validation = val5)
g5 <- gamma_table(fit5_all)
g5
#>               naive       sub         ec        il
#> estimate 0.54736121 0.7633875 0.65462691 0.7757306
#> se       0.02716329 0.1004254 0.07625521 0.0335111
```

The standard error of $`\hat\gamma`$ is 0.100 for `"sub"`, 0.076 for
`"ec"` and 0.034 for `"il"`: the induced likelihood needs no design
weights, whose variability inflates the other two, and it also uses the
regression data to estimate the misclassification probabilities. In this
draw the `"ec"` estimate lies 1.9 standard errors from the true value;
in repeated samples of this design all three are unbiased and their
standard errors match the sampling spread (see the package tests).

### When `"sub"`, `"cs"` or `"cs_akn"` find no solution

In a model with only the category (and no covariates), `"sub"`, `"cs"`
and `"cs_akn"` solve linear equations of the same form: the proxy-class
means of $`y`$ are mixtures of the true-class means. `"cs_akn"` builds
the mixture from $`\Pi`$ and the observed proxy shares, `"sub"` and
`"cs"` from $`\Pi`$ and the prevalence $`\pi`$. The three systems, and
their solutions, are identical when $`\pi = \Pi^{-1}\hat p`$ with
$`\hat p`$ the proxy shares (the prevalence inferred from the proxies
when no audit is given); with a prevalence taken from an audit or
supplied by the user they differ, and so do the estimates. When the
true-class means that solve them fall outside the range of $`y`$ (below
0 for a binary outcome, say), there is no solution and the solvers
diverge.
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
then sets those methods’ estimates to `NA` and warns with a range test
of the implied class means; `control_mc(on_no_root = "error")` stops
instead, and `control_mc(on_no_root = "bound")` refits them with the
class means held inside the range (a class held at 0 gets a coefficient
near $`-28`$ and no standard error; the other standard errors treat that
class as fixed at 0). With other covariates in the model, the class that
the range test places outside is held at the bound on every row and the
other coefficients are refitted by GMM.
[`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
runs the same test on any fit:

``` r

diagnose_mc(fit3_all)$range
#>   class     mean         se status
#> 1     0 0.845920 0.05412511 inside
#> 2     1 1.891669 0.14954792 inside
```

A class mean outside the range by more than two standard errors means
that $`\Pi`$ does not fit the study (it does not carry over from the
audit, or the errors depend on the outcome). One outside by less is a
true mean near the bound, and `"ec"` then returns the estimate on the
boundary.

Near a bound, Wald intervals on the link scale undercover, and for a
class held at 0 they do not exist. In this model
[`confint()`](https://rdrr.io/r/stats/confint.html) for `"sub"`, `"cs"`
and `"cs_akn"` therefore inverts the Wald test of the unconstrained
class means and keeps them in the range of $`y`$: a class whose mean can
be 0 gets $`-\infty`$ as its lower limit, and the attribute
`class_means` holds the intervals of the class means. These intervals
keep their nominal coverage at and near the bound; with
`variance = "bootstrap"`, `confint(type = "percentile")` gives the
percentile intervals instead.

## When the true category depends on the covariates

`"sub"`, `"ec"` and `"il"` (and `"cs"`) assume that $`Z`$ is independent
of the covariates $`x`$: they use one prevalence $`\pi`$ for every row.
When, for example, occupations differ by region or firm size, that
assumption fails. The corrected score `"cs_akn"` needs only $`\Pi`$ and
stays consistent:

``` r

df_dep <- df
df_dep$z_true <- rbinom(nrow(df), 1, plogis(-0.8 + 1.2 * df$x1))
df_dep$z <- ifelse(df_dep$z_true == 1, rbinom(nrow(df), 1, Pi_true[2, 2]),
                   rbinom(nrow(df), 1, Pi_true[2, 1]))
df_dep$y <- rpois(nrow(df), exp(-0.3 + 0.8 * df_dep$z_true + 0.5 * df$x1))
idx_dep <- sample(nrow(df), 500)
fit_dep <- mcglm(y ~ mc(z) + x1, data = df_dep,
                 method = c("sub", "il", "cs_akn"),
                 validation = validation_sample(df_dep$z_true[idx_dep],
                                                index = idx_dep))
#> Warning: In the validation sample the true category of z is associated with the
#> covariates (LR = 114, df = 1, p = <2e-16). sub/il assume a constant prevalence;
#> consider prevalence_formula = ~ x1 or method = 'cs_akn'.
fit_dep_true <- glm(y ~ z_true + x1, family = poisson, data = df_dep)

dep <- cbind(
  "true Z (infeasible)" = c(coef(fit_dep_true)[c("z_true", "x1")],
                            sqrt(diag(vcov(fit_dep_true)))[c("z_true", "x1")]),
  sapply(c("sub", "il", "cs_akn"), function(m)
    c(coef(fit_dep, method = m)[c("gamma", "x1")],
      fit_dep$se[[m]][c("gamma", "x1")])))
rownames(dep) <- c("gamma", "x1", "se_gamma", "se_x1")
round(dep, 3)
#>          true Z (infeasible)   sub    il cs_akn
#> gamma                  0.811 0.756 0.768  0.875
#> x1                     0.466 0.539 0.532  0.423
#> se_gamma               0.029 0.052 0.040  0.086
#> se_x1                  0.013 0.013 0.014  0.032
```

The fit on the true category is the reference for this draw (its slope
of `x1` is 0.466; the true value is 0.5). Against it, `"sub"` and `"il"`
move the slope by +0.073 and +0.066: with $`Z`$ correlated with `x1`, a
single prevalence makes them attribute part of the effect of $`Z`$ to
`x1`, and this bias does not shrink with the sample size. `"cs_akn"`
differs by -0.042, that is 1.3 of its standard errors (0.032), which is
ordinary sampling variation; in repeated samples it is unbiased. Its
standard errors are larger: it needs neither the independence of $`Z`$
and $`x`$ nor a model for $`\Pr(Z \mid x)`$.

Because the audit is internal,
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
also tested whether the true category is associated with the covariates
in the audit (and, within each true category, whether the
misclassification is) and warned about the prevalence:

``` r

fit_dep$covariate_tests
#>               check  part   statistic df      p.value   n note
#> 1        prevalence Z ~ x 114.1997547  1 1.178210e-26 500     
#> 2 misclassification   p01   0.3281963  1 5.667231e-01 328     
#> 3 misclassification   p10   0.1732176  1 6.772679e-01 172     
#> 4 misclassification   all   0.5014139  2 7.782504e-01 500
```

The remedy is a covariate-dependent prevalence, a multinomial logit for
$`\Pr(Z \mid x)`$ fitted with
[`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) (Yi et
al., 2019, Section 4.3), given as `prevalence_formula`:

``` r

fit_dep_pm <- mcglm(y ~ mc(z) + x1, data = df_dep,
                    method = c("sub", "il"),
                    validation = validation_sample(df_dep$z_true[idx_dep],
                                                   index = idx_dep),
                    prevalence_formula = ~ x1)
dep_pm <- sapply(c("sub", "il"), function(m)
  c(coef(fit_dep_pm, method = m)[c("gamma", "x1")],
    fit_dep_pm$se[[m]][c("gamma", "x1")]))
rownames(dep_pm) <- c("gamma", "x1", "se_gamma", "se_x1")
round(cbind(dep, model_sub = dep_pm[, "sub"], model_il = dep_pm[, "il"]), 3)
#>          true Z (infeasible)   sub    il cs_akn model_sub model_il
#> gamma                  0.811 0.756 0.768  0.875     0.834    0.845
#> x1                     0.466 0.539 0.532  0.423     0.449    0.446
#> se_gamma               0.029 0.052 0.040  0.086     0.065    0.042
#> se_x1                  0.013 0.013 0.014  0.032     0.021    0.016
```

With the prevalence model the slopes of `"sub"` and `"il"` differ from
the true-category fit by -0.017 and -0.020, and they keep smaller
standard errors than `"cs_akn"`. For an external audit, give its
covariates with `validation_sample(z, z_hat, data = audit_df)`, or
estimate the model from the regression data’s proxies with
`prevalence_formula = ~ x1` and `control_mc(prevalence = "em")`. A
formula made of factors only, such as `prevalence_formula = ~ region`,
is saturated: the prevalence is estimated in each cell (each region), as
the audit’s class shares or by maximum likelihood with `"em"`. A class
that the audit never shows in a cell, or whose maximum-likelihood
prevalence is 0, is fixed at 0 there with a warning, and
[`print()`](https://rdrr.io/r/base/print.html) and
[`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
of the estimate list these cells.
[`confint()`](https://rdrr.io/r/stats/confint.html) of the estimate
(`confint(fit$mc_estimate)` for a fit) gives every class in every cell
an interval: with `"em"` the Wald interval of the cell’s prevalence
solved without the bound at 0, kept inside $`[0, 1]`$, which is
one-sided for a class at 0; with `"validation"` a Clopper-Pearson
interval at the audit’s effective sample size in the cell. When the
error rates themselves depend on covariates, `misclass_formula = ~ x1`
fits logits of $`p_{01}(x)`$ and $`p_{10}(x)`$ ($`K = 2`$), or one
multinomial logit of the proxy per true category ($`K > 2`$, slopes
shared by the errors of a category unless
`control_mc(misclass_slopes = "separate")`), on the audit in the same
way (see the mcglm vignette). `"cs_akn"` then inverts the
misclassification matrix of every row and suits accurate classifiers
only;
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
stops when a row comes near singular. If an error type never occurs at
one level of a covariate, or a level has no audited unit of some
category, maximum likelihood has no finite solution and the standard
errors are `NA`; `control_mc(misclass_prior = 1)` adds one pseudo-unit
per cell and true category, classified as that category’s audited units
are overall, which keeps the fit finite and counts in the standard
errors.

## Summary

| Audit design | [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md) call | Notes |
|----|----|----|
| External, same population | `(z, z_hat)` | assumes $`\Pi`$ and $`\pi`$ carry over |
| External, different population | `(z, z_hat)` + `control_mc(prevalence = "em")` | only $`\Pi`$ carries over; `method = "ec"` is the two-step estimator |
| Internal SRS | `(z, index = rows)` | audited rows use their true category |
| Internal, fixed $`n`$ per predicted class | `(z, index = rows, strata = "z_hat")` | weights $`N_j/n_j`$ from the data; `"cs_akn"` uses the design-weighted equation |
| Internal, unequal known probabilities | `(z, index = rows, weights = 1/p)` | design-weighted equation; Hajek or `estimator = "ht"` |
| External, stratified | `(z, z_hat, strata = ..., N_strata = ...)` | stratum-centred variance |
| True category depends on covariates | any of the above + `prevalence_formula = ~ x1 + ...`, or `method = "cs_akn"` | external audits with `prevalence = "validation"` need `validation_sample(data = )` |
| Error rates depend on covariates | any of the above + `misclass_formula = ~ x1 + ...` | external audits need `validation_sample(data = )`; $`K > 2`$: `control_mc(misclass_slopes = )` |

## References

Saerens, M., Latinne, P. and Decaestecker, C. (2002). Adjusting the
outputs of a classifier to new a priori probabilities: a simple
procedure. *Neural Computation*, 14(1), 21–41.
<doi:10.1162/089976602753284446>.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002. <doi:10.1515/ijb-2017-0002>.
