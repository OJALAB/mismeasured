# Sparse validation samples: shrinkage, diagnostics and variance

With many categories – occupations, industries, products – an audit of a
few hundred units leaves some true classes with a handful of
observations and many cells of the misclassification table empty. This
vignette gives the mathematics behind the estimators of
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
and the variance options of
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md) for
that situation, and shows them on an example. For how to describe the
audit itself see
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md).

## Notation

The latent category $`Z \in \{0, \dots, K-1\}`$ is observed through a
proxy $`\hat Z`$. The misclassification matrix, the prevalence and the
predictive matrix are
``` math
\Pi_{j\ell} = \Pr(\hat Z = j \mid Z = \ell), \qquad
\pi_\ell = \Pr(Z = \ell), \qquad
W_{j\ell} = \Pr(Z = \ell \mid \hat Z = j) =
\frac{\Pi_{j\ell}\pi_\ell}{\sum_m \Pi_{jm}\pi_m}.
```
An audit $`V`$ of $`n_V`$ units records $`(Z_i, \hat Z_i)`$ with design
weights $`d_i`$ (inverse inclusion probabilities; constant for a simple
random sample). With the weights normalised to the audit size,
$`\tilde d_i = d_i\, n_V / \sum_V d_k`$, the weighted counts are
``` math
C_{j\ell} = \sum_{i \in V} \tilde d_i\, 1(\hat Z_i = j, Z_i = \ell), \qquad
n_\ell = \sum_j C_{j\ell}.
```

## The column-proportion estimator and why it fails when sparse

The default (`estimator = "mle"`) is
``` math
\hat\Pi_{j\ell} = C_{j\ell} / n_\ell,
\qquad \operatorname{Var}(\hat\Pi_{j\ell}) \approx
\Pi_{j\ell}(1 - \Pi_{j\ell}) / n_\ell ,
```
the maximum-likelihood (Hajek) estimator. With small $`n_\ell`$:

- cells with true probability $`0.01`$–$`0.05`$ are often observed as
  zero;
- $`\hat\Pi`$ can be ill-conditioned, and every corrected estimator
  depends on it through an inverse or a ratio: `"cs_akn"` inverts
  $`Q = [p_1 - p_0, \dots, p_{K-1} - p_0]`$ (the rows $`j \ge 1`$ of
  $`\Pi`$ minus its first column); `"sub"`, `"ec"` and `"il"` use $`W`$,
  which is undefined for an empty proxy row; and $`\hat\pi`$ obtained
  from the main study solves $`\hat\Pi\pi = \hat p`$.

[`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
reports the smallest singular value $`\sigma_{\min}`$ and the condition
number $`\kappa(\hat\Pi) = \sigma_{\max}/\sigma_{\min}`$, the number of
audited units per true class, empty cells, and $`\kappa(Q)`$ for
$`K > 2`$ or $`|1 - p_{01} - p_{10}|`$ for $`K = 2`$. The thresholds are
`control_mc(kappa_max, sigma_min, min_class_n)`; `on_ill` decides
between a warning, an error, silence, or `"regularize"`, which
re-estimates with the shrinkage estimator below.

## Empirical-Bayes shrinkage

`estimator = "eb"` gives each column of $`\Pi`$ a Dirichlet prior
centred on a target $`T`$ (a column-stochastic matrix) with
concentration $`c`$,
$`\Pi_{\cdot\ell} \sim \operatorname{Dirichlet}(c\, T_{\cdot\ell})`$,
and uses the posterior mean
``` math
\hat\Pi^{EB}_{j\ell} = \frac{C_{j\ell} + c\, T_{j\ell}}{n_\ell + c}
= \lambda_\ell\, \hat\Pi_{j\ell} + (1 - \lambda_\ell)\, T_{j\ell},
\qquad \lambda_\ell = \frac{n_\ell}{n_\ell + c}.
```
Rarely audited classes ($`n_\ell`$ small) borrow more from the target;
no cell is zero when $`T`$ has no zeros.

### Targets

`target = "pooled"` uses one accuracy for all classes:
``` math
T_{\ell\ell} = a = \frac{\sum_\ell C_{\ell\ell}}{\sum_{j\ell} C_{j\ell}},
\qquad T_{j\ell} = \frac{1 - a}{K - 1}\ (j \ne \ell).
```

`target = "groups"` (with `groups = g`, a group for each category, e.g.
ISCO major groups) separates confusion within and between groups:
``` math
T_{\ell\ell} = a, \qquad
T_{j\ell} = \frac{r_{\text{same}}}{|\{j' \ne \ell: g_{j'} = g_\ell\}|}\
\text{if } g_j = g_\ell, \qquad
T_{j\ell} = \frac{r_{\text{other}}}{|\{j': g_{j'} \ne g_\ell\}|}\
\text{otherwise},
```
with $`r_{\text{same}}`$ and $`r_{\text{other}}`$ the pooled shares of
within- and between-group errors, and each column renormalised.

`target = "loglinear"` fits a Poisson quasi-independence model to the
table,
``` math
\log E(C_{j\ell}) = a_j + b_\ell + \delta\, 1(j = \ell)
\;[+\ \tau\, 1(j \ne \ell, g_j = g_\ell)],
```
and normalises the fitted values by column. `target = "matrix"` takes a
user matrix (`target_matrix`), e.g. a published confusion matrix of the
classifier.

A target close to singular would make $`\hat\Pi`$ unidentifiable when
the shrinkage is strong (the uniform matrix is rank one), so targets
with $`\kappa(T) >`$`kappa_max` are refused.

### Concentration

With `concentration = "ml"`, $`c`$ maximises the Dirichlet-multinomial
marginal likelihood of the counts given $`T`$,
``` math
\ell(c) = \sum_{\ell} \Big[ \log\Gamma(c) - \log\Gamma(n_\ell + c)
+ \sum_j \big\{ \log\Gamma(C_{j\ell} + c T_{j\ell}) - \log\Gamma(c T_{j\ell}) \big\}
\Big],
```
over $`c \in [10^{-3}, 10^{6}]`$. When the target fits the data exactly
the maximum is at the upper end (full pooling); when the classes differ
a lot from the target, $`c`$ is small and $`\hat\Pi^{EB}`$ is close to
the column proportions. A fixed number can be given instead.

`estimator = "dirichlet"` adds `alpha` to every cell, i.e. $`T`$ uniform
and $`c = K\alpha`$; since the uniform matrix is singular it warns, and
it is meant only for small `alpha`.

### Inference after shrinkage

For fixed $`c`$ and $`T`$,
``` math
\hat\Pi^{EB}_{j\ell} - \hat\Pi_{j\ell} =
\frac{c\,(T_{j\ell} - \hat\Pi_{j\ell})}{n_\ell + c} = O_p(n_\ell^{-1}),
```
so the first-order (influence-function) behaviour of $`\hat\Pi^{EB}`$ is
that of the column proportions.
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
uses the estimating function
``` math
\sum_{i \in V} \tilde d_i\, 1(Z_i = \ell)\{1(\hat Z_i = j) - \Pi_{j\ell}\}
+ c\,(T_{j\ell} - \Pi_{j\ell}) = 0, \qquad j \ge 1,
```
which is solved exactly by $`\hat\Pi^{EB}`$. In the stacked sandwich
$`A^{-1} B A^{-\top}`$ the penalty $`c(T - \Pi)`$ enters the derivative
$`A`$ but not the meat $`B`$ (it is not random). That is the whole
covariance only when $`c`$ and $`T`$ are given (`concentration =`,
`target = "matrix"`). When they are estimated from the audit (the
default), $`c\,T`$ is as random as the counts: with a pooled target and
a large $`\hat c`$ the estimate *is* the target, and its error is that
of the pooled accuracy, not zero.
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
therefore applies the delta method to the whole map from the table of
counts to $`\hat\Pi^{EB}`$, target and concentration included (the
concentration is held fixed where the search stops at a bound, where the
estimator is not differentiable), and the regression methods inherit it
through the stacked sandwich. One case needs a convention: with a
*given* target matrix and $`\hat c`$ at its upper bound the estimate is
the target and nothing in it varies with the audit, so the delta method
would report standard errors of zero, as if $`\Pi`$ were known. The
audit only failed to tell $`\Pi`$ from the target, so the covariance
reported is that of the unshrunk estimate (the audit’s own precision).
This is conservative when the target holds and keeps the intervals
honest when it is slightly off. The intervals are still centred on a
shrunken estimate: where the truth is far from the target they
undercover because of the bias, not the variance. The induced likelihood
(`"il"`), which estimates $`\Pi`$ jointly with the regression, maximises
the penalised likelihood
``` math
\sum_i \log \sum_\ell \Pi_{\hat z_i \ell}\,\pi_\ell\, f(y_i \mid \ell, x_i)
\;+\; \sum_{j\ell} c\, T_{j\ell} \log \Pi_{j\ell},
```
the posterior mode under the same prior; its M-step for $`\Pi`$ adds
$`c\,T`$ to the expected counts. When $`c`$ and $`T`$ are estimated from
the audit (`estimator = "eb"`), each audited unit also contributes the
derivative of the penalty $`c(T - \Pi)`$ with respect to the table of
counts to the meat of its sandwich. These rows sum to zero, so the
estimate is unchanged, and they carry the sampling variation of the
target and the concentration into the standard errors (without them the
standard errors of $`\Pi`$ go to zero as $`\hat c`$ grows). With a given
target matrix and $`\hat c`$ at its upper bound the prior’s curvature is
left out of the covariance, the same convention as above. A
`"dirichlet"` prior is fixed and needs neither.

## Variance options

Let $`\theta = (\psi, \eta)`$ stack the regression parameters $`\psi`$
and the misclassification parameters $`\eta`$ (free entries of $`\Pi`$
and the prevalence or prevalence-model coefficients).

- `variance = "delta"` (default):
  $`\widehat{\operatorname{Var}}(\hat\theta)
  = A^{-1} B A^{-\top}`$ with
  $`A = \sum_u \partial g_u / \partial\theta^\top`$ and
  $`B = \sum_u g_u g_u^\top`$ over units $`u`$ (regression rows, with
  internal audit rows merged into their unit; external audit units
  separately and stratum-centred when stratified).
- `variance = "conditional"`: $`\eta`$ treated as known; only the
  $`\psi`$ block of $`A`$ and $`B`$.
- `variance = "bootstrap"`: the regression rows are resampled with
  replacement – an internal audit’s units travel with their rows, which
  corresponds to Poisson sampling of the audit within the main study –
  and an external audit is resampled within its strata; $`\eta`$ and
  $`\psi`$ are re-estimated with the same settings and
  $`\widehat{\operatorname{Var}}(\hat\psi) = \operatorname{Var}_b(\hat\psi^{(b)})`$
  over `B` replicates.
- `variance = "posterior"` (external audits, constant prevalence): draw
  $`\Pi^{(b)}_{\cdot\ell} \sim \operatorname{Dirichlet}(C_{\cdot\ell} + c\,
  T_{\cdot\ell})`$ (Jeffreys $`\tfrac12`$ per cell without shrinkage,
  and for a given target matrix with $`\hat c`$ at its upper bound) and
  $`\pi^{(b)}`$ from its Dirichlet posterior (or by EM from the main
  study’s proxy shares, themselves drawn from their Dirichlet posterior;
  for a weighted audit with `estimator = "ht"` as the weighted totals
  over the frame size $`N`$), refit with $`(\Pi^{(b)}, \pi^{(b)})`$
  treated as known, and combine (Rubin, 1987)
  ``` math
  \widehat{\operatorname{Var}}(\hat\psi) = \bar V + \Big(1 + \frac1B\Big)
  \operatorname{Var}_b(\hat\psi^{(b)}), \qquad
  \bar V = \frac1B \sum_b V_b^{\text{cond}} .
  ```
  `"il"` (which estimates $`\Pi`$ itself) and `"bca"`/`"bcm"` (whose
  conditional covariances understate the fixed-misclassification
  variance) keep the delta-method covariance. For an audit with unequal
  design weights or strata, the Dirichlet draw is replaced by its
  weighted form: a Dirichlet draw is a set of Gamma draws divided by
  their sum, and each audited unit’s $`\operatorname{Exp}(1)`$ share of
  them is multiplied by its design weight (scaled to mean 1 within each
  stratum), so that the spread of the draws follows the design.

The bootstrap and the posterior are useful when $`n_\ell`$ is so small
that the first-order approximation is doubtful; `seed` makes them
reproducible without changing the global random-number state.

## Example: six occupations and an audit of 150

Six occupations in two groups (white- and blue-collar); the classifier
is more accurate for some occupations than for others and confuses
occupations within a group three times as often as across groups.

``` r

K <- 6
occ <- c("clerk", "sales", "service", "craft", "operator", "elementary")
groups <- c(1, 1, 1, 2, 2, 2)
accuracy <- c(0.90, 0.82, 0.75, 0.85, 0.70, 0.88)
Pi_true <- matrix(0, K, K, dimnames = list(z_hat = occ, z = occ))
for (l in seq_len(K)) {
  w <- ifelse(groups == groups[l], 3, 1)
  w[l] <- 0
  Pi_true[, l] <- (1 - accuracy[l]) * w / sum(w)
  Pi_true[l, l] <- accuracy[l]
}
gamma_true <- c(0, 0.5, -0.3, 0.2, 0.4, -0.5)

n <- 4000
z <- sample.int(K, n, TRUE, c(0.3, 0.2, 0.15, 0.15, 0.1, 0.1)) - 1L
df <- data.frame(
  x1 = rnorm(n),
  occ = factor(occ[vapply(z, function(k)
    sample.int(K, 1, prob = Pi_true[, k + 1]), 0L)], levels = occ))
df$y <- rpois(n, exp(gamma_true[z + 1] - 0.3 + 0.5 * df$x1))
idx <- sample(n, 150)
val <- validation_sample(occ[z[idx] + 1], index = idx)
```

The column proportions:

``` r

est_mle <- estimate_mc(val, z_hat = df$occ,
                       control = control_mc(on_ill = "none"))
d_mle <- diagnose_mc(est_mle)
d_mle
#> Misclassification diagnostics
#>   smallest singular value of Pi: 0.6496
#>   condition number of Pi:        1.578
#>   kappa(Q): 1.504
#>   validation units per true category: clerk=42, sales=26, service=24, craft=16, operator=20, elementary=22 
#>   empty cells of Pi: 14 
#>   No problems detected.
```

14 of the 30 off-diagonal cells are empty and the rarest occupation has
16 audited units. The diagnostics report this; whether they flag a
problem depends on the conditioning of the whole matrix (`sigma_min`,
`kappa_max`) and on `min_class_n`. The empirical-Bayes estimates with
the pooled and the group targets:

``` r

est_eb <- estimate_mc(val, z_hat = df$occ,
                      control = control_mc(estimator = "eb", on_ill = "none"))
est_gr <- estimate_mc(val, z_hat = df$occ,
                      control = control_mc(estimator = "eb", target = "groups",
                                           groups = groups, on_ill = "none"))
c(pooled = est_eb$shrinkage$c, groups = est_gr$shrinkage$c)
#>    pooled    groups 
#>  88.34235 477.50200
round(est_gr$Pi, 3)
#>             z
#> z_hat        clerk sales service craft operator elementary
#>   clerk      0.853 0.049   0.054 0.017    0.019      0.017
#>   sales      0.048 0.847   0.048 0.019    0.017      0.017
#>   service    0.048 0.047   0.844 0.017    0.017      0.017
#>   craft      0.018 0.017   0.019 0.846    0.048      0.052
#>   operator   0.016 0.019   0.019 0.050    0.849      0.056
#>   elementary 0.016 0.021   0.017 0.050    0.050      0.841
err <- function(e) max(abs(unname(e$Pi) - unname(Pi_true)))
c(mle = err(est_mle), eb_pooled = err(est_eb), eb_groups = err(est_gr))
#>       mle eb_pooled eb_groups 
#> 0.2000000 0.1565120 0.1488107
```

The regression with each estimator, using the column proportions and the
group-target shrinkage:

``` r

methods <- c("sub", "ec", "il", "cs_akn")
fit_mle <- suppressWarnings(
  mcglm(y ~ mc(occ) + x1, data = df, method = methods, validation = val,
        mc_control = control_mc(on_ill = "none")))
fit_eb <- mcglm(y ~ mc(occ) + x1, data = df, method = methods,
                validation = val,
                mc_control = control_mc(estimator = "eb", target = "groups",
                                        groups = groups, on_ill = "none"))
effects <- function(fit) sapply(methods, function(m) coef(fit, method = m)[1:5])
round(cbind(true = gamma_true[-1], mle = effects(fit_mle),
            eb = effects(fit_eb)), 2)
#>                  true   sub    ec    il cs_akn   sub    ec    il cs_akn
#> gamma_sales       0.5  0.37  0.37  0.37   0.36  0.41  0.40  0.40   0.40
#> gamma_service    -0.3 -0.23 -0.23 -0.23  -0.24 -0.31 -0.29 -0.30  -0.34
#> gamma_craft       0.2  0.23  0.23  0.21   0.18  0.14  0.15  0.14   0.14
#> gamma_operator    0.4  0.54  0.53  0.52   0.74  0.45  0.46  0.50   0.50
#> gamma_elementary -0.5 -0.63 -0.61 -0.61  -0.73 -0.49 -0.52 -0.57  -0.54
```

A single audit says little about which estimator is more accurate; the
next section repeats the experiment.

Standard errors of the effect of `sales` under the different variance
options. The bootstrap is shown for `"sub"` only, with a small `B`, to
keep this vignette fast; it works the same way for every method but
refits `"il"` slowly.

``` r

ctrl <- function(...) control_mc(estimator = "eb", target = "groups",
                                 groups = groups, on_ill = "none", ...)
fit_cond <- mcglm(y ~ mc(occ) + x1, data = df, method = c("sub", "il"),
                  validation = val, mc_control = ctrl(variance = "conditional"))
fit_boot <- mcglm(y ~ mc(occ) + x1, data = df, method = "sub",
                  validation = val,
                  mc_control = ctrl(variance = "bootstrap", B = 50, seed = 1))
se_sales <- function(fit, m) fit$se[[m]][["gamma_sales"]]
se <- rbind(delta       = c(sub = se_sales(fit_eb, "sub"), il = se_sales(fit_eb, "il")),
            conditional = c(se_sales(fit_cond, "sub"), se_sales(fit_cond, "il")),
            bootstrap   = c(se_sales(fit_boot, "sub"), NA))
round(se, 3)
#>               sub    il
#> delta       0.059 0.055
#> conditional 0.053 0.052
#> bootstrap   0.056    NA
```

Here the three standard errors of `"sub"` are close (delta 0.059,
conditional 0.053, bootstrap 0.056): with a concentration of 478 the
shrunk $`\hat\Pi`$ draws most of its information from the group
structure, so its estimation adds little variance. The delta method
treats $`c`$ and $`T`$ as fixed; the bootstrap re-estimates them in
every replicate and is the check when the audit is this small.

## Repeated samples

The design above was repeated 100 times (new data and a new audit of 150
each time), fitting every estimator with the column proportions and with
both shrinkage targets. The code is shown but not run when the vignette
is built (it takes a few minutes):

``` r

one_run <- function(r) {
  set.seed(5000 + r)
  z <- sample.int(K, n, TRUE, c(0.3, 0.2, 0.15, 0.15, 0.1, 0.1)) - 1L
  z_hat <- vapply(z, function(k) sample.int(K, 1, prob = Pi_true[, k + 1]),
                  0L) - 1L
  x1 <- rnorm(n)
  y <- rpois(n, exp(gamma_true[z + 1] - 0.3 + 0.5 * x1))
  idx <- sample(n, 150)
  val <- validation_sample(z[idx], index = idx)
  controls <- list(
    mle = control_mc(on_ill = "none"),
    eb_pooled = control_mc(estimator = "eb", on_ill = "none"),
    eb_groups = control_mc(estimator = "eb", target = "groups",
                           groups = groups, on_ill = "none"))
  lapply(controls, function(ct) {
    fit <- suppressWarnings(mcglm(y, z_hat = z_hat, x = cbind(1, x1),
                                  method = methods, validation = val,
                                  mc_control = ct))
    c(Pi_error = max(abs(unname(fit$mc_estimate$Pi) - unname(Pi_true))),
      sapply(methods, function(m)
        sum((coef(fit, method = m)[1:5] - gamma_true[-1])^2)))
  })
}
runs <- lapply(1:100, one_run)
```

Results (SSE: sum of squared errors of the five occupation effects;
“failures”: share of runs with SSE above 1, i.e. an estimate off by more
than about 0.45 on average):

|  | column proportions | EB, pooled target | EB, groups target |
|----|----|----|----|
| mean of $`\max_{j\ell}\lvert\hat\Pi_{j\ell} - \Pi_{j\ell}\rvert`$ | 0.160 | 0.119 | 0.126 |
| median SSE, `"sub"` | 0.053 | 0.037 | 0.037 |
| median SSE, `"ec"` | 0.042 | 0.031 | 0.030 |
| median SSE, `"il"` | 0.034 | 0.028 | 0.026 |
| median SSE, `"cs_akn"` | 0.075 | 0.035 | 0.033 |
| failures, `"sub"` | 2% | 1% | 1% |
| failures, `"ec"` | 1% | 0% | 0% |
| failures, `"il"` | 0% | 0% | 0% |
| failures, `"cs_akn"` | 12% | 0% | 0% |

Shrinkage reduces the error of $`\hat\Pi`$ and of every estimator. The
gain is largest for `"cs_akn"`, which inverts $`Q`$: with the column
proportions one audit in eight gave an unusable estimate, with shrinkage
none did. The induced likelihood is the most accurate in all three
columns, and the group target, which matches how the classifier errs
here, is slightly better than the pooled one.

## When shrinkage is not enough: merging categories

Shrinkage repairs noise – few units per class, empty cells. It cannot
repair a classifier that does not separate two categories: if
$`\Pi_{\cdot a} \approx \Pi_{\cdot b}`$, the matrix is close to singular
whatever the audit size, and the effects of $`a`$ and $`b`$ are not
identified from the proxy. Merging $`a`$ and $`b`$ into one category
$`c`$, in the proxy and in the true category, collapses the matrix
exactly:
``` math
\Pi'_{c\ell} = \Pi_{a\ell} + \Pi_{b\ell}, \qquad
\Pi'_{\cdot c} = \frac{\pi_a \Pi'_{\cdot a} + \pi_b \Pi'_{\cdot b}}
{\pi_a + \pi_b}, \qquad \pi'_c = \pi_a + \pi_b ,
```
so that their mutual confusion becomes correct classification.
[`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
merges greedily: at each step it takes the pair whose merge gives the
largest smallest singular value (`criterion = "sigma_min"`, recommended;
`"kappa"` minimises the condition number instead), until the
[`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
thresholds pass. With `groups`, only categories of the same group are
merged.

It only suggests. A merge replaces $`\gamma_a`$ and $`\gamma_b`$ by one
effect – a prevalence-weighted mixture, interpretable only if the two
categories are similar – assumes the merged categories are misclassified
alike, and choosing it from the same audit is a model choice that the
standard errors of the refit do not reflect.

Four categories, two of which the classifier hardly separates:

``` r

lev4 <- c("a", "b", "c", "d")
Pi4 <- matrix(c(0.90, 0.04, 0.03, 0.03,
                0.04, 0.47, 0.45, 0.04,
                0.04, 0.45, 0.47, 0.04,
                0.03, 0.03, 0.04, 0.90), 4, 4)
n4 <- 3000
z4 <- sample.int(4, n4, TRUE) - 1L
d4 <- data.frame(
  x1 = rnorm(n4),
  occ = factor(lev4[vapply(z4, function(k) sample.int(4, 1, prob = Pi4[, k + 1]),
                           0L)], levels = lev4))
d4$y <- rpois(n4, exp(c(0, 0.5, 0.3, -0.4)[z4 + 1] - 0.3 + 0.5 * d4$x1))
idx4 <- sample(n4, 600)
val4 <- validation_sample(lev4[z4[idx4] + 1], index = idx4)
est4 <- estimate_mc(val4, z_hat = d4$occ, control = control_mc(on_ill = "none"))
est4_eb <- estimate_mc(val4, z_hat = d4$occ,
                       control = control_mc(estimator = "eb", on_ill = "none"))
c(mle = diagnose_mc(est4)$sigma_min, eb = diagnose_mc(est4_eb)$sigma_min)
#>       mle        eb 
#> 0.1212311 0.1468026
```

The estimated smallest singular value is 0.121 with the column
proportions and 0.147 with shrinkage, while that of the true matrix is
0.020: sampling noise makes the two nearly identical columns look
separated, and shrinkage does not help because the problem is the
classifier, not the audit size. This is why
[`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
also tests whether the proxy distributions of a pair of true classes
differ (a likelihood-ratio test of homogeneity of their audit counts)
and merges a pair that does not differ at level `alpha` (default 0.05)
even when the diagnostics pass.

``` r

sm <- suggest_merge(est4)
sm
#> Suggested merges (criterion: sigma_min)
#>  step merged new_label K sigma_min kappa  akn min_class_n confusion_share
#>     0   <NA>      <NA> 4     0.121  8.26 7.48         138              NA
#>     1  b & c       b+c 3     0.854  1.18 1.07         156           0.413
#>  p_homogeneity pass
#>             NA TRUE
#>         0.0852 TRUE
#> 
#> Mapping after the last step:
#>     b     c 
#> "b+c" "b+c" 
#> 
#> Suggestions only: a merge replaces two effects by one and is a data-driven model choice.
#> Apply it with merge_levels() and refit.
d4$occ_merged <- merge_levels(d4$occ, sm)
fit4 <- suppressWarnings(
  mcglm(y ~ mc(occ) + x1, data = d4, method = "cs_akn", validation = val4,
        mc_control = control_mc(on_ill = "none")))
fit4_merged <- mcglm(y ~ mc(occ_merged) + x1, data = d4, method = "cs_akn",
                     validation = merge_levels(val4, sm))
round(cbind(estimate = coef(fit4, method = "cs_akn"),
            se = fit4$se$cs_akn), 3)
#>             estimate    se
#> gamma_b       -0.929 2.336
#> gamma_c        0.647 0.219
#> gamma_d       -0.442 0.074
#> (Intercept)   -0.259 0.100
#> x1             0.598 0.156
round(cbind(estimate = coef(fit4_merged, method = "cs_akn"),
            se = fit4_merged$se$cs_akn), 3)
#>             estimate    se
#> gamma_b+c      0.319 0.051
#> gamma_d       -0.464 0.070
#> (Intercept)   -0.211 0.043
#> x1             0.489 0.017
```

The homogeneity test does not separate `b` and `c` (p = 0.085). Without
the merge the effect of `b` has a standard error of 2.34; after it the
single effect of `b+c` is estimated as 0.32 with a standard error of
0.051 – an effect of the merged category, a mixture of the true effects
of `b` (0.5) and `c` (0.3).

## Which options combine

All designs of
[`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
work with all estimators of $`\Pi`$ and all methods, with these
exceptions (each gives an informative error):

| Option | Internal audit | External audit | Notes |
|----|----|----|----|
| `weights`, `strata` (`"z_hat"` or labels) | yes | yes (`N_strata` for strata without weights) | internal design weights cannot be combined with main-study frequency weights |
| `estimator = "ht"` | yes | yes (`N` needed) | affects only the prevalence from the audit; $`\Pi`$ and a prevalence model are unaffected |
| `control_mc(estimator = "eb" / "dirichlet")` | yes | yes | all targets |
| `prevalence = "validation"` | yes | yes | assumes the audit’s prevalence is the main study’s for external audits |
| `prevalence = "em"` | yes | yes | needs the main study’s proxies (always available in [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)) |
| `prevalence = "inverse"` | yes | yes | not with `"il"` or a prevalence model |
| `prevalence_formula = ~ ...` | yes | yes (`validation_sample(data = )` for `prevalence = "validation"`) | not with `"onestep"` |
| `misclass_formula = ~ ...` | yes | yes (`validation_sample(data = )`) | `estimator = "mle"`; $`K > 2`$: slopes shared by the errors of a category (`misclass_slopes = "shared"`, the default) need fewer audited errors than `"separate"`; errors the audit never shows are fixed at probability 0 (with a warning), not shrunk; `misclass_prior = 1` keeps cells with no errors or no audited units finite; not with `"onestep"`, `variance = "posterior"` |
| `variance = "delta"` / `"conditional"` | yes | yes |  |
| `variance = "bootstrap"` | yes | yes | needs the [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md) itself (not an [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md) object) and no supplied probabilities |
| `variance = "posterior"` | no | yes | constant prevalence only; `"il"`, `"bca"`, `"bcm"` keep the delta method |
| `on_ill = "regularize"` | yes | yes |  |
| [`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md), [`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md) | yes | yes | [`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md) recodes the data’s proxy and the audit; an audit stratified on the proxy keeps its unmerged strata and their sizes (an internal one needs `z_hat =` the unmerged proxies) |

These combinations are exercised by the package tests.

## References

Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
Wiley. <doi:10.1002/9780470316696>.

Saerens, M., Latinne, P. and Decaestecker, C. (2002). Adjusting the
outputs of a classifier to new a priori probabilities: a simple
procedure. *Neural Computation*, 14(1), 21–41.
<doi:10.1162/089976602753284446>.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002. <doi:10.1515/ijb-2017-0002>.
