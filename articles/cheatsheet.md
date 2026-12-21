# Cheat sheet: how the mcglm() estimators differ

This page puts the corrected estimators of
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
side by side: the idea behind each, its estimating function, what it
needs and what it costs. It uses the notation of
[`vignette("mcglm", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/mcglm.md),
which also gives the inference, the options and worked examples;
estimated misclassification probabilities are covered in
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md).

## One starting point

$`Y_i`$ is the response, $`x_i`$ the cleanly observed covariates,
$`Z_i \in \{0, \dots, K-1\}`$ the latent category and $`\hat Z_i`$ its
proxy; $`\psi = (\gamma^\top, \alpha^\top)^\top`$ with $`\gamma_0 = 0`$,
and
$`\mathbb{E}[Y_i \mid Z_i = \ell, x_i] = \mu(\gamma_\ell + \alpha^\top x_i)`$.
Misclassification is described by
$`\Pi_{j\ell} = \Pr(\hat Z = j \mid Z = \ell)`$ (for $`K = 2`$:
$`p_{01} = \Pr(\hat Z = 1 \mid Z = 0)`$ and
$`p_{10} = \Pr(\hat Z = 0 \mid Z = 1)`$), the prevalence
$`\pi_\ell = \Pr(Z = \ell)`$ and the predictive probabilities
$`W_{j\ell} = \Pr(Z = \ell \mid \hat Z = j)`$.

Write $`S_{i\ell}(\psi)`$ for the complete-data score of unit $`i`$ with
its category set to $`\ell`$,
``` math
S_{i\ell}(\psi) = \xi_i(\ell)\,\{Y_i - \mu(\gamma_\ell + \alpha^\top x_i)\},
```
where $`\xi_i(\ell)`$ is the regressor vector with $`Z_i = \ell`$. If
$`Z_i`$ were observed we would solve $`\sum_i S_{iZ_i}(\psi) = 0`$. The
naive estimator uses the proxy instead,
``` math
\hat U_n(\psi) = \frac{1}{n}\sum_{i=1}^n u_i(\psi), \qquad
u_i(\psi) = S_{i\hat Z_i}(\psi) = \hat\xi_i\,\{Y_i - \mu(\psi^\top \hat\xi_i)\}.
```
At the true parameter $`\mathbb{E}[u_i(\psi_0)] \neq 0`$, so the naive
estimator is inconsistent. Every corrected estimator replaces $`u_i`$ by
a function with mean zero at $`\psi_0`$. **They differ in what they
condition on**, and therefore in what they must know:

| Method | Replaces $`u_i(\psi)`$ by | Conditions on |
|----|----|----|
| `cs` | $`u_i - \mathbb{E}[u_i \mid x_i]`$ | $`x_i`$ |
| `sub` | $`u_i - \mathbb{E}[u_i \mid \hat Z_i, x_i]`$ | $`(\hat Z_i, x_i)`$ |
| `ec`, `il` | $`\mathbb{E}[S_{iZ_i} \mid Y_i, \hat Z_i, x_i]`$ | $`(Y_i, \hat Z_i, x_i)`$ |
| `cs_akn` | a surrogate with $`\mathbb{E}[\,\cdot \mid Y_i, Z_i, x_i] = S_{iZ_i}`$ | the true $`Z_i`$ (no model for $`Z`$) |
| `bca`, `bcm` | (no new equation: the naive estimate minus an estimate of its bias) | $`x_i`$, as `cs` |

The first three rows are *structural*: the conditional expectations
involve the distribution of $`Z`$, so they need the prevalence $`\pi`$
(or a model for $`\Pr(Z \mid x)`$). `cs_akn` is *functional*: it needs
only $`\Pi`$.

## Subtraction correction: `method = "sub"` (the default)

**Idea.** Given everything observed about the misclassified covariate,
$`(\hat Z_i, x_i)`$, the naive score has a nonzero conditional mean.
Subtract it (Yi, Yan, Liao and Spiegelman, 2019, Section 3.2).

**Estimating function.**
``` math
u_i^{\mathrm{sub}}(\psi) = u_i(\psi) - \mathbb{E}_\psi[u_i(\psi) \mid \hat Z_i, x_i]
= \hat\xi_i\,\{Y_i - \nu_i(\psi)\}, \qquad
\nu_i(\psi) = \sum_{\ell} W_{\hat Z_i \ell}\,\mu(\gamma_\ell + \alpha^\top x_i),
```
so $`Y_i`$ is compared with its mean averaged over the categories
$`Z_i`$ could have, given the proxy.

**Needs.** $`\Pi`$ and $`\pi`$ (through $`W`$). With a
covariate-dependent prevalence (for $`K = 2`$, `pi_z` with one value per
observation; or a prevalence model fitted to an audit) the weights
become unit-specific,
$`\Pr(Z_i = \ell \mid \hat Z_i, x_i) \propto \Pi_{\hat Z_i \ell}\,\pi_\ell(x_i)`$.

**Trade-offs.** Consistent and asymptotically normal for any $`K`$,
using only the mean model of $`Y`$. Never less efficient than `cs`
(below). Biased when $`Z`$ depends on $`x`$ but $`\pi`$ is taken as
constant.

## Drift-corrected score: `method = "cs"`

**Idea.** The same subtraction as `sub`, but of the conditional mean
given $`x_i`$ only. For binary $`Z`$ that mean, the *drift* of the naive
score, has a closed form, which gives explicit formulas and shows where
the bias of the naive estimator comes from (Warmuz and Beręsewicz,
2026).

**Estimating function.**
``` math
\phi_i(\psi) = u_i(\psi) - m_i(\psi), \qquad
m_i(\psi) = \mathbb{E}_\psi[u_i(\psi) \mid x_i]
= \begin{pmatrix} -c_1\,\delta_i(\psi) \\ -c_2\,\delta_i(\psi)\,x_i \end{pmatrix},
```
with
$`\delta_i(\psi) = \mu(\gamma + \alpha^\top x_i) - \mu(\alpha^\top x_i)`$,
``` math
c_1 = p_{01}(1 - \pi) = \Pr(Z = 0, \hat Z = 1), \qquad
c_2 = p_{01}(1 - \pi) - p_{10}\pi = \Pr(Z = 0, \hat Z = 1) - \Pr(Z = 1, \hat Z = 0).
```
The equation for $`\gamma`$ is biased by false positives; the equations
for $`\alpha`$ by the imbalance between false positives and false
negatives, and not at all when the proxy has the right prevalence,
$`\Pr(\hat Z = 1) = \Pr(Z = 1)`$, so that $`c_2 = 0`$. For $`K \ge 3`$
the drift is built from $`(\Pi, \pi)`$ in the same way. The derivation
needs only nondifferential misclassification given $`x_i`$, so it also
holds with covariate-dependent probabilities,
$`c_1(x_i) = p_{01}(x_i)\{1 - \rho(x_i)\}`$ and
$`c_2(x_i) = c_1(x_i) - p_{10}(x_i)\rho(x_i)`$ with
$`\rho(x_i) = \Pr(Z_i = 1 \mid x_i)`$; for $`K = 2`$ pass `p01`, `p10`
and `pi_z` with one value per observation.

**Needs.** $`\Pi`$ and $`\pi`$, constant or per observation.

**Trade-offs.** Consistent and asymptotically normal. The estimating
functions of `sub` and `cs` differ by
$`\mathbb{E}[u_i \mid \hat Z_i, x_i] - \mathbb{E}[u_i \mid x_i]`$, which
has mean zero given $`x_i`$: both have the same Jacobian and `cs` has
the larger middle matrix, so its variance is at least that of `sub`. The
difference is usually small; in exchange `cs` has an explicit drift.
Biased when $`Z`$ depends on $`x`$ but $`\pi`$ is taken as constant.

## Corrected score: `method = "cs_akn"`

**Idea.** Do not model $`Z`$ at all. From $`\hat Z_i`$ build a function
whose expectation given the *true* $`Z_i`$ is exactly the complete-data
score, whatever the distribution of $`Z`$ (Akazawa, Kinukawa and
Nakamura, 1998; Yi et al., 2019, eq. 17).

**Estimating function, $`K = 2`$.**
``` math
u_i^{\mathrm{akn}}(\psi) = \frac{(1 - p_{10})\,S_{i0}(\psi) - p_{01}\,S_{i1}(\psi)
+ \hat Z_i\,\{S_{i1}(\psi) - S_{i0}(\psi)\}}{1 - p_{01} - p_{10}},
\qquad \mathbb{E}[u_i^{\mathrm{akn}}(\psi) \mid Y_i, Z_i, x_i] = S_{iZ_i}(\psi).
```
Equivalently, $`\hat Z_i`$ is replaced by the unbiased surrogate
$`z_i^* = (\hat Z_i - p_{01}) / (1 - p_{01} - p_{10})`$, with
$`\mathbb{E}[z_i^* \mid Z_i] = Z_i`$, and
$`u_i^{\mathrm{akn}} = S_{i0} + z_i^*\,(S_{i1} - S_{i0})`$.

**Any $`K`$.** With $`e_j`$ the indicator of $`\hat Z_i = j`$ among the
categories $`1, \dots, K-1`$ ($`e_0 = 0`$), $`p_\ell`$ the column
$`\ell`$ of $`\Pi`$ without its first row and
$`Q = [p_1 - p_0, \dots, p_{K-1} - p_0]`$,
``` math
z_i^* = Q^{-1}(e_{\hat Z_i} - p_0), \qquad \mathbb{E}[z_i^* \mid Z_i = \ell] = e_\ell,
\qquad u_i^{\mathrm{akn}} = S_{i0} + \sum_{\ell \ge 1} z_{i\ell}^*\,(S_{i\ell} - S_{i0}).
```

**Needs.** $`\Pi`$ only: neither $`\pi`$ nor a model for
$`\Pr(Z \mid x)`$.

**Trade-offs.** Consistent when $`Z`$ depends on $`x`$, where `cs`,
`sub`, `ec` and `il` with a constant prevalence are biased. The price is
a larger variance, from dividing by $`1 - p_{01} - p_{10}`$ (inverting
$`Q`$), and instability when the classifier is weak;
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
flags this through `control_mc(sigma_min, kappa_max)`. The error rates
may vary with $`x`$: with per-observation `p01` and `p10` ($`K = 2`$)
the surrogate is
$`\{\hat Z_i - p_{01}(x_i)\} / \{1 - p_{01}(x_i) - p_{10}(x_i)\}`$ (Yi
et al., 2019, eq. 17), and with `misclass_formula` it uses $`Q(x_i)`$
row by row; a row where this is near singular stops the fit. With
constant rates that in fact vary with $`x`$ it is biased.

## Expectation correction and induced likelihood: `method = "ec"`, `"il"`

**Idea.** Use the response as well. Replace the unknown complete-data
score by its expectation given everything observed,
$`(Y_i, \hat Z_i, x_i)`$: the posterior of $`Z_i`$ now also uses $`Y_i`$
(Yi et al., 2019, Sections 3.1 and 3.3).

**Estimating function.**
``` math
u_i^{\mathrm{ec}}(\psi) = \mathbb{E}_\psi[S_{iZ_i}(\psi) \mid Y_i, \hat Z_i, x_i]
= \sum_\ell \omega_{i\ell}(\psi)\,S_{i\ell}(\psi), \qquad
\omega_{i\ell}(\psi) \propto W_{\hat Z_i \ell}\,f(Y_i \mid \ell, x_i; \psi),
```
the score of the induced likelihood
$`\prod_i \sum_\ell W_{\hat Z_i \ell}\, f(Y_i \mid \ell, x_i; \psi)`$,
which `il` maximises.

**Needs.** $`\Pi`$, $`\pi`$ and the response distribution
$`f(Y \mid Z, x)`$: Poisson counts, 0/1 Bernoulli, or normal with an
estimated $`\sigma`$.

**Trade-offs.** With known probabilities `ec`, `il` and `onestep` with
`fix_omega = TRUE` coincide, and they are the efficient estimators when
$`f`$ is correctly specified; they rely on more than the mean model.
With a validation sample they differ: `ec` plugs in the estimated
probabilities, `il` estimates them jointly with $`\psi`$, so the main
study also informs $`\Pi`$.

## Bias corrections: `method = "bca"`, `"bcm"`

**Idea.** Keep the naive estimate and subtract an estimate of its bias,
derived for misclassification probabilities that are small relative to
the sample size (Battaglia, Christensen, Hansen and Sacher, 2025).
``` math
\hat\psi_{\mathrm{bca}} = \hat\psi - \hat I^{-1}\hat m(\hat\psi), \qquad
\hat\psi_{\mathrm{bcm}} = \hat\psi - (\hat I + \hat M)^{-1}\hat m(\hat\psi),
```
with $`\hat\psi`$ the naive estimate, $`\hat m = n^{-1}\sum_i m_i`$ the
average drift of `cs`, $`\hat I`$ the naive information and $`\hat M`$
the Jacobian of $`\hat m`$.

**Needs.** $`\Pi`$ and $`\pi`$, as `cs`.

**Trade-offs.** No equation to solve. `bcm` is one Newton step towards
`cs` (iterated, it solves the `cs` equation); `bca` keeps a first-order
bias when the misclassification is not small.

## One-step mixture likelihood: `method = "onestep"`

Maximises
$`\prod_i \sum_\ell \omega_{\hat Z_i \ell}\, f(Y_i \mid \ell, x_i; \psi)`$.
With `fix_omega = TRUE` (the default when probabilities are supplied)
the weights are $`W_{\hat Z_i \ell}`$ and the estimate is that of `il`;
with `fix_omega = FALSE` (the default without them) they are estimated
from the main study, which needs no $`\Pi`$ but relies entirely on the
response distribution for identification: it is not identified for a 0/1
response, and
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
warns. It requires the RTMB package.

## At a glance

|  | `cs` | `sub` | `ec` / `il` | `cs_akn` | `bca` / `bcm` |
|----|----|----|----|----|----|
| Needs $`\Pi`$ | yes | yes | yes | yes | yes |
| Needs $`\pi`$ or $`\Pr(Z \mid x)`$ | yes | yes | yes | **no** | yes |
| Uses the response distribution | no | no | **yes** | no | no |
| $`Z`$ depends on $`x`$ | per-observation $`\pi`$ | per-observation $`\pi`$ or prevalence model | per-observation $`\pi`$ or prevalence model | **consistent** | per-observation $`\pi`$ |
| Variance, known probabilities | $`\ge`$`sub` | $`\le`$`cs` | smallest if $`f`$ is right | larger; unstable for weak classifiers | close to `cs` (`bcm`) |

## Which one?

- **Default:** `sub`. It uses only the mean model and is at least as
  efficient as `cs`.
- **Response distribution trusted:** `ec` or `il` are more efficient,
  but they assume the response distribution within every class (one
  $`\sigma`$ in the Gaussian case) and are inconsistent when it is wrong
  (overdispersed counts, skewed or heteroscedastic errors). When it is
  in doubt, stay with `sub`.
- **$`Z`$ depends on $`x`$:** supply $`\Pr(Z_i = 1 \mid x_i)`$ as a
  per-observation `pi_z` ($`K = 2`$), fit a prevalence model to an audit
  (`prevalence_formula = ~ ...`), or use `cs_akn`, which needs no model
  for $`Z`$ at the cost of a larger variance.
- **The error rates depend on $`x`$:** supply per-observation `p01` and
  `p10` ($`K = 2`$), or fit them to an audit
  (`misclass_formula = ~ ...`, any $`K`$; every method except
  `onestep`). `cs_akn` is not protected here: its surrogate uses the
  error rates. With `misclass_formula` it suits accurate classifiers
  only, since it inverts the misclassification matrix of every row;
  prefer `sub`, `ec` or `il`.
- **Checks.** With an internal audit without design weights,
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  tests whether the true category, or the misclassification within each
  true category, depends on $`x`$, and warns when it does
  (likelihood-ratio tests, $`p < 0.01`$; `fit$covariate_tests`,
  `control_mc(covariate_check = )`).
- **A trusted response distribution:** `ec` or `il`; `il` also uses the
  main study to estimate $`\Pi`$.
- **An explicit formula for the bias:** `cs`, and `bca`/`bcm` when the
  misclassification is small.
- **A weak classifier** ($`1 - p_{01} - p_{10}`$ near zero, or an
  ill-conditioned $`\Pi`$): avoid `cs_akn` and check
  [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md).

All of them are requested in one call and compared with
[`summary()`](https://rdrr.io/r/base/summary.html):

``` r

fit <- mcglm(y ~ mc(z, Pi) + x1, data = d, family = "poisson",
             method = c("naive", "cs", "sub", "ec", "il", "cs_akn"),
             pi_z = 0.4)
summary(fit)
```

## With estimated probabilities

When $`\Pi`$ and $`\pi`$ come from an internal or external validation
sample (`validation =`), every corrected method uses the estimates
(`onestep` only with `fix_omega = TRUE`) and its standard errors include
their sampling uncertainty, through a stacked sandwich over $`\psi`$ and
the misclassification parameters. On the rows of an internal validation
sample `sub`, `ec` and `cs_akn` use the score at the true category or,
when the audit’s design calls for it, a design-weighted correction
(`control_mc(beta_equation = )`), and `il` maximises the joint
likelihood of the main study and the validation sample. Details are in
[`vignette("validation", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/validation.md).

## References

Akazawa, K., Kinukawa, N. and Nakamura, T. (1998). A note on the
corrected score function adjusting for misclassification. *Journal of
the Japan Statistical Society*, 28(1), 115–123.
<doi:10.14490/jjss1995.28.115>.

Battaglia, L., Christensen, T., Hansen, S. and Sacher, S. (2025).
Inference for regression with variables generated by AI or machine
learning. *arXiv preprint* arXiv:2402.15585.
<doi:10.48550/arXiv.2402.15585>.

Warmuz, M. and Beręsewicz, M. (2026). Mass imputation inference for
non-probability samples with misclassified auxiliary variables. Working
paper.

Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
regression analysis with covariate misclassification in main
study/validation study designs. *The International Journal of
Biostatistics*, 15(1), 20170002. <doi:10.1515/ijb-2017-0002>.
