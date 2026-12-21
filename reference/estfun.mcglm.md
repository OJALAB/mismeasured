# Extract empirical estimating functions from an `mcglm` fit

Returns the \\n \times p\\ matrix of per-observation estimating
functions evaluated at the coefficients of the chosen `method`. For
`method = "cs"` these are the corrected-score contributions
\\\phi_i(\hat\psi) = \hat\xi_i\\y_i - \mu(\tilde\eta_i)\\ -
m_i(\hat\psi)\\; for `method = "sub"` these are the
subtraction-correction contributions \\\hat\xi_i\\y_i - E\[Y_i \mid \hat
Z_i, x_i\]\\\\; for `"naive"`, `"bca"` and `"bcm"` they are the
proxy-score contributions \\\hat\xi_i\\y_i - \mu(\tilde\eta_i)\\\\ at
the naive estimate, whose sandwich is the asymptotic variance of all
three estimators in the drifting regime, i.e.
[`vcov()`](https://rdrr.io/r/stats/vcov.html) of a fit with
`vcov_corrected = FALSE`. The default variance of `"bca"` and `"bcm"` at
fixed misclassification probabilities (`vcov_corrected = TRUE`) is the
sandwich of a stacked system and is not reproduced by these \\p\\
estimating functions; use [`vcov()`](https://rdrr.io/r/stats/vcov.html)
for it.

## Usage

``` r
# S3 method for class 'mcglm'
estfun(x, method = NULL, ...)
```

## Arguments

- x:

  An `mcglm` object.

- method:

  One of `"naive"`, `"bca"`, `"bcm"`, `"cs"`, `"sub"` and, for fits with
  known misclassification probabilities, `"cs_akn"`, `"ec"`, `"il"` and
  `"onestep"` (fixed mixture weights; not the gaussian family with
  `homoskedastic = FALSE`). Defaults to the method that
  [`coef.mcglm`](https://ojalab.github.io/mismeasured/reference/coef.mcglm.md)
  and
  [`vcov.mcglm`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md)
  use (the last one fitted), so that `sandwich::sandwich(fit)` and
  `coef(fit)` describe the same estimator. When that method has no
  estimating functions in this fit – `"cs_akn"`, `"ec"`, `"il"` or
  `"onestep"` with a `validation` sample, whose equations involve the
  estimated probabilities, and `"onestep"` with free mixture weights –
  the last fitted method that has them is used instead and a message
  names it (an error only when none was fitted); the result then
  describes that method, not the one of `coef(fit)`.

- ...:

  Unused.

## Value

An \\n \times p\\ numeric matrix. With frequency weights the rows are
multiplied by the weights (the sandwich convention for `glm`), in which
case
[`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
treats them as probability weights and differs from
[`vcov()`](https://rdrr.io/r/stats/vcov.html), which treats them as
frequencies. For a grouped binomial response (`weights` = trials)
[`vcov()`](https://rdrr.io/r/stats/vcov.html) also takes a row as one
unit, and the two agree.

## Details

With known misclassification probabilities (no `validation`) the other
corrected methods have estimating functions too: for `"cs_akn"` the
corrected-score contributions built from the unbiased surrogate of the
true category; for `"ec"` and `"il"` the scores of the induced (mixture)
likelihood, \\\sum\_\ell \omega\_{i\ell} S\_{i\ell}\\ with posterior
class weights \\\omega\_{i\ell}\\; and for `"onestep"` with fixed
mixture weights the same likelihood scores at the one-step estimate. For
the gaussian family the scale parameter is profiled out: the columns are
the scores of the regression coefficients minus their projection on the
score of \\\log\sigma\\, and `bread()` is the inverse of the matching
Schur complement, so that the sandwich is the block of the regression
coefficients of the full sandwich. The sandwich of these functions
equals [`vcov()`](https://rdrr.io/r/stats/vcov.html) for `"cs_akn"`,
`"ec"` and `"il"`. For `"onestep"` it is the robust (sandwich)
covariance of the maximum likelihood estimate, whereas
[`vcov()`](https://rdrr.io/r/stats/vcov.html) is the inverse Hessian;
the two agree asymptotically when the model is correct.

With a known misclassification matrix and no `pi_z`,
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
estimates the prevalence from the proxies, and the rows of `"sub"`,
`"cs"`, `"ec"`, `"il"` and `"onestep"` include its effect: \\U_i + D
h_i\\, with \\D\\ the derivative of the mean estimating function in the
prevalence and \\h_i = \Pi^{-1}(e\_{\hat Z_i} - \hat p)\\ the influence
of unit \\i\\ on \\\hat\pi = \Pi^{-1}\hat p\\. Their sandwich then
includes the variance of \\\hat\pi\\, as
[`vcov()`](https://rdrr.io/r/stats/vcov.html) does, and clustered
sandwiches
([`sandwich::vcovCL()`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html))
cluster it too.

Together with
[`bread.mcglm`](https://ojalab.github.io/mismeasured/reference/bread.mcglm.md)
this makes `mcglm` fits work with the sandwich ecosystem (`meat()`,
`lmtest::coeftest(vcov. = )`, bootstrap tools, ...).

## Assembling the sandwich

Prefer `vcov(fit, method = )`: it already *is* the correct sandwich
\\J^{-1} S J^{-\top}/n\\. Do not pass `method` to
[`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
– it forwards extra arguments to the meat but *not* to the bread,
silently mixing estimators – and note that
[`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
assembles `bread %*% meat %*% bread` without a transpose, which is only
valid for a symmetric bread: that of `"naive"`, `"bca"`, `"bcm"`,
`"cs_akn"`, `"ec"`, `"il"` and `"onestep"`; the corrected-score bread
\\(\hat I + \hat M)^{-1}\\ of `"cs"` and the bread of `"sub"` are not
symmetric. To assemble by hand:
`B %*% meat(fit, method = m) %*% t(B) / n` with
`B = bread(fit, method = m)`, which reproduces `vcov(fit, method = m)`
exactly for unweighted fits without `validation` (for `"bca"` and
`"bcm"`: of a fit with `vcov_corrected = FALSE`; for `"onestep"`: the
robust sandwich, not the inverse Hessian of
[`vcov()`](https://rdrr.io/r/stats/vcov.html)). With probabilities
estimated from `validation`, `estfun()` returns the `"naive"`, `"bca"`,
`"bcm"` and `"cs"` scores conditional on the estimates, and is an error
for `"sub"`, `"cs_akn"`, `"ec"`, `"il"` and `"onestep"`, whose
estimating equations then involve the estimated probabilities (and
differ on internal validation rows); use `vcov(fit, method = )` for the
stacked sandwich that includes the uncertainty of the estimated
probabilities.

## See also

[`bread.mcglm`](https://ojalab.github.io/mismeasured/reference/bread.mcglm.md),
[`vcov.mcglm`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md)
