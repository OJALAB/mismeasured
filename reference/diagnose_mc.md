# Diagnose an estimated misclassification matrix

Reports quantities that signal an unreliable correction: the smallest
singular value and condition number of \\\hat\Pi\\, the number of
validation units per true category, empty cells, the conditioning of the
matrix inverted by the AKN corrected score (`method = "cs_akn"`),
whether the estimated prevalence lies on the boundary, and the classes
whose prevalence is fixed at 0 in a cell of a saturated
`prevalence_formula` (or, without one, with `misclass_formula`).

## Usage

``` r
diagnose_mc(
  object,
  kappa_max = object$control$kappa_max,
  sigma_min = object$control$sigma_min,
  min_class_n = object$control$min_class_n
)
```

## Arguments

- object:

  An `"mc_estimate"` from
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md),
  or a fit from
  [`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md).

- kappa_max, sigma_min, min_class_n:

  Thresholds; default to those in the estimate's
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md).

## Value

An object of class `"mc_diagnostics"`; its `problems` element lists the
thresholds that are violated, and for an `mcglm` fit `range` holds the
range test (class, implied mean, standard error and status `"inside"`,
`"boundary"`, `"outside"` or `"unidentified"`).

## Details

For a fit from
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md) it
adds a range test of the class means implied by the misclassification
model (element `range`): the linear system \\E\\Y 1(\hat Z = j)\\ =
\sum\_\ell \Pi\_{j\ell}\pi\_\ell\mu\_\ell\\ solved for the class means
\\\mu\\ without link or covariates, with delta-method standard errors
that include the estimation of \\\Pi\\ and \\\pi\\ and their covariance
with the proxy-class means (an internal audit, or a prevalence estimated
from the main study's proxies). A class mean outside the range of the
outcome (\\\[0, 1\]\\ for binomial outcomes, \\\[0, \infty)\\ for
counts) by more than two standard errors means that \\\Pi\\ does not fit
the study (it does not transport from the audit, or the errors are
differential); one outside by less is a mean on the boundary within
sampling noise. Methods `"sub"`, `"cs"` and `"cs_akn"` have no solution
in either case; `"ec"` returns the boundary solution.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
