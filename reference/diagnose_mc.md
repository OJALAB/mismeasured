# Diagnose an estimated misclassification matrix

Reports quantities that signal an unreliable correction: the smallest
singular value and condition number of \\\hat\Pi\\, the number of
validation units per true category, empty cells, the conditioning of the
matrix inverted by the AKN corrected score (`method = "cs_akn"`), and
whether the estimated prevalence lies on the boundary.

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
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md).

- kappa_max, sigma_min, min_class_n:

  Thresholds; default to those in the estimate's
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md).

## Value

An object of class `"mc_diagnostics"`; its `problems` element lists the
thresholds that are violated.

## See also

[`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
