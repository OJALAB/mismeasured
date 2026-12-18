# Range test of the class means implied by the misclassification model

Under constant, non-differential misclassification the proxy-class means
of the outcome satisfy \\E\\Y 1(\hat Z = j)\\ = \sum\_\ell
\Pi\_{j\ell}\pi\_\ell\mu\_\ell\\ with \\\mu\_\ell = E(Y \mid Z =
\ell)\\. The test solves this linear system for \\\tilde\mu\\ (no link,
no covariates) and compares it with the range of the mean of the family:
\\\[0, 1\]\\ for binomial outcomes, \\\[0, \infty)\\ for counts and
positive outcomes. A class mean outside the range by more than two
standard errors means that \\\Pi\\ does not fit this study (it does not
transport, or the errors are differential); one outside by less is a
mean on the boundary within sampling noise. `sub`, `cs` and `cs_akn`
solve the same system in a class-saturated model, so they have no root
when a class mean is outside the range.

## Usage

``` r
.mc_range_test(
  y,
  z_hat,
  K,
  Pi,
  pi,
  family,
  w = NULL,
  est = NULL,
  levels = NULL
)
```

## Arguments

- y, z_hat, w:

  Outcome, 0-based proxy codes and frequency weights.

- K:

  Number of categories.

- Pi, pi:

  Misclassification matrix and prevalence (averages for
  covariate-dependent probabilities).

- family:

  Family of the outcome model.

- est:

  Optional `"mc_estimate"`; its covariance is added to the standard
  errors (through the average \\\Pi\\ and \\\pi\\ with a prevalence or
  misclassification model).

- levels:

  Category labels.

## Value

Data frame with `class`, `mean`, `se` and `status` (`"inside"`,
`"boundary"`, `"outside"`, or `"unidentified"` when
\\\Pi\\\mathrm{diag}(\pi)\\ is singular); attribute `range`.
