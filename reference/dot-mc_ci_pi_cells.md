# Intervals of the cells of a constant misclassification matrix

Replaces the Wald interval of a free cell \\\Pi\_{j\ell}\\ where it is
not usable. A cell estimated at 0 or 1 has a standard error of 0; it
gets the Clopper-Pearson interval at Kish's effective number of audited
units of true class \\\ell\\, \\\[0, 1 - (\alpha/2)^{1/n}\]\\ for a cell
at 0. With `estimator = "dirichlet"` every cell gets the equal-tailed
interval of its Beta posterior, \\\mathrm{Beta}(x + a, n - x + (K -
1)a)\\ with \\a\\ the pseudo-count `alpha`, \\n\\ the effective number
of units of the class and \\x\\ the cell's share of them: the Wald
interval is centred on an estimate that the prior pulls away from 0, and
misses small probabilities.

## Usage

``` r
.mc_ci_pi_cells(object, out, est_pi, se, level)
```

## Arguments

- object:

  An `"mc_estimate"` object with a constant \\\Pi\\.

- out:

  Two-column matrix of Wald limits of the free cells.

- est_pi, se:

  Their estimates and standard errors.

- level:

  Confidence level.

## Value

`out` with the affected rows replaced.
