# Prevalence intervals from the unconstrained per-cell root

Prevalence intervals from the unconstrained per-cell root

## Usage

``` r
.mc_ci_prev_unconstrained(object, cells, level)
```

## Arguments

- object:

  An `"mc_estimate"` object with `prevalence = "em"` or `"inverse"`.

- cells:

  Output of `.mc_ci_cells`.

- level:

  Confidence level.

## Value

List with `ci` (K x cells rows, cell-major) and `estimate` (the
constrained estimates).
