# Rows of a formula fit with a missing proxy or covariate

Rows of a formula fit with a missing proxy or covariate

## Usage

``` r
.mcglm_formula_missing(formula, data)
```

## Arguments

- formula, data:

  The model formula and its data.

## Value

`NULL` when the formula cannot be read here (the parser then reports
why), otherwise a list of two logical vectors: `z` (the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
is missing) and `x` (a variable of the other terms is missing).
