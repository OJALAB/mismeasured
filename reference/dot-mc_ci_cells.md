# Cell layout of the prevalence of an estimate

Cell layout of the prevalence of an estimate

## Usage

``` r
.mc_ci_cells(object)
```

## Arguments

- object:

  An `"mc_estimate"` object.

## Value

`NULL` for a prevalence model with continuous covariates, otherwise a
list with `main` and `v` (cell indicators of the main-study and
validation rows; `NULL` when not available), `labels` (`NULL` for a
single cell) and `Pc` (K x cells: the estimated prevalence).
