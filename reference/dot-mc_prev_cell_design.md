# Saturated prevalence designs as cell indicators

A prevalence formula made of factors whose model matrix has one column
per observed combination of their levels (`~ region`, `~ region * sex`
with every combination observed, or `~ 1`) is saturated: the prevalence
is a free probability vector in each cell. The model matrices are then
replaced by cell indicators, so that `.mc_nuisance_model` can estimate
the prevalence cell by cell on the probability scale.

## Usage

``` r
.mc_prev_cell_design(prev, src)
```

## Arguments

- prev:

  Design from `.estimate_mc_codes` (`main`, `v`, `cells_main`,
  `cells_v`).

- src:

  Prevalence source: the cells come from the validation rows
  (`"validation"`) or from the main-study rows (`"em"`).

## Value

`prev`, with `main` and `v` replaced by indicator matrices (columns
named by cell) and `cells` (labels and the model-matrix row of each
cell) when the design is saturated.
