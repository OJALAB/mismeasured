# Cell of each row of a design built from factors only

Cell of each row of a design built from factors only

## Usage

``` r
.mc_design_cells(mf, xlevels, n)
```

## Arguments

- mf:

  Model frame.

- xlevels:

  Factor levels of the design.

- n:

  Number of rows.

## Value

`NULL` when a variable is not a factor (or character); otherwise a list
with `label` (levels joined by ":", "(all)" without variables) and
`code` (integer, in the order of the factor levels) for each row.
