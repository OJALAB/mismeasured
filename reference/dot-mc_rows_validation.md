# Internal validation sample for the rows of the fit

Internal validation sample for the rows of the fit

## Usage

``` r
.mc_rows_validation(val, row)
```

## Arguments

- val:

  An internal `"mc_validation"` object.

- row:

  Source row of each row of the fit (rows may be left out, or appear
  twice for a grouped binomial response).

## Value

The validation sample with `index` pointing at the rows of the fit;
validated units on dropped rows leave the audit.
