# Match a labelled misclassification matrix to the levels of the proxy

A `Pi` without dimnames is used by position (rows and columns in the
order of the factor levels, or of the codes `0, ..., K-1`). When `Pi`
has row or column names and the proxy is a factor or character variable,
they must be the levels: `Pi` is reordered to the level order by name,
and names that are not the levels are an error (as in
[`simex`](https://ojalab.github.io/mismeasured/reference/simex.md)).

## Usage

``` r
.mcglm_align_Pi(Pi, z_levels = NULL, variable = "z_hat")
```

## Arguments

- Pi:

  Validated K x K matrix.

- z_levels:

  Levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable, or `NULL` for an integer-coded proxy (labels cannot be
  checked then, except that names that are a permutation of
  `"0", ..., "K-1"` are matched).

- variable:

  Name of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable, for messages.

## Value

`Pi` in the order of the levels.
