# Match a labelled prevalence vector to the levels of the proxy

The counterpart of `.mcglm_align_Pi` for `pi_z` with K \> 2 classes: an
unnamed `pi_z` is used by position (the order of the factor levels); a
`pi_z` named by the levels is reordered to the level order, and other
names are an error.

## Usage

``` r
.mcglm_align_pi_z(pi_z, z_levels = NULL)
```

## Arguments

- pi_z:

  Prevalence vector or `NULL`.

- z_levels:

  Levels of the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable, or `NULL` for an integer-coded proxy.

## Value

`pi_z` in the order of the levels.
