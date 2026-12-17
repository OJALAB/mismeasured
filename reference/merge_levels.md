# Recode categories according to a merge

Applies a mapping of category labels – from
[`suggest_merge`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
or a named character vector `c(old = "new")` – to a factor or character
vector (e.g. the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
in the data) or to a
[`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
(its true and proxy categories, and the stratum sizes of a
`strata = "z_hat"` design). Labels not in the mapping are kept. The
merged levels keep the order of their first original level, so the
baseline category stays first.

## Usage

``` r
merge_levels(x, mapping, step = NULL)
```

## Arguments

- x:

  A factor, a character vector or an `"mc_validation"` object.

- mapping:

  An `"mc_merge"` object or a named character vector.

- step:

  For an `"mc_merge"` object, the step whose mapping is used (default:
  the last).

## Value

The recoded factor, or the recoded validation sample.

## Examples

``` r
merge_levels(factor(c("a", "b", "c", "b")), c(b = "b+c", c = "b+c"))
#> [1] a   b+c b+c b+c
#> Levels: a b+c
```
