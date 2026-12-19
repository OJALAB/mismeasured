# Recode categories according to a merge

Applies a mapping of category labels – from
[`suggest_merge`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
or a named character vector `c(old = "new")` – to a factor or character
vector (e.g. the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
in the data) or to a
[`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
(its true and proxy categories). Labels not in the mapping are kept. The
merged levels keep the order of their first original level, so the
baseline category stays first.

## Usage

``` r
merge_levels(x, mapping, step = NULL, z_hat = NULL, main_weights = NULL)
```

## Arguments

- x:

  A factor, a character vector or an `"mc_validation"` object.

- mapping:

  An `"mc_merge"` object or a named character vector.

- step:

  For an `"mc_merge"` object, the step whose mapping is used (default:
  the last).

- z_hat:

  The *unmerged* main-study proxies (the
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md)
  variable before `merge_levels()`); needed for an internal validation
  sample with `strata = "z_hat"` when the mapping merges proxy
  categories.

- main_weights:

  Optional main-study frequency weights, used with `z_hat` for the
  stratum sizes of an internal audit.

## Value

The recoded factor, or the recoded validation sample.

## Details

An audit stratified by the proxy (`strata = "z_hat"`) was sampled within
the *unmerged* proxy categories, each with its own sampling fraction.
When the mapping merges proxy categories, the merged sample therefore
keeps the unmerged proxies as its strata (with their frame sizes
`N_strata`), so that the design weights \\N_h / n_h\\ are those of the
audit and the estimate from the merged sample equals the collapsed
estimate from the unmerged one. Recomputing the weights within the
merged categories would weight units sampled at different rates equally
and bias \\\hat\Pi\\ and the prevalence. An internal audit takes its
proxies from the main study, so for it the unmerged main-study proxies
have to be given in `z_hat`. Selection into the merged audit depends on
the unmerged proxy, which the merged model does not condition on; use
`control_mc(beta_equation = "weighted")` for the regression equation of
an internal audit.

## Examples

``` r
merge_levels(factor(c("a", "b", "c", "b")), c(b = "b+c", c = "b+c"))
#> [1] a   b+c b+c b+c
#> Levels: a b+c
```
