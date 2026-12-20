# Warn when the misclassification model uses variables the prevalence model omits

`"sub"`, `"ec"` and `"il"` use \\\Pr(Z = \ell \mid \hat Z_i, v_i)
\propto \Pr(\hat Z = \hat z_i \mid Z = \ell, v_i)\\ \pi\_\ell(v_i)\\,
and `"bca"`, `"bcm"` and `"cs"` the drift \\p\_{01}(v_i)\\1 -
\rho(v_i)\\\\. When \\v\\ enters `misclass_formula` but not
`prevalence_formula`, the prevalence ignores \\v\\, and these methods
are biased if the true category depends on \\v\\. `"cs_akn"` does not
use the prevalence.

## Usage

``` r
.mcglm_check_prevalence_vars(est, method)
```

## Arguments

- est:

  A row-wise `mc_estimate`.

- method:

  Methods requested from
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md).

## Value

`NULL`, invisibly; warns when a method that uses the prevalence is
requested and a variable is missing.
