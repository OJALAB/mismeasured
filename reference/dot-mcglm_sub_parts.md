# Per-observation subtraction-corrected score and its derivative pieces

Per-observation subtraction-corrected score and its derivative pieces

## Usage

``` r
.mcglm_sub_parts(psi, y, xi_hat, x, K, fam, Wi)
```

## Arguments

- Wi:

  n x K matrix of \\\Pr(Z = \ell \mid \hat Z_i, x_i)\\ (rows of the
  predictive matrix, or row-specific under a prevalence model).

## Value

List with `U` (n x p estimating-function rows), `D` (n x p matrix of d
nu_i / d psi), `mu` (n x K class means) and `nu` (length-n corrected
means).
