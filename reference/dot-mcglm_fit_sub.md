# Solve the subtraction-corrected estimating equation

Solve the subtraction-corrected estimating equation

## Usage

``` r
.mcglm_fit_sub(psi_init, y, xi_hat, x, K, family, Wi, wt = NULL)
```

## Arguments

- Wi:

  n x K matrix of \\\Pr(Z = \ell \mid \hat Z_i, x_i)\\ (see
  `.mcglm_known_Wi`).

## Value

List with `coefficients`, `converged`, `termcd`, `iterations` and `rows`
(`function(psi)`: the estimating-function rows).
