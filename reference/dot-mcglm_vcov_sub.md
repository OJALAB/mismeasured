# Sandwich variance of the subtraction-corrected estimator

Treats the predictive rows `Wi` (see `.mcglm_known_Wi`) as known:
\\J^{-1} S J^{-\top} / N\\ with \\J = -N^{-1}\sum_i \hat\xi_i
\partial\nu_i/\partial\psi^\top\\ and \\S = N^{-1}\sum_i U_i U_i^\top\\.

## Usage

``` r
.mcglm_vcov_sub(psi, y, xi_hat, x, K, family, Wi, wt = NULL)
```
