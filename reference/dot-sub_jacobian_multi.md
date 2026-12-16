# Analytical Jacobian of mean subtraction-correction score (multicategory)

Returns d/dpsi^T \[ (1/N) sum_i wt_i phi_i(psi) \].

## Usage

``` r
.sub_jacobian_multi(psi, xi_hat, x, K, P_post, fam, wt = NULL)
```
