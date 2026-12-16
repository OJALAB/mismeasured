# Analytical Jacobian of mean subtraction-correction score (binary)

Returns d/dpsi^T \[ (1/N) sum_i wt_i phi_i(psi) \].

## Usage

``` r
.sub_jacobian_bin(psi, xi_hat, x, pi_star, fam, wt = NULL)
```
