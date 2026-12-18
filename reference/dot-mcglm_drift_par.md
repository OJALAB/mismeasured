# Drift rows of "cs", "bca" and "bcm" for estimated probabilities

The binary drift with per-row \\c\_{1i} = p\_{01i}(1 - \rho_i)\\ and
\\c\_{2i} = c\_{1i} - p\_{10i}\rho_i\\ when the estimate has a
prevalence or misclassification model (K = 2), the multicategory drift
with per-row \\(\Pi_i, \pi_i)\\ for K \> 2, and with the constant
\\(\Pi, \pi)\\ otherwise.

## Usage

``` r
.mcglm_drift_par(b, x, K, linkinv, par)
```
