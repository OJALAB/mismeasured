# Drift-corrected score estimator for binary misclassification

Solves \\N^{-1}\sum_i w_i\\\hat\xi_i(Y_i - \mu(\psi^\top\hat\xi_i)) -
m_i(\psi)\\ = 0\\; `c1` and `c2` are scalars or, for covariate-dependent
misclassification, one value per observation.

## Usage

``` r
.mcglm_fit_cs_bin(psi_init, y, xi_hat, x, family, c1, c2, wt = NULL)
```

## Value

List with `coefficients`, `converged`, `termcd`, `iterations` and `rows`
(`function(psi)`: the estimating-function rows).
