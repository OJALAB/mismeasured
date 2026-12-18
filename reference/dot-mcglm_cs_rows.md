# Estimating-function rows of "cs"

Estimating-function rows of "cs"

## Usage

``` r
.mcglm_cs_rows(y, xi_hat, x, K, fam)
```

## Value

`function(b, par)`: the n x p rows \\\hat\xi_i\\Y_i -
\mu(b^\top\hat\xi_i)\\ - m_i(b)\\ with the drift of `.mcglm_drift_par`
at the probabilities `par`.
