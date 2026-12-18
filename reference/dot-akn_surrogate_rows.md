# AKN98 surrogate with per-row misclassification matrices (K \> 2)

Row \\i\\: \\Q_i^{-1}(u_i - p\_{0i})\\, with \\u_i\\ the dummy coding of
\\\hat z_i\\ and \\p\_{0i}\\ the proxy distribution of true class 0 at
\\x_i\\.

## Usage

``` r
.akn_surrogate_rows(z_hat, Pi_i, K)
```
