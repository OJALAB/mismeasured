# Guard against near-singular per-row AKN transforms (K \> 2)

With a misclassification model each row has its own \\Q_i =
\[p\_{1}(x_i) - p\_{0}(x_i), \dots\]\\. A smallest singular value below
`control$sigma_min` (for K = 2 this is \\\|1 - p\_{01}(x_i) -
p\_{10}(x_i)\|\\) or a condition number above `control$kappa_max` in any
row stops the fit unless `on_ill = "none"`, as for `.akn_check_rates`.

## Usage

``` r
.akn_check_Q_rows(Pi_i, K, control = control_mc())
```

## Arguments

- Pi_i:

  n x K x K array of per-row misclassification matrices.
