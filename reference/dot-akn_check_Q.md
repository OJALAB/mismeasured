# Guard against an ill-conditioned AKN transform

The corrected score inverts \\Q = \[p_1 - p_0, \dots, p\_{K-1} -
p_0\]\\; when it is close to singular the estimates are unstable. Flags
\\\|1 - p\_{01} - p\_{10}\|\\ below `control$sigma_min` for \\K = 2\\
and the condition number of \\Q\\ above `control$kappa_max` for \\K \>
2\\, then warns or errors as set by `control$on_ill`.

## Usage

``` r
.akn_check_Q(Pi, K, control = control_mc())
```
