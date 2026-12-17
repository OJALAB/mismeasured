# Guard against near-singular per-observation AKN transforms (K = 2)

With per-observation `p01` and `p10` the surrogate divides by \\1 -
p\_{01}(x_i) - p\_{10}(x_i)\\; flags its smallest absolute value below
`control$sigma_min`.

## Usage

``` r
.akn_check_rates(p01, p10, control = control_mc())
```
