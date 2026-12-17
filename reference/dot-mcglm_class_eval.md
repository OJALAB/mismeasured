# Per-class mean functions evaluated at every row

Per-class mean functions evaluated at every row

## Usage

``` r
.mcglm_class_eval(psi, x, K, fun)
```

## Value

n x K matrix with column l + 1 equal to fun(gamma_l + alpha'x), gamma_0
= 0.
