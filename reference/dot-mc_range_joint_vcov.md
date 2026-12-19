# Joint covariance of the implied class means and the estimate

The proxy-class means \\b\\ and the estimated probabilities are not
independent when the same units enter both: an internal audit's units
are main-study units, and `prevalence = "em"` or `"inverse"` (or
`target = "main"`) uses the main-study proxies. The influence rows of
the means, \\M^{-1}(U_i - b)/N\\ for main unit \\i\\, are therefore
added to \\-J A^{-1} g_u\\, the influence of the estimate's
estimating-function rows \\g_u\\ of the main and validation units, and
the covariance is their meat (validation rows merged into their main
unit for an internal audit). For an external audit whose estimate does
not use the main study this equals the sum of the two covariances.

## Usage

``` r
.mc_range_joint_vcov(G_mu, J, est, w)
```

## Arguments

- G_mu:

  n x K influence rows of the proxy-class means.

- J:

  Jacobian of the implied means with respect to `est$eta`.

- est:

  The `"mc_estimate"` object.

- w:

  Main-study frequency weights.

## Value

The K x K covariance, or `NULL` when the estimate's rows do not belong
to these main-study units (the caller then adds the covariances).
