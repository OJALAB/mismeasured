# Whether an empirical-Bayes estimate is a given target matrix

`TRUE` for `target = "matrix"` with the concentration estimated at its
upper bound: the estimate then equals the target, which the audit could
not tell from \\\Pi\\, and nothing in it varies with the audit. Standard
errors of zero would state that \\\Pi\\ is known; the covariances use
the sampling variation of the unshrunk estimate instead (conservative
when the target holds).

## Usage

``` r
.mc_shrink_at_target(shrink)
```

## Arguments

- shrink:

  The `shrinkage` element of an `"mc_estimate"` object, or `NULL`.
