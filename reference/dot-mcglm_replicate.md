# Replace covariances by bootstrap or posterior replication

Replace covariances by bootstrap or posterior replication

## Usage

``` r
.mcglm_replicate(out, args)
```

## Arguments

- out:

  The fitted `"mcglm"` object.

- args:

  The evaluated arguments of the original
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
  call.

## Value

`out` with `vcov`, `se` and `replicates` updated for the corrected
methods.
