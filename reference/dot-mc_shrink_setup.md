# Shrinkage specification from validation counts

Shrinkage specification from validation counts

## Usage

``` r
.mc_shrink_setup(C, control, z_hat = NULL, wt = NULL)
```

## Arguments

- C:

  K x K counts normalised to the number of validation units.

- control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object.

- z_hat, wt:

  Main-study proxies (0-based) and frequency weights, for
  `target = "main"`.

## Value

`NULL` for `estimator = "mle"`, otherwise a list with `c`
(concentration), `T` (target), `target` and `estimator`.
