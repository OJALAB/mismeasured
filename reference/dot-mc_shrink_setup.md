# Shrinkage specification from validation counts

Shrinkage specification from validation counts

## Usage

``` r
.mc_shrink_setup(C, control)
```

## Arguments

- C:

  K x K counts normalised to the number of validation units.

- control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object.

## Value

`NULL` for `estimator = "mle"`, otherwise a list with `c`
(concentration), `T` (target), `target` and `estimator`.
