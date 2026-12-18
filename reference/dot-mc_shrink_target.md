# Shrinkage target for the misclassification matrix

Shrinkage target for the misclassification matrix

## Usage

``` r
.mc_shrink_target(
  C,
  target,
  groups = NULL,
  target_matrix = NULL,
  main_share = NULL
)
```

## Arguments

- C:

  K x K (weighted) counts, rows proxy, columns true category.

- target:

  `"pooled"`, `"main"`, `"groups"`, `"loglinear"` or `"matrix"`.

- groups:

  Category-to-group map (length K) for `"groups"` and optionally
  `"loglinear"`.

- target_matrix:

  User target (K x K, columns summing to one).

- main_share:

  Class shares of the main study for `"main"`.

## Value

K x K column-stochastic matrix.
