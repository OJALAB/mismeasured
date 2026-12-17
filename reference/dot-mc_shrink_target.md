# Shrinkage target for the misclassification matrix

Shrinkage target for the misclassification matrix

## Usage

``` r
.mc_shrink_target(C, target, groups = NULL, target_matrix = NULL)
```

## Arguments

- C:

  K x K (weighted) counts, rows proxy, columns true category.

- target:

  `"pooled"`, `"groups"`, `"loglinear"` or `"matrix"`.

- groups:

  Category-to-group map (length K) for `"groups"` and optionally
  `"loglinear"`.

- target_matrix:

  User target (K x K, columns summing to one).

## Value

K x K column-stochastic matrix.
