# Check if a misclassification matrix is valid for fractional powers

Tests whether the misclassification matrix can be raised to powers less
than 1 without producing negative probabilities. Matrices with complex
eigenvalue pairs (possible for three or more categories) are handled; a
matrix without a real logarithm is reported as not valid.

## Usage

``` r
check.mc.matrix(mc.matrix, tol = sqrt(.Machine$double.eps))
```

## Arguments

- mc.matrix:

  a list of misclassification matrices.

- tol:

  tolerance for checking non-negativity of the off-diagonal entries of
  the matrix logarithm (default: `sqrt(.Machine$double.eps)`, the size
  of the entries that
  [`build.mc.matrix`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
  leaves, so that a matrix it builds passes).

## Value

A logical vector indicating validity for each matrix.

## Examples

``` r
P1 <- matrix(c(0.9, 0.1, 0.2, 0.8), nrow = 2)
P2 <- matrix(c(0.4, 0.6, 0.6, 0.4), nrow = 2)
check.mc.matrix(list(P1, P2))  # TRUE FALSE
#> [1]  TRUE FALSE
```
