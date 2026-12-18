# Misclassification matrices of every row

Misclassification matrices of every row

## Usage

``` r
.mc_mis_array(beta, V, K)
```

## Arguments

- beta:

  List of K coefficient matrices.

- V:

  n x q design matrix.

- K:

  Number of categories.

## Value

n x K x K array of \\\Pr(\hat Z = j \mid Z = \ell, v_i)\\ (indices i, j,
l).
