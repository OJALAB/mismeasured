# Expand free parameters of a misclassification model

Expand free parameters of a misclassification model

## Usage

``` r
.mc_mis_beta(theta, con, K, q)
```

## Arguments

- theta:

  Free parameters of all K true classes, stacked.

- con:

  Output of `.mc_mis_constraint`.

- K:

  Number of categories.

- q:

  Number of design columns.

## Value

List of K (K - 1) x q coefficient matrices, with attribute `"zero"` when
some error types are fixed at zero.
