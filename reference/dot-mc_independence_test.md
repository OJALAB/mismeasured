# Likelihood-ratio test of independence between Z and covariates

Compares multinomial logits of the true category on the non-constant
columns of `x` and on an intercept only, within the validation sample.
Used to warn when the constant-prevalence methods are at risk.

## Usage

``` r
.mc_independence_test(z, x, K, w = NULL)
```

## Arguments

- w:

  Frequency weights of the validation rows (`NULL`: one each).

## Value

`NULL` when `x` has no non-constant column, otherwise a list with
`statistic`, `df` and `p.value`.
