# Predictive matrix W\[j + 1, l + 1\] = P(Z = l \| Z_hat = j)

Predictive matrix W\[j + 1, l + 1\] = P(Z = l \| Z_hat = j)

## Usage

``` r
.mcglm_predictive_matrix(Pi, pi_z)
```

## Arguments

- Pi:

  K x K column-stochastic misclassification matrix.

- pi_z:

  Prevalence (scalar for K = 2 or K-vector).

## Value

K x K matrix whose rows sum to one.
