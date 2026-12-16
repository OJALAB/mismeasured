# Compute multicategory posterior probability matrix P(Z = l \| Z_hat = j)

Compute multicategory posterior probability matrix P(Z = l \| Z_hat = j)

## Usage

``` r
.sub_posterior_multi(z_hat, Pi, pi_z)
```

## Arguments

- z_hat:

  Integer vector of length n coded as 0, ..., K - 1.

- Pi:

  K x K column-stochastic misclassification matrix.

- pi_z:

  Length-K latent prevalence vector summing to 1.

## Value

List with P_post (n x K), R (K x K), B (K x K), and q (length K).
