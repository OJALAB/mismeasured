# Probability of each row's proxy under every true class

Probability of each row's proxy under every true class

## Usage

``` r
.mc_mis_at(beta, v, z_hat, K)
```

## Arguments

- beta:

  List of K coefficient matrices (see `.mc_mis_probs`).

- v:

  n x q design matrix.

- z_hat:

  Proxy codes (0-based).

- K:

  Number of categories.

## Value

n x K matrix of \\\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)\\.
