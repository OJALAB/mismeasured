# Compute binary posterior probabilities P(Z = 1 \| Z_hat, x)

Compute binary posterior probabilities P(Z = 1 \| Z_hat, x)

## Usage

``` r
.sub_posterior_bin(z_hat, p01, p10, pi_z)
```

## Arguments

- z_hat:

  Integer vector of length n coded as 0 or 1.

- p01:

  Scalar or length-n false-positive probabilities P(Z_hat = 1 \| Z = 0,
  x).

- p10:

  Scalar or length-n false-negative probabilities P(Z_hat = 0 \| Z = 1,
  x).

- pi_z:

  Scalar or length-n prevalence probabilities P(Z = 1 \| x).

## Value

Length-n numeric vector pi_star = P(Z = 1 \| Z_hat, x).
