# Estimate pi_z (true prevalence) from observed proxy and Pi

Maximum-likelihood estimate of the latent prevalence from the proxy
frequencies (EM, `.mc_prevalence_em`). It equals \\\Pi^{-1}\hat p\\ when
that is a valid probability vector and the boundary MLE otherwise (with
a warning) – no clamping.

## Usage

``` r
.mcglm_estimate_pi_z(z_hat, Pi, w = NULL)
```

## Arguments

- z_hat:

  Integer vector of observed proxy values (0-based).

- Pi:

  K x K misclassification matrix.

## Value

Numeric vector of length K (estimated true prevalences); a scalar
\\\Pr(Z = 1)\\ when K = 2.
