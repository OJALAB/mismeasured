# Posterior-weighted score, log-likelihood and Louis Jacobian

Posterior-weighted score, log-likelihood and Louis Jacobian

## Usage

``` r
.mcglm_ec_parts(
  theta,
  model,
  logprior = NULL,
  omega = NULL,
  w = NULL,
  jac = FALSE,
  prior = NULL
)
```

## Arguments

- theta:

  `c(psi, tau)` (tau only for gaussian).

- model:

  List from `.mcglm_ec_model`.

- logprior:

  n x K matrix of log prior class weights (ignored when `omega` is
  given).

- omega:

  Optional n x K matrix of fixed class weights (indicators for rows with
  a known category).

- w:

  Row weights for the Jacobian.

- jac:

  Compute the sum-scale Jacobian of `colSums(w * U)`.

- prior:

  Optional n x K matrix of prior class probabilities, used instead of
  `logprior`. Posterior weights are then linear in the prior, so
  derivatives with respect to a zero prior probability stay finite
  (empty cells of an estimated misclassification matrix).

## Value

List with `U` (n x q rows), `omega`, `loglik` (per row) and optionally
`J`.
