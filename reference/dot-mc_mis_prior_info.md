# Information of the pseudo-units in the free misclassification parameters

Minus the Jacobian of `.mc_mis_prior_score`; with `u^2` in place of `u`,
the pseudo-units' contribution to the meat.

## Usage

``` r
.mc_mis_prior_info(beta, prior, con, K, u)
```

## Arguments

- beta:

  List from `.mc_mis_beta`.

- prior:

  Output of `.mc_mis_prior_setup`.

- con:

  Output of `.mc_mis_constraint`.

- K:

  Number of categories.

- u:

  Unit weights from `.mc_mis_prior_unit`.
