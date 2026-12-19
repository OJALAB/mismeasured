# Fixed-point iteration of the additive bias correction

Iterates \\\psi \leftarrow \hat\psi - \hat I(\hat\psi)^{-1} \hat
m(\psi)\\ from the one-step BCA estimate.

## Usage

``` r
.mcglm_iterate_bca(step, psi, max_iter, tol)
```

## Arguments

- step:

  `function(psi)`: the next iterate.

- psi:

  One-step estimate (first iterate).

## Value

List with `coefficients`, `converged` (successive iterates within `tol`
and finite) and `iterations`.
