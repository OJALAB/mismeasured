# Newton iteration of the multiplicative bias correction

One Newton step on the drift-corrected score from the naive estimate is
BCM; iterated to convergence it solves the corrected-score equation.

## Usage

``` r
.mcglm_iterate_bcm(newton, psi, iterate, max_iter, tol)
```

## Arguments

- newton:

  `function(psi)`: the Newton step at `psi`.

## Value

List with `coefficients`, `converged` and `iterations`.
