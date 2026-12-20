# EM estimate of the latent prevalence

EM estimate of the latent prevalence

## Usage

``` r
.mc_prevalence_em(p, Pi, maxit = 1000L, tol = 1e-10, boundary_tol = 1e-06)
```

## Arguments

- p:

  Proxy proportions (length K, summing to one).

- Pi:

  K x K column-stochastic misclassification matrix.

- maxit, tol:

  Iteration limit and convergence tolerance (maximum absolute change in
  the prevalence).

- boundary_tol:

  Prevalences below this are reported as boundary.

## Value

List with `pi`, `converged`, `iterations` and `boundary`.

## Details

When \\\Pi^{-1} p\\ is not inside the simplex the MLE can have zero
classes, where EM converges at rate \\1 - \lambda\\ (\\\lambda\\ the
Karush-Kuhn-Tucker multiplier), slowly when \\\Pi^{-1} p\\ is only
slightly negative. The EM result is then finished by the face solver of
[`.mc_cell_em()`](https://ojalab.github.io/mismeasured/reference/dot-mc_cell_em.md)
(rows \\\Pi\\, weights \\p\\), which returns exact zeros, and
`converged` reports the KKT conditions.
