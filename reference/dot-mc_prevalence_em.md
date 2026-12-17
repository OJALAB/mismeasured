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
