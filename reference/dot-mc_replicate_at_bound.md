# Coefficients of a replicate refitted at the bound

A class held at a bound where its link is infinite sits 1e-12 inside the
bound in the bounded fit
([`.mcglm_bound_fit()`](https://ojalab.github.io/mismeasured/reference/dot-mcglm_bound_fit.md));
in a replicate its coefficient \\\gamma\_\ell\\ is the limit,
\\\pm\infty\\, so that the floor enters neither percentile limits nor
variances. When the reference class is held, the intercept and every
\\\gamma\_\ell\\ of a class not held at the same bound are infinite, and
a class held at the same bound has an undefined contrast (`NA`).

## Usage

``` r
.mc_replicate_at_bound(psi, at_bound, lv, K, family)
```

## Arguments

- psi:

  Coefficients of the replicate (\\\gamma_1, \ldots, \gamma\_{K-1},
  \alpha\\, then any other covariates).

- at_bound:

  The bound of each held class, named by its level
  (`convergence[[method]]$at_bound`).

- lv:

  Levels of the classes in model order.

- K:

  Number of classes.

- family:

  Family of the outcome model.
