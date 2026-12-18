# Pseudo-units of a misclassification model

Pseudo-units of a misclassification model

## Usage

``` r
.mc_mis_prior_setup(cprior, V, z, proxy, wts, K)
```

## Arguments

- cprior:

  Pseudo-units per coefficient and true class
  (`control_mc(misclass_prior = )`).

- V:

  Rows of the misclassification design (audit and, when available, main
  study); the distinct rows are the pseudo-units' covariate patterns.

- z, proxy:

  0-based true and proxy codes of the audited units.

- wts:

  Their weights.

- K:

  Number of categories.

## Value

`NULL` for `cprior = 0`, otherwise a list with `c`, `V` (distinct
patterns), `h` (their leverages, summing to the rank of `V`) and `Tc` (K
x K: column \\\ell\\ gives the shares of the proxy codes \\(\hat z -
\ell) \bmod K\\ among the audited units of class \\\ell\\).
