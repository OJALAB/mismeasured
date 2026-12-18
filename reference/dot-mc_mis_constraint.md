# Coefficient map of a misclassification model

The coefficients of true class \\\ell\\, a (K - 1) x q matrix
\\\beta\_\ell\\ stored column-major, are \\C\_\ell\theta\_\ell\\ for
free parameters \\\theta\_\ell\\. With separate slopes \\C\_\ell\\ is
the identity. With shared slopes \\\theta\_\ell\\ holds the K - 1
intercepts (one per error type) and then one slope per non-intercept
column, common to the K - 1 logits. An error type never seen in the
audit is a structural zero: its row of \\\beta\_\ell\\ is dropped from
\\C\_\ell\\ and its probability is fixed at 0 (attribute `"zero"` of
\\\beta\_\ell\\, used by `.mc_prev_probs`).

## Usage

``` r
.mc_mis_constraint(cols, K, slopes = "separate", zero = NULL)
```

## Arguments

- cols:

  Column names of the design matrix.

- K:

  Number of categories.

- slopes:

  `"separate"` or `"shared"`.

- zero:

  Optional list of K logical vectors (length K - 1): the error types
  (codes \\1, \dots, K - 1\\) fixed at probability 0.

## Value

List with `C` (list of K matrices, (K - 1)q x free parameters of the
class), `m` (their numbers of columns), `zero`, `shared` and `icol` (the
intercept column).
