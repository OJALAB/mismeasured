# Classes held at a bound in a model with covariates

With covariates besides the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term, a
class at a bound has its mean there for every row: its coefficient
\\\gamma\_\ell\\ is minus (lower bound) or plus (upper bound) infinity.
The classes held are those whose implied class mean the range test
places beyond the range of the outcome. The remaining coefficients
\\\theta\\ (the other \\\gamma\\'s and \\\alpha\\) solve the method's
\\p\\ estimating equations by iterated GMM: \\\min\_\theta \bar
g(\theta)^\top \Omega^{-1} \bar g(\theta)\\ with \\\Omega = \sum_i w_i
g_i g_i^\top\\, by Gauss-Newton with \\\Omega\\ updated at every step.
Without covariates this is the bounded fit of
[`.mcglm_bound_fit()`](https://ojalab.github.io/mismeasured/reference/dot-mcglm_bound_fit.md),
whose rows are linear in the class means.

## Usage

``` r
.mcglm_bound_fit_cov(rows, x, K, family, y, wt = NULL, rt, start)
```

## Arguments

- rows:

  `function(psi)`: n x K estimating-function rows of the method at the
  coefficients `psi = (gamma_1, ..., gamma_{K-1}, alpha)`.

- x:

  Main-study design without the class indicators (one constant column).

- K:

  Number of classes.

- family:

  Family of the outcome model.

- y:

  Outcome (for the scale of a reference point).

- wt:

  Frequency weights or `NULL`.

- rt:

  Range test
  ([`.mcglm_range_test()`](https://ojalab.github.io/mismeasured/reference/dot-mcglm_range_test.md)).

- start:

  Starting coefficients (the naive fit).

## Value

As
[`.mcglm_bound_fit()`](https://ojalab.github.io/mismeasured/reference/dot-mcglm_bound_fit.md),
with `mu` the free coefficients (all of them `free`), `to_psi`, `L` and
`jac` on that scale, and `at` and `range` per class.
