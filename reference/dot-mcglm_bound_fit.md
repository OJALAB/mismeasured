# Class means held inside the range of the outcome

Bounded fit of a method whose estimating equation has no root, in a
model whose only covariate is the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term (see
the header of this file).

## Usage

``` r
.mcglm_bound_fit(
  rows,
  x,
  K,
  family,
  y,
  wt = NULL,
  solver = c("auto", "lbfgsb", "quadprog")
)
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

- solver:

  `"auto"`, `"lbfgsb"` or `"quadprog"`.

## Value

A list with `ok`; when `FALSE`, `reason`. Otherwise `mu` (bounded class
means), `mu_free` (the unconstrained solution), `coefficients`, `free`
(logical), `at` (`"lower"`, `"upper"` or `NA` per class), `vcov_free`
(its sandwich covariance), `m0` and `h` (the points of the
linearisation), `solver`, `to_psi` (`function(mu_F)`: coefficients with
the classes at a bound fixed), `L` (the \|F\| x K weight that turns the
rows into the estimating equations of the free class means), `vcov_mu`
(conditional covariance of the free class means) and `jac`
(`function(V_F)`: covariance of the coefficients, with `NA` for those
that involve a class at a bound).
