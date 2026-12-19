# Estimating-function rows with an estimated shrinkage target

For `estimator = "eb"` replaces the \\\Pi\\ block of the rows at the
estimate by those of `.mc_shrink_rows`, so that every sandwich built
from `rows()` and the Jacobian `A` (the estimate's own covariance and
the stacked covariances of
[`mcglm`](https://ojalab.github.io/mismeasured/reference/mcglm.md))
includes the estimation of the target and of the concentration. The
score (`total`) and its Jacobian are unchanged. Other estimators keep
their rows.

## Usage

``` r
.mc_shrink_wrap_rows(
  rows,
  eta,
  C,
  shrink,
  control,
  vb,
  d_pi,
  z_hat,
  wt_m,
  A,
  n_pi
)
```

## Arguments

- rows:

  `function(eta)` returning `m` and `v`.

- eta:

  Estimate.

- C, shrink, control:

  As in `.mc_shrink_influence`.

- vb:

  Bound validation sample.

- d_pi:

  Normalised design weights of the validation units.

- z_hat, wt_m:

  Main-study proxies and frequency weights.

- A:

  Jacobian of the stacked score at `eta`.

- n_pi:

  Number of free \\\Pi\\ parameters (the first block).

## Value

`function(eta)`.
