# Derivatives of the empirical-Bayes estimate in the audit's counts

The estimate \\\hat\Pi = \\C + c(C)\\T(C)\\ / \\n + c(C)\\\\ depends on
the table of counts \\C\\ through the column proportions, the target and
the concentration. Returns the total derivative of its free entries
(rows \\j \ge 1\\, column-major) with respect to the cells of \\C\\ and,
for `target = "main"`, with respect to the main study's proxy counts.
The concentration contributes \\(\partial\hat\Pi/\partial\log c)\\(d\log
c / dC)\\ with \\d\log c/dC = -(\partial s/\partial C)/(\partial
s/\partial\log c)\\ from its score \\s\\ (`.mc_shrink_score`); it is
held fixed when given by the user or estimated at a bound. With a given
target matrix and the concentration at its upper bound the estimate is
the target and does not vary with the audit at all: the derivative
returned is then that of the unshrunk column proportions
(`.mc_shrink_at_target`), so that the standard errors are those of the
audit's own estimate rather than zero. The pilot concentration of
`target = "main"` is held fixed. Derivatives are central differences of
closed-form functions; cells without units do not matter (no unit
contributes to them) and are skipped.

## Usage

``` r
.mc_shrink_influence(C, shrink, control, P_main = NULL, penalty_at = NULL)
```

## Arguments

- C:

  K x K counts normalised to the number of validation units.

- shrink:

  Output of `.mc_shrink_setup` (`estimator = "eb"`).

- control:

  A
  [`control_mc`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  object.

- P_main:

  Weighted main-study proxy counts (length K) for `target = "main"`.

- penalty_at:

  Optional K x K matrix \\\Pi\\. When given, the derivatives are those
  of the shrinkage penalty \\c(C)\\T(C) - \Pi\\\\ (free entries) at this
  fixed \\\Pi\\ instead of those of the estimate: the dependence on the
  audit of the prior that the induced likelihood adds to its \\\Pi\\
  score.

## Value

List with `JC` (K(K-1) x K^2) and `JP` (K(K-1) x K, or `NULL`).
