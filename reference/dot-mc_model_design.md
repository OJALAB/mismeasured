# Design matrix of a prevalence or misclassification model

Design matrix of a prevalence or misclassification model

## Usage

``` r
.mc_model_design(
  formula,
  data,
  what = "prevalence_formula",
  n = NULL,
  terms = NULL,
  xlevels = NULL
)
```

## Arguments

- formula:

  One-sided formula, e.g. `~ x1 + region`.

- data:

  Data frame (may be `NULL` for `~ 1` when `n` is given).

- what:

  Argument name for messages.

- n:

  Number of rows of an intercept-only design without data.

- terms, xlevels:

  Terms and factor levels of an earlier design; when given, `data` is
  coded consistently with it.

## Value

List with `x` (model matrix), `terms`, `xlevels`.
