# Score test of the transport of the misclassification probabilities

Score test of the transport of the misclassification probabilities

## Usage

``` r
.mcglm_il_transport_test(
  A,
  G_m,
  G_v,
  vb_meat,
  w,
  n,
  S,
  G_th,
  n_a,
  K,
  s,
  has_mis,
  est,
  B_prior = NULL,
  evaluated = c("restricted", "null"),
  binary = FALSE
)
```

## Arguments

- A:

  Sum-scale Jacobian of the estimating equations at the fit where the
  test is evaluated.

- G_m, G_v:

  Their rows for the main study and the external audit.

- vb_meat:

  Validation bookkeeping for `.mc_meat`.

- w:

  Main-study weights.

- n:

  Main-study size.

- S:

  n x n_a main-study scores of the misclassification parameters left out
  of the restricted fit.

- G_th:

  Sum-scale Jacobian of their sum (n_a x all parameters).

- n_a:

  Number of misclassification parameters.

- K, s:

  Number of classes and `K - 1`.

- has_mis:

  Whether a misclassification model is used.

- est:

  The `"mc_estimate"` object (for the class labels and the parameter
  layout of a misclassification model).

- B_prior:

  Meat of the pseudo-units of `control_mc(misclass_prior = )` on the
  scale of `A`, or `NULL`.

- evaluated:

  `"null"` when the arguments come from the fit under the null
  hypothesis (the left-out rows inform \\\Pi\\), `"restricted"` when
  they come from the restricted fit.

- binary:

  Whether the outcome is 0/1; the result then carries a note, and a
  warning is issued, that the test is conservative and has little power.

## Value

Object of class `"mc_transport"`: `statistic`, `df`, `p_value`,
`by_class` (the same test for the parameters of each true class),
`evaluated` and `notes`, or `NULL` when the Jacobian is singular.
