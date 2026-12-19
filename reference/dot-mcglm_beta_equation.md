# Regression equation used for an internal audit

Resolves `control_mc(beta_equation = "auto")`. The unweighted `"yi"`
equation (true-category score on audited rows, corrected score on the
others) is chosen only when the audit's design is known to leave the
corrected score unbiased on the rows that were not audited:

- `yi_selection = "proxy"` (`sub`, `ec`): a simple random audit or one
  stratified by the proxy (`strata = "z_hat"`), without user-supplied
  weights;

- `yi_selection = "srs"` (`cs_akn`, whose corrected score is biased
  among the rows left out when selection depends on the proxy): a simple
  random audit only.

User-supplied strata or design weights may depend on the response (or on
variables outside the model), so they give `"weighted"`, which is
unbiased for any known inclusion probabilities.

## Usage

``` r
.mcglm_beta_equation(beq, vb, yi_selection = c("proxy", "srs"))
```

## Arguments

- beq:

  `"auto"`, `"yi"`, `"weighted"` or `"none"`.

- vb:

  Bound validation sample.

- yi_selection:

  Which designs keep the method's `"yi"` equation unbiased (see above).

## Value

The equation to use.
