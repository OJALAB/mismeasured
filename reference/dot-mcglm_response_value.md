# Response of the formula interface

The left-hand side is a column of `data` or, as in
[`glm()`](https://rdrr.io/r/stats/glm.html), an expression evaluated in
it (e.g. `I(successes / trials)` or `log(y)`). A column whose name is
the deparsed expression takes precedence, so that rows prepared by
`.mcglm_response_rows` are found again.

## Usage

``` r
.mcglm_response_value(lhs, data, env)

.mcglm_response_name(lhs)
```

## Arguments

- lhs:

  The left-hand side of the formula.

- data, env:

  Where it is evaluated.

## Value

`.mcglm_response_name`: the label of the response.
`.mcglm_response_value`: its values, or `NULL` when it is neither a
column nor an expression that evaluates to one value per row.
