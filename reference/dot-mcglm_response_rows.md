# Rows of an mcglm() fit

[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
drops the rows with a missing value (`NA` or `NaN`) in the response, the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) variable
or a covariate, as [`glm()`](https://rdrr.io/r/stats/glm.html) does
under the default `na.action = na.omit`
(`options(na.action = "na.fail")` makes them an error instead), and
turns a grouped binomial response into its 0/1 rows: `y = 1` with
frequency weight successes and `y = 0` with frequency weight failures. A
grouped response is `cbind(successes, failures)` in a formula, or a
proportion with a whole number of successes in `weights` = trials.

## Usage

``` r
.mcglm_response_rows(formula, data, family, weights, z_hat = NULL, x = NULL)
```

## Arguments

- formula:

  The model formula, or the response vector (matrix interface).

- data:

  The data frame of the formula interface.

- family, weights:

  As in
  [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md).

- z_hat, x:

  Proxy and covariate matrix of the matrix interface.

## Value

`NULL` when the rows are used as they are, otherwise a list with `n`
(rows given), `row` (source row of each row of the fit), `dropped` (rows
with a missing value), `missing` (their number by source: response,
proxy, covariates), `name` (the response column) and, for a grouped
response, the 0/1 response `y`, the frequency weights `wt` and, for
[`cbind()`](https://rdrr.io/r/base/cbind.html), the `formula` with the
response replaced by the column `name`.
