# Counts of a cbind(successes, failures) response

Counts of a cbind(successes, failures) response

## Usage

``` r
.mcglm_cbind_response(lhs, data, env, family)
```

## Arguments

- lhs:

  The left-hand side of the formula, a call to `cbind`.

- data, env:

  Where it is evaluated.

- family:

  The family of the fit; it must be binomial.

## Value

An n x 2 matrix of whole, non-negative counts (`NA` kept).
