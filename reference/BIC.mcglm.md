# BIC of an `mcglm` fit

Uses [`nobs()`](https://rdrr.io/r/stats/nobs.html), the sum of the
frequency weights when there are any.

## Usage

``` r
# S3 method for class 'mcglm'
BIC(object, ..., method = NULL)
```

## Arguments

- object:

  An `mcglm` object.

- ...:

  Additional arguments (ignored).

- method:

  `"naive"` or `"onestep"`; defaults to `"onestep"` when it was fitted
  (see
  [`logLik.mcglm`](https://ojalab.github.io/mismeasured/reference/logLik.mcglm.md)).
