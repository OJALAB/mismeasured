# AIC of an `mcglm` fit

The naive and one-step values are on different scales and are not
comparable with each other (see
[`logLik.mcglm`](https://ojalab.github.io/mismeasured/reference/logLik.mcglm.md)).

## Usage

``` r
# S3 method for class 'mcglm'
AIC(object, ..., k = 2, method = NULL)
```

## Arguments

- object:

  An `mcglm` object.

- ...:

  Additional arguments (ignored).

- k:

  Penalty per parameter (default 2).

- method:

  `"naive"` or `"onestep"`; defaults to `"onestep"` when it was fitted
  (see
  [`logLik.mcglm`](https://ojalab.github.io/mismeasured/reference/logLik.mcglm.md)).
