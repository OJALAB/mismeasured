# Coerce to a validation sample

Converts the list form accepted by `mcglm(validation = )` –
`list(z, z_hat)` (external) or `list(z, index)` (internal) – into a
[`validation_sample`](https://ojalab.github.io/mismeasured/reference/validation_sample.md).

## Usage

``` r
as_validation_sample(x)
```

## Arguments

- x:

  A list or an `"mc_validation"` object.

## Value

An object of class `"mc_validation"`.
