# Classes of a prevalence logit model without a maximum likelihood estimate

A non-saturated prevalence model has no maximum likelihood estimate when
a class's fitted probability goes to 0 on some rows, typically because
no audited unit of that class has some level of a factor. The logit then
runs off to minus infinity, with an arbitrary large coefficient and a
meaningless standard error.

## Usage

``` r
.mc_prev_no_mle(alpha, V, z = NULL, w = NULL, levels)
```

## Arguments

- alpha:

  Prevalence logit coefficients, (K - 1) x columns of `V`.

- V:

  Model matrix of the rows that inform the model.

- z, w:

  True classes (0-based) and weights of those rows, when they are
  audited units (`prevalence = "validation"`); `NULL` otherwise.

- levels:

  Category labels.

## Value

`NULL` if every fitted probability is at least 3e-7, otherwise a
description of the cells: the classes absent from a level of a factor
(indicator columns of `V`) when `z` is given and such a level exists,
else the coefficients beyond 15 in absolute value.
