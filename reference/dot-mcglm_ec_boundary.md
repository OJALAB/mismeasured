# Is an ec / il solution on the boundary of the parameter space?

With a binomial or Poisson outcome the class contrasts \\\gamma\\ are
log odds or log rate ratios. A contrast beyond `bound` (a ratio above
\\e^{15} \approx 3 \times 10^6\\) means that the estimating equation has
no finite root: the solver followed a class mean towards 0 or 1 (0 for
counts) until the score fell below its tolerance, and the sandwich at
that point is meaningless (standard errors from 0 to \\10^{11}\\ in a
simulation). Gaussian contrasts are on the outcome's scale and are not
checked.

## Usage

``` r
.mcglm_ec_boundary(coefficients, K, family, bound = 15)
```

## Arguments

- coefficients:

  Coefficients, the \\K - 1\\ contrasts first.

- K:

  Number of categories.

- family:

  A family object.

- bound:

  Largest absolute contrast accepted as finite.

## Value

The largest absolute contrast if it exceeds `bound`, else `NULL`.
