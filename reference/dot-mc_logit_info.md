# Information of a weighted multinomial logit

\\\sum_i a_i (\mathrm{diag}(p_i) - p_i p_i^\top) \otimes d_i d_i^\top\\
over the non-reference categories, in the layout \\(k - 1)s + j\\.

## Usage

``` r
.mc_logit_info(P, a, D)
```

## Arguments

- P:

  n x K probabilities (column 1 the reference).

- a:

  Weights.

- D:

  n x q design.
