# Class probabilities of a prevalence model

Class probabilities of a prevalence model

## Usage

``` r
.mc_prev_probs(alpha, w)
```

## Arguments

- alpha:

  (K - 1) x q coefficient matrix; an attribute `"zero"` (logical, length
  K - 1) fixes those classes at probability 0.

- w:

  n x q design matrix.

## Value

n x K matrix of \\\Pr(Z = \ell \mid x_i)\\.
