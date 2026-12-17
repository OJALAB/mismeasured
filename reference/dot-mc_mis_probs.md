# Misclassification probabilities of one true class

Misclassification probabilities of one true class

## Usage

``` r
.mc_mis_probs(beta, v, l, K)
```

## Arguments

- beta:

  (K - 1) x q coefficients of the logit of \\\Pr(\hat Z = j \mid Z =
  \ell, x)\\ against the correct classification \\\hat Z = \ell\\; row
  \\c\\ is the proxy category \\(\ell + c) \bmod K\\.

- v:

  n x q design matrix.

- l:

  True class (0-based).

- K:

  Number of categories.

## Value

n x K matrix of \\\Pr(\hat Z = j \mid Z = \ell, x_i)\\, columns \\j = 0,
\dots, K - 1\\.
