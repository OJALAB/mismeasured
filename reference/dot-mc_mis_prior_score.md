# Score of the pseudo-units in the free misclassification parameters

\\\sum\_\ell u\_\ell c \sum_r h_r C\_\ell^\top \\(T\_{c\ell} - \Pr(c
\mid \ell, v_r))\_{c \ge 1} \otimes v_r\\\\, in the layout of
`.mc_mis_scores`.

## Usage

``` r
.mc_mis_prior_score(beta, prior, con, K, u)
```

## Arguments

- beta:

  List from `.mc_mis_beta`.

- prior:

  Output of `.mc_mis_prior_setup`.

- con:

  Output of `.mc_mis_constraint`.

- K:

  Number of categories.

- u:

  Unit weights from `.mc_mis_prior_unit`.
