# Score rows of a misclassification model

\\\sum\_\ell \omega\_{i\ell} C\_\ell^\top \\(1(c\_{i\ell} = c) - \Pr(c
\mid \ell, v_i))\_{c \ge 1} \otimes v_i\\\\, with \\c\_{i\ell} = (\hat
z_i - \ell) \bmod K\\: the score of \\\sum\_\ell
\omega\_{i\ell}\log\Pr(\hat Z = \hat z_i \mid Z = \ell, v_i)\\ in the
free parameters. `omega` is the indicator of the true class times the
design weight for validation units and the posterior class weights for
main-study rows of the induced likelihood.

## Usage

``` r
.mc_mis_scores(beta, V, z_hat, omega, con, K)
```

## Arguments

- beta:

  List from `.mc_mis_beta`.

- V:

  n x q design matrix.

- z_hat:

  Proxy codes (0-based).

- omega:

  n x K weights.

- con:

  Output of `.mc_mis_constraint`.

- K:

  Number of categories.

## Value

n x `sum(con$m)` matrix.
