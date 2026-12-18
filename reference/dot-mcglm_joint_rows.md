# Joint probabilities of proxy and true class, row by row

Joint probabilities of proxy and true class, row by row

## Usage

``` r
.mcglm_joint_rows(Pi, pi_z, n, K)
```

## Arguments

- Pi:

  K x K matrix or n x K x K array (indices i, j, l) of \\\Pr(\hat Z = j
  \mid Z = \ell)\\.

- pi_z:

  Length-K vector or n x K matrix of \\\Pr(Z = \ell)\\.

## Value

`NULL` when both are constant, otherwise the n x K x K array
\\B\_{ij\ell} = \Pi\_{i,j\ell}\pi\_{i\ell}\\.
