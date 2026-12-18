# Unconstrained maximum likelihood of one cell's prevalence

Maximises \\\sum_i w_i \log(L_i^\top \pi)\\ over \\\sum\_\ell \pi\_\ell
= 1\\ without \\\pi \ge 0\\, by Newton steps from the constrained
estimate, halved to stay where every \\L_i^\top\pi \> 0\\.

## Usage

``` r
.mc_ci_cell_root(L, w, start)
```

## Arguments

- L:

  Rows' proxy likelihoods (n x K).

- w:

  Their weights.

- start:

  Constrained estimate.

## Value

The root (length K), or `NA` when the Hessian is singular or Newton
fails.
