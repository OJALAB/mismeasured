# Influence rows of the prevalence estimated from the proxies

With a known misclassification matrix and no `pi_z`,
[`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md)
estimates the prevalence by EM from the main-study proxy shares \\\hat
p\\. Inside the simplex the EM solution is \\\hat\pi = \Pi^{-1}\hat p\\,
so that \\\hat\pi - \pi \approx N^{-1}\sum_i w_i h_i\\ with \\h_i =
\Pi^{-1}(e\_{\hat Z_i} - \hat p)\\.

## Usage

``` r
.mcglm_pi_em_if(z_hat, Pi, w)
```

## Arguments

- z_hat:

  Proxy coded 0, ..., K-1.

- Pi:

  Known K x K misclassification matrix (columns: true class).

- w:

  Frequency weights.

## Value

n x K matrix of the rows \\h_i\\, or `NULL` when \\\Pi^{-1}\hat p\\ is
not inside the simplex: the estimate is then on its boundary and is
treated as known.
