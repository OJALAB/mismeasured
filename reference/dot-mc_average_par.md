# Average probabilities of a covariate-dependent estimate

With a prevalence or misclassification model, reports \\\bar\pi\_\ell\\
(the mean of \\\Pr(Z = \ell \mid x_i)\\) and the marginal \\\Pi\_{j\ell}
= \sum_i \Pr(\hat Z = j \mid Z = \ell, x_i) \Pr(Z = \ell \mid x_i) /
\sum_i \Pr(Z = \ell \mid x_i)\\ over the main-study rows, or over the
validation rows when the main-study covariates are not available.

## Usage

``` r
.mc_average_par(par, designs, K)
```
