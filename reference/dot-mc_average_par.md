# Average probabilities of a covariate-dependent estimate

With a prevalence or misclassification model, reports \\\bar\pi\_\ell\\
(the weighted mean of \\\Pr(Z = \ell \mid x_i)\\) and the marginal
\\\Pi\_{j\ell} = \sum_i w_i \Pr(\hat Z = j \mid Z = \ell, x_i) \Pr(Z =
\ell \mid x_i) / \sum_i w_i \Pr(Z = \ell \mid x_i)\\ over the main-study
rows (\\w_i\\: main-study frequency weights), or over the validation
rows (\\w_i\\: design weights) when the main-study covariates are not
available.

## Usage

``` r
.mc_average_par(par, designs, K, w_main = NULL, w_v = NULL)
```

## Arguments

- w_main, w_v:

  Weights of the main-study and validation rows (`NULL`: equal).
