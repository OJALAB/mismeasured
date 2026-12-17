# Nuisance estimates with covariate-dependent probabilities

Parameters, stored column-major:

- without a misclassification model, the free entries of \\\Pi\\ (as in
  `.mc_nuisance`); with one, for each true class \\\ell\\ the (K - 1) x
  q coefficients \\\beta\_\ell\\ of the logit of \\\Pr(\hat Z = j \mid Z
  = \ell, x)\\ against \\\hat Z = \ell\\, with validation-unit
  estimating functions \\d_i 1(Z_i = \ell)\\1(\hat Z_i = j) - \Pr(\hat Z
  = j \mid Z = \ell, x_i)\\ x_i\\;

- the multinomial-logit coefficients \\\alpha\\ ((K - 1) x q) of the
  prevalence (an intercept only without a prevalence model), with
  estimating functions, for `prevalence = "validation"`, \\d_i\\1(Z_i =
  \ell) - \pi\_\ell(x_i)\\ x_i\\ on validation units and, for
  `prevalence = "em"`, \\\\\Pr(Z = \ell \mid \hat Z_i, x_i) -
  \pi\_\ell(x_i)\\ x_i\\ on main units, the score of \\\log \sum\_\ell
  \Pr(\hat Z = \hat z_i \mid Z = \ell, x_i) \pi\_\ell(x_i)\\.

Starting values come from
[`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) (EM with
multinom M-steps for `"em"`); Newton steps then solve the stacked
equations.

## Usage

``` r
.mc_nuisance_model(vb, z_hat, K, control, wt, prev, mis = NULL, levels)
```

## Arguments

- prev, mis:

  Designs from `.estimate_mc_codes`: lists with `main` and `v` (model
  matrices of the main-study and validation rows); `mis` is `NULL`
  without a misclassification model.

- levels:

  Category labels for messages.
