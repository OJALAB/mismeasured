# Score of the Dirichlet-multinomial marginal likelihood in log c

\\c\\\partial\ell/\partial c\\ with \\\ell(c) = \sum\_\ell
\\\log\Gamma(c) - \log\Gamma(n\_\ell + c)\\ + \sum\_{j\ell}
\\\log\Gamma(C\_{j\ell} + cT\_{j\ell}) - \log\Gamma(cT\_{j\ell})\\\\.
Cells with \\T\_{j\ell} = 0\\ carry no information on \\c\\ and are left
out (with a positive count their likelihood is zero for every \\c\\).

## Usage

``` r
.mc_shrink_score(C, T, logc)
```

## Arguments

- C:

  K x K counts.

- T:

  K x K target.

- logc:

  Log concentration.
