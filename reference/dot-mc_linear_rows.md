# Estimating-function rows that are linear in the class means

Recovers \\R_i(\mu) = R_i(m_0) + \sum_l (\mu_l - m\_{0l}) D\_{il}\\ from
\\K + 1\\ evaluations at points inside the range of the outcome (the
rows can then be evaluated at class means outside it) and checks the
linearity at a third point.

## Usage

``` r
.mc_linear_rows(rows, K, fam, y, w, m0 = NULL, h = NULL, check = TRUE)
```

## Arguments

- rows:

  `function(psi)`: n x K rows at the coefficients
  `psi = (gamma_1, ..., gamma_{K-1}, alpha)`.

- fam:

  Normalised family.

- w:

  Weights.

- m0, h:

  Optional reference point and step (defaults from the range of the mean
  and `y`).

- check:

  Check the linearity at a third point.

## Value

List with `ok` (and `reason` when `FALSE`), `lin` (`function(mu)`: the
rows), `A` (sum-scale Jacobian with respect to \\\mu\\), `mu_tilde` (the
root of the linear system), `m0` and `h`.
