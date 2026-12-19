# Scores and observed information of the induced likelihood

The estimating functions of `"ec"` and `"il"` with known
misclassification probabilities, and of `"onestep"` with fixed mixture
weights (the same likelihood): the posterior mean of the complete-data
score, with the Jacobian of Louis' identity. For the gaussian family
\\\tau = \log\sigma\\ is profiled out, which leaves the regression block
of the sandwich unchanged: with \\a = J\_{\psi\tau} / J\_{\tau\tau}\\,
the rows are \\U\_\psi - a U\_\tau\\ and the Jacobian is the Schur
complement \\J\_{\psi\psi} - a J\_{\tau\psi}\\.

## Usage

``` r
.mcglm_sandwich_lik(x, method, psi)
```

## Arguments

- x:

  An `mcglm` object.

- method:

  `"ec"`, `"il"` or `"onestep"`.

- psi:

  Its regression coefficients.

## Value

List with `U` (n x p rows, unweighted) and `J` (p x p Jacobian of the
weighted sum of the rows).
