# Concentration maximising the Dirichlet-multinomial marginal likelihood

Maximised over \\c \in \[10^{-3}, 10^{6}\]\\. When the likelihood still
increases at the upper bound (the columns vary around the target no more
than multinomial sampling explains) the estimate is the bound, i.e. the
target itself.

## Usage

``` r
.mc_shrink_concentration(C, T, detail = FALSE)
```

## Arguments

- C:

  K x K counts.

- T:

  K x K target.

- detail:

  Return a list with `c` and `boundary` (`"none"`, `"upper"` or
  `"lower"`) instead of the number.
