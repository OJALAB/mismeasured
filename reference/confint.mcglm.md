# Confidence intervals for an `mcglm` fit

Confidence intervals for an `mcglm` fit

## Usage

``` r
# S3 method for class 'mcglm'
confint(
  object,
  parm,
  level = 0.95,
  method = NULL,
  type = c("auto", "wald", "inversion", "percentile"),
  ...
)
```

## Arguments

- object:

  An `mcglm` object.

- parm:

  Optional names or indices of parameters to return.

- level:

  Coverage level.

- method:

  Optional estimation method (defaults to the last one fit, e.g.
  `"onestep"` if present).

- type:

  `"auto"`, `"wald"`, `"inversion"` or `"percentile"` (see Details).

- ...:

  Unused.

## Value

Matrix with the lower and upper limits. Other than Wald intervals carry
the attribute `type` and, for `"inversion"`, `class_means` (intervals of
the class means).

## Details

`type = "wald"` gives \\\hat\theta \pm z\\SE\\. `type = "inversion"`
inverts the Wald test of the unconstrained class means \\\tilde\mu\\
(the root of the linear system that `sub`, `cs` and `cs_akn` solve when
the [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term
is the only covariate) and keeps the class means in the range of the
outcome: the interval of a coefficient is the set of its values over the
class means that this test does not reject. Its coverage stays at the
nominal level when a class mean is at or near a bound, where Wald
intervals on the link scale undercover; a coefficient of a class whose
mean can be 0 gets an infinite end. It also covers methods refitted with
`control_mc(on_no_root = "bound")`, whose coefficients at a bound have
no standard error. An interval is `NA` when no class means in the range
are compatible with the data (\\\Pi\\ does not fit the study; see
[`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)).
`type = "percentile"` takes quantiles of the bootstrap replicates
(`control_mc(variance = "bootstrap")`); replicates refitted at a bound
are kept with `on_no_root = "bound"`. `type = "auto"` uses `"inversion"`
whenever it is available (`sub`, `cs` or `cs_akn`, the
[`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) term as
the only covariate, a family whose mean has a bound) and `"wald"`
otherwise. Far from a bound the two agree closely; choosing between them
by the distance of the estimate from the bound would undercover.
