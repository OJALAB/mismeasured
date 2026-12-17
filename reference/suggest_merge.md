# Suggest categories to merge

When the classifier cannot tell some categories apart, the estimated
misclassification matrix is nearly singular and every correction is
unstable; shrinkage (`control_mc(estimator = "eb")`) cannot restore
information the classifier does not provide. `suggest_merge()` searches
greedily for the merges that improve the conditioning most. Merging
categories \\a\\ and \\b\\ – in the proxy and in the true category –
collapses \\\Pi\\ exactly: rows are summed, \\\Pi'\_{c\ell} =
\Pi\_{a\ell} + \Pi\_{b\ell}\\, and columns are averaged with the
prevalences, \\\Pi'\_{\cdot c} = (\pi_a\Pi'\_{\cdot a} +
\pi_b\Pi'\_{\cdot b}) / (\pi_a + \pi_b)\\. At each step the pair whose
merge gives the largest smallest singular value
(`criterion = "sigma_min"`, recommended) or the smallest condition
number (`"kappa"`) is merged. Merging continues while the
[`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
thresholds of the estimate fail *or* the chosen pair's proxy
distributions are not significantly different (likelihood-ratio test of
homogeneity of their audit counts, \\p \> \alpha\\): sampling noise
makes nearly identical columns of \\\hat\Pi\\ look separated, so the
estimated conditioning alone can pass while the effects of the two
categories remain unidentified in practice. It stops when neither holds,
no pair is allowed, or two categories remain.

## Usage

``` r
suggest_merge(
  object,
  groups = NULL,
  criterion = c("sigma_min", "kappa"),
  max_merges = NULL,
  alpha = 0.05
)
```

## Arguments

- object:

  An `"mc_estimate"` from
  [`estimate_mc`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md).

- groups:

  Optional group of each category (in the estimate's level order);
  merges are then only allowed within a group (e.g. within an ISCO major
  group).

- criterion:

  `"sigma_min"` (default) or `"kappa"`.

- max_merges:

  Maximum number of merges (default: until the stopping rule holds or
  two categories remain).

- alpha:

  Significance level of the homogeneity test: a pair whose columns are
  not significantly different at this level is merged even when the
  diagnostics pass. Use `alpha = 1` to stop as soon as the diagnostics
  pass.

## Value

An object of class `"mc_merge"` with `steps` (a data frame: merged pair,
new label, number of categories, smallest singular value, condition
number, the AKN conditioning measure, smallest number of audited units
per true class, the pair's mutual confusion share, the homogeneity-test
p-value of the merged pair and whether the diagnostics pass), `mappings`
(the label mapping after each step) and `mapping` (the last one).

## Details

The function only suggests: merging replaces two regression effects by
one (a prevalence-weighted mixture, interpretable only if the categories
are similar), assumes that the merged categories are misclassified in a
similar way, and choosing a merge from the same audit is a data-driven
model choice that later standard errors do not reflect. Apply a merge
with
[`merge_levels`](https://ojalab.github.io/mismeasured/reference/merge_levels.md)
to the data and the validation sample and refit.

## See also

[`merge_levels`](https://ojalab.github.io/mismeasured/reference/merge_levels.md),
[`diagnose_mc`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md),
[`vignette("sparse", "mismeasured")`](https://ojalab.github.io/mismeasured/articles/sparse.md)

## Examples

``` r
set.seed(3)
K <- 4
Pi <- matrix(c(0.90, 0.04, 0.03, 0.03,
               0.04, 0.47, 0.45, 0.04,    # categories b and c are
               0.04, 0.45, 0.47, 0.04,    # hardly distinguishable
               0.03, 0.03, 0.04, 0.90), K, K)
z <- sample(0:3, 2000, TRUE)
z_hat <- vapply(z, function(k) sample(0:3, 1, prob = Pi[, k + 1]), 0)
lev <- c("a", "b", "c", "d")
est <- estimate_mc(validation_sample(lev[z + 1], lev[z_hat + 1]),
                   control = control_mc(on_ill = "none"))
suggest_merge(est)
#> Suggested merges (criterion: sigma_min)
#>  step merged new_label K sigma_min kappa   akn min_class_n confusion_share
#>     0   <NA>      <NA> 4    0.0221  45.4 38.50         467              NA
#>     1  b & c       b+c 3    0.8380   1.2  1.01         467           0.477
#>  p_homogeneity  pass
#>             NA FALSE
#>          0.483  TRUE
#> 
#> Mapping after the last step:
#>     b     c 
#> "b+c" "b+c" 
#> 
#> Suggestions only: a merge replaces two effects by one and is a data-driven model choice.
#> Apply it with merge_levels() and refit.
```
