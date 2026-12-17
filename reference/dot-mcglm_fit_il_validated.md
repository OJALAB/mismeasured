# Induced likelihood with a validation sample (joint estimation)

Maximises the joint (pseudo-)likelihood of the main study and the
validation sample over \\(\psi, \tau, \Pi, \pi)\\:

- main-study rows: \\\log \sum\_\ell \Pi\_{\hat z_i \ell} \pi\_\ell
  f(y_i \mid \ell, x_i)\\;

- internal validation rows: the complete-data \\\log f(y_i \mid z_i,
  x_i) + \log \Pi\_{\hat z_i z_i} + \log \pi\_{z_i}\\ (valid whenever
  selection into the audit depends only on observed \\(y, \hat z, x)\\;
  design weights are not needed);

- external validation units: \\\tilde d_v \\\log \Pi\_{\hat z_v z_v} +
  \log \pi\_{z_v}\\\\, without the prevalence term for
  `prevalence = "em"` (only \\\Pi\\ transported), with design weights
  normalised to sum to \\n_V\\.

Fitted by EM (closed-form M-steps for \\\Pi, \pi\\) followed by Newton
steps; inference by the sandwich over units in the logit parametrisation
of \\(\Pi, \pi)\\.

## Usage

``` r
.mcglm_fit_il_validated(
  psi_naive,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  est,
  wt = NULL,
  control = control_mc()
)
```
