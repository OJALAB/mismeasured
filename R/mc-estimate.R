# ---------------------------------------------------------------------------
# Estimated misclassification probabilities
#
# estimate_mc() turns a validation sample into estimates of the
# column-conditional misclassification matrix Pi[j, l] = P(Z_hat = j | Z = l),
# the latent prevalence pi and the predictive matrix
# W[j, l] = P(Z = l | Z_hat = j), with a sandwich covariance from their
# (design-weighted) estimating functions. The same estimating functions are
# stacked with a regression estimator's in mcglm() to propagate their
# uncertainty.
#
# Nuisance vector eta (K categories, baseline 0 implicit):
#   Pi[j, l], j = 1..K-1, l = 0..K-1:
#       validation unit: d 1{Z = l} (1{Z_hat = j} - Pi[j, l])
#   prevalence = "validation", Hajek: pi_l, l >= 1
#       validation unit: d (1{Z = l} - pi_l)
#   prevalence = "validation", HT: pi_l, l >= 1
#       validation unit: d 1{Z = l}; total minus N pi_l
#       (internal: -pi_l on every main unit; external: -(N / n_V) pi_l on
#       every validation unit)
#   prevalence = "em": pi_l, l >= 1
#       main unit: P(Z = l | Z_hat_i; Pi, pi) - pi_l (EM fixed point)
#   prevalence = "inverse": p_j, j >= 1 with pi = Pi^{-1} p
#       main unit: 1{Z_hat_i = j} - p_j
# d are design weights; main and internal validation rows are additionally
# multiplied by main-study frequency weights in sums and meats.
# ---------------------------------------------------------------------------

#' Control settings for estimated misclassification probabilities
#'
#' @param estimator Estimator of \eqn{\Pi}: \code{"mle"} (design-weighted
#'   column proportions), \code{"eb"} (empirical-Bayes shrinkage of each
#'   column towards a target, \eqn{\hat\Pi_{\cdot\ell} = (C_{\cdot\ell} +
#'   c\,T_{\cdot\ell}) / (n_\ell + c)}) or \code{"dirichlet"} (add
#'   \code{alpha} to every cell; shrinks towards the singular uniform
#'   matrix). Shrinkage helps with many categories and few audited units
#'   per true class. The covariance of \code{"eb"} is the delta method
#'   applied to the whole estimate, including its target and (with
#'   \code{concentration = "ml"}) its concentration, both estimated from
#'   the audit; treating them as fixed would give standard errors that go
#'   to zero as the estimate approaches the target. Shrinkage trades
#'   variance for bias towards the target, which the standard errors do not
#'   measure: intervals are centred on the shrunk estimate and cover the
#'   truth only when the target is close to it. When the target holds
#'   exactly the concentration is estimated at its upper bound about half
#'   the time (the estimate is then the target) and the delta method is an
#'   approximation. With a given \code{target_matrix} and the
#'   concentration at its upper bound nothing in the estimate varies with
#'   the audit, which did not tell \eqn{\Pi} from the target; the
#'   covariance reported is then that of the unshrunk estimate instead of
#'   zero (conservative when the target holds), in \code{estimate_mc()}
#'   and in every \code{mcglm()} method. \code{method = "il"} uses the
#'   shrinkage prior as a penalty and adds the sampling variation of its
#'   estimated target and concentration to its standard errors.
#' @param target Shrinkage target for \code{"eb"}: \code{"pooled"} (one
#'   accuracy for all classes, errors spread evenly), \code{"main"} (the
#'   same with the accuracy averaged over the main study's class shares,
#'   estimated by EM from its proxies, instead of the audit's; use it for
#'   an external audit whose class mix differs from the main study's),
#'   \code{"groups"}
#'   (separate rates for errors within and between \code{groups}, e.g. ISCO
#'   major groups), \code{"loglinear"} (Poisson quasi-independence model of
#'   the table with a diagonal and, with \code{groups}, a same-group term)
#'   or \code{"matrix"} (\code{target_matrix}). Ill-conditioned targets are
#'   refused.
#' @param groups Group of each category (in model order) for
#'   \code{target = "groups"} or \code{"loglinear"}.
#' @param target_matrix K x K column-stochastic target for
#'   \code{target = "matrix"}, e.g. a published confusion matrix.
#' @param concentration Prior concentration \eqn{c \ge 0} for
#'   \code{"eb"}, or \code{"ml"} (default) to maximise the
#'   Dirichlet-multinomial marginal likelihood.
#' @param alpha Pseudo-count per cell for \code{estimator = "dirichlet"}.
#' @param B Number of bootstrap replicates or posterior draws. 200 is
#'   enough for standard errors; percentile intervals
#'   (\code{confint(type = "percentile")}) need about 1000 for a small
#'   Monte Carlo error in their limits and warn below that.
#' @param seed Optional seed for \code{variance = "bootstrap"} or
#'   \code{"posterior"}; the global random-number state is restored
#'   afterwards.
#' @param bootstrap Replicates of \code{variance = "bootstrap"}:
#'   \code{"resample"} (default) draws the regression rows with replacement
#'   (an internal audit's units travel with their rows) and an external
#'   audit within its strata; \code{"frw"} (fractional random weights)
#'   keeps every unit and multiplies its weight by an Exp(1) draw scaled to
#'   mean 1 (within each stratum of an external audit), so that no
#'   replicate loses a rare class. Not available for an internal audit
#'   with design weights. A row with frequency weight \eqn{w} (also a 0/1
#'   row of a grouped binomial response) counts as \eqn{w} units: its
#'   fractional weight is a Gamma(\eqn{w}) draw, and \code{"resample"}
#'   draws \eqn{N = \sum w} units, i.e. Multinomial(\eqn{N, w/N}) counts
#'   for the rows.
#' @param prevalence Source of the latent prevalence \eqn{\pi}:
#'   \code{"validation"} (proportions of the true category in the
#'   validation sample; Hajek or Horvitz--Thompson as set in
#'   \code{\link{validation_sample}}), \code{"em"} (maximum likelihood from
#'   the main study's proxy frequencies given \eqn{\hat\Pi}; only
#'   \eqn{\Pi} is transported from the validation sample) or
#'   \code{"inverse"} (\eqn{\hat\Pi^{-1}\hat p}; errors if outside the
#'   simplex). \code{"validation"} suits an internal audit and an external
#'   one drawn from the main study's population. Use \code{"em"} for an
#'   external audit whose class shares differ from the main study's (label
#'   shift, e.g. an audit that over-samples rare classes without design
#'   weights): \code{"validation"} would then plug the audit's shares into
#'   the main study. With \code{method = "ec"}, \code{"em"} gives the
#'   two-step estimator that transports only \eqn{\Pi}. With a saturated
#'   \code{prevalence_formula} (factors only) the prevalence is estimated in
#'   each cell, and classes with prevalence 0 in a cell are fixed there;
#'   \code{\link[=confint.mc_estimate]{confint}()} of the estimate gives
#'   every class and cell an interval, one-sided for those at 0.
#' @param on_no_root What \code{\link{mcglm}} does when \code{"sub"},
#'   \code{"cs"} or \code{"cs_akn"} finds no root of its estimating
#'   equation (solver code above 2, typically because a class mean implied
#'   by \eqn{\Pi} lies outside the range of the outcome):
#'   \code{"warn"} (default) sets that method's estimates and covariance to
#'   \code{NA} and warns with a range test of the implied class means (see
#'   \code{\link{diagnose_mc}}); \code{"bound"} refits with the class means
#'   held inside the range of the outcome and warns; \code{"error"} stops.
#'   When the \code{mc()} term is the only covariate (one mean per class)
#'   the method's estimating equations, which are linear in the class means
#'   there, are solved by weighted least squares with the means bounded, as
#'   in the BCH method with constraints. With other covariates, the classes
#'   whose implied mean the range test places beyond the range are held at
#'   the bound on every row, and the other coefficients solve the method's
#'   equations by iterated GMM with the method's own optimal weight.
#'   Classes held at a bound get the mean \eqn{10^{-12}} (or
#'   \eqn{1 - 10^{-12}}) and \code{NA} standard errors for the coefficients
#'   that involve them; the other standard errors condition on which
#'   classes are at a bound. The status is in \code{fit$convergence}.
#'   \code{"bound"} acts as \code{"warn"} for an outcome without a bound,
#'   when the reference class (first level) is at the bound, or when the
#'   refit fails.
#' @param prevalence_prior Concentration \eqn{c \ge 0} of a Dirichlet prior
#'   on the prevalence of each cell of a factor \code{prevalence_formula},
#'   centred on the pooled prevalence \eqn{\bar\pi}: the estimate is the
#'   posterior mode, which adds \eqn{c\bar\pi_\ell} units of class
#'   \eqn{\ell} to each cell (\eqn{(n_k\hat\pi_{\ell k} + c\bar\pi_\ell) /
#'   (n_k + c)} for the audit's shares, \eqn{n_k} its units in cell
#'   \eqn{k}; the same pseudo-counts in the EM of \code{prevalence = "em"}).
#'   With \eqn{c > 0} a class seen in any cell has a positive prevalence in
#'   every cell, so no cell is fixed at 0, and the standard errors include
#'   the penalty (\eqn{\bar\pi} is treated as fixed). The default 0 gives
#'   the per-cell maximum likelihood; with a single cell the prior changes
#'   nothing.
#' @param misclass_prior Pseudo-units \eqn{c \ge 0} added to a
#'   \code{misclass_formula} model: for every true class, \eqn{c} units per
#'   coefficient spread over the distinct covariate patterns of the audit
#'   and the main study by their leverage (with factor covariates, \eqn{c}
#'   units in each cell), classified as the class's audited units are
#'   overall. The estimate maximises the likelihood plus their
#'   log-likelihood, a Dirichlet-type penalty that shrinks each cell
#'   towards the class's constant misclassification probabilities (with
#'   separate slopes and factor covariates, the column of a cell is
#'   \eqn{(n\hat\Pi + c\,u\,T) / (n + c\,u)}, \eqn{u} the mean weight of
#'   the class's audited units). With \eqn{c > 0} the fit stays finite when
#'   an error type never occurs at one level of a covariate (separation)
#'   or a level has no audited unit of a class, where maximum likelihood
#'   gives \code{NA} standard errors. The pseudo-units also count in the
#'   variance as if they had been observed, so such a cell keeps the
#'   uncertainty of \eqn{c} units. The default 0 gives maximum likelihood;
#'   \eqn{c = 1} is a light prior that changes interior fits little.
#'   Error types never seen in the audit stay fixed at 0.
#' @param il_feedback Whether the main study informs the misclassification
#'   probabilities in \code{method = "il"}: \code{1} (default) maximises
#'   the joint likelihood of the main study and the audit over all
#'   parameters; \code{0} estimates \eqn{\Pi} (or the misclassification
#'   model) from the audit alone and the outcome model and the prevalence
#'   from the main study given it, the two-step (three-step) estimator of
#'   latent-class analysis. The rows of an internal audit carry their
#'   design weights in the equations of \eqn{\Pi}, as in
#'   \code{\link{estimate_mc}}, so a declared design (strata, weights) is
#'   respected. With \code{0} a misspecified outcome model
#'   cannot distort \eqn{\Pi}; the standard errors cover both steps, and
#'   the fit reports a score test of whether the main study agrees with
#'   the audit's \eqn{\Pi} (\code{fit$transport_test}). The test is
#'   evaluated at the joint fit (the null hypothesis). It needs an outcome
#'   whose distribution separates the classes (a count or continuous
#'   outcome): with a 0/1 outcome the main study identifies \eqn{\Pi}
#'   only through the class prevalences, the test is conservative and has
#'   little power, and \code{mcglm()} warns. With fewer than about ten
#'   audited units of an error type its chi-squared approximation is
#'   rough (the test then rejects somewhat too often); both are noted in
#'   the printed test.
#' @param bound_solver Solver of the bounded least-squares problem of
#'   \code{on_no_root = "bound"}, used to find the classes at a bound:
#'   \code{"auto"} (default) uses \code{quadprog::solve.QP()} when the
#'   \pkg{quadprog} package is installed and \code{optim(method =
#'   "L-BFGS-B")} otherwise; \code{"lbfgsb"} and \code{"quadprog"} force
#'   one. The free class means are then solved exactly.
#' @param variance \code{"delta"} (default) propagates the estimation of
#'   the misclassification probabilities and the prevalence into the
#'   regression covariance through the stacked sandwich;
#'   \code{"conditional"} treats everything \code{estimate_mc()} estimated
#'   as known: the misclassification probabilities and, for the methods
#'   that use it (all but \code{"cs_akn"}), the prevalence; \code{"bootstrap"} resamples the regression rows (keeping
#'   internal-audit membership) and an external audit (within strata) and
#'   refits everything \code{B} times; \code{"posterior"} (external audits,
#'   constant prevalence) draws \eqn{\Pi} from its Dirichlet posterior
#'   (with \code{prevalence = "em"} or \code{"inverse"} also the
#'   main-study proxy shares, from theirs),
#'   refits with the draws treated as known and combines the conditional
#'   covariance and the between-draw spread as
#'   \eqn{\bar V + (1 + 1/B)\,\widehat{\mathrm{Var}}(\hat\psi^{(b)})}.
#'   For an audit with unequal design weights or strata the draws are a
#'   weighted Bayesian bootstrap with the same prior (each unit's Exp(1)
#'   draw times its design weight, scaled to mean 1 within strata), so
#'   their spread follows the design; the prevalence of a weighted audit
#'   without strata and with \code{estimator = "ht"} is drawn as the
#'   weighted totals over the frame size, so that the draws are centred on
#'   the Horvitz--Thompson estimate and have its variance. \code{"il"},
#'   \code{"bca"} and \code{"bcm"} keep their delta-method covariance.
#'   A replicate or draw in which \code{"sub"}, \code{"cs"} or
#'   \code{"cs_akn"} has no root is refitted with the class means held in
#'   the range of the outcome (whatever \code{on_no_root} says for the fit
#'   itself) and counted in \code{$replicates$no_root}, with a warning; a
#'   coefficient of a class held there is infinite in that replicate, so
#'   its replicate standard error is \code{NA}.
#' @param beta_equation Regression estimating equation for an internal
#'   validation sample. \code{"yi"}: validated rows contribute the score at
#'   their true category instead of the corrected score (Yi et al., 2019,
#'   eq. 23); valid when the corrected score keeps mean zero among the rows
#'   that were not validated, i.e. when selection into the validation
#'   sample depends only on \eqn{(\hat Z, x)} for \code{"sub"}, only on the
#'   observed \eqn{(Y, \hat Z, x)} for \code{"ec"}, and not on the proxy
#'   \eqn{\hat Z} for \code{"cs_akn"}. \code{"weighted"}: every row keeps
#'   the corrected score and validated rows add \eqn{d_i(S_i - U_i)}; valid
#'   for any known inclusion probabilities, less precise. \code{"auto"}
#'   (default) uses \code{"yi"} only for designs known to meet the
#'   method's condition: a simple random sample (every method) and
#'   \code{strata = "z_hat"} without user-supplied weights (\code{"sub"}
#'   and \code{"ec"}). It uses \code{"weighted"} otherwise: with
#'   user-supplied strata or design weights, which may depend on the
#'   response, and for \code{"cs_akn"} with a proxy-stratified sample.
#'   When user-supplied strata or weights depend only on the proxy and the
#'   model's covariates, \code{"yi"} can be requested for \code{"sub"} and
#'   \code{"ec"}. The equation used is in
#'   \code{fit$nuisance$<method>$beta_equation}.
#' @param kappa_max,sigma_min,min_class_n Diagnostic thresholds: the
#'   largest acceptable condition number and smallest acceptable singular
#'   value of \eqn{\hat\Pi}, and the smallest acceptable number of
#'   validation units per true category.
#' @param on_ill What to do when \code{\link{diagnose_mc}} flags a problem:
#'   \code{"warn"} (default), \code{"error"}, \code{"none"} or
#'   \code{"regularize"} (re-estimate \eqn{\Pi} with \code{estimator =
#'   "eb"}, target \code{"groups"} when \code{groups} is given and
#'   \code{"pooled"} otherwise, and warn). For \code{"cs_akn"} with rates
#'   that vary by observation, a near-singular per-row transform
#'   (\eqn{|1 - p_{01}(x_i) - p_{10}(x_i)|} below \code{sigma_min} for
#'   \eqn{K = 2}; for \eqn{K > 2}, the smallest singular value of
#'   \eqn{Q(x_i)} below \code{sigma_min} or its condition number above
#'   \code{kappa_max}) stops the fit under every setting except
#'   \code{"none"}.
#' @param em_maxit,em_tol Iteration limit and tolerance of the EM
#'   prevalence: for a constant prevalence, on the largest change in
#'   \eqn{\pi}; for a \code{prevalence_formula}, on the relative change in
#'   the log-likelihood of the EM that starts the joint solve (its
#'   convergence is in \code{$prevalence$em}).
#' @param covariate_check What to do when the covariate checks of
#'   \code{\link{mcglm}} reject a constant-probability assumption in an
#'   internal validation sample (\code{fit$covariate_tests}):
#'   \code{"warn"} (default), \code{"error"} or \code{"none"}.
#' @param misclass_slopes Covariate slopes of a \code{misclass_formula}
#'   for \eqn{K > 2}: \code{"shared"} (default) gives each error type
#'   \eqn{\ell \to j} its own intercept and shares the slopes among the
#'   errors of a true class, \eqn{K(K-1) + K(q-1)} coefficients for
#'   \eqn{q} columns, so covariates change how often class \eqn{\ell} is
#'   misclassified but not where its errors go; \code{"separate"} fits
#'   slopes per error type, \eqn{K(K-1)q} coefficients, and needs a large
#'   audit. The two are the same model for \eqn{K = 2}.
#' @return An object of class \code{"mc_control"}.
#' @seealso \code{\link{estimate_mc}}, \code{\link{mcglm}}
#' @export
control_mc <- function(estimator = c("mle", "eb", "dirichlet"),
                       prevalence = c("validation", "em", "inverse"),
                       variance = c("delta", "conditional", "bootstrap",
                                    "posterior"),
                       beta_equation = c("auto", "yi", "weighted"),
                       kappa_max = 100, sigma_min = 0.05, min_class_n = 10,
                       on_ill = c("warn", "error", "none", "regularize"),
                       on_no_root = c("warn", "bound", "error"),
                       bound_solver = c("auto", "lbfgsb", "quadprog"),
                       prevalence_prior = 0, misclass_prior = 0,
                       il_feedback = 1, em_maxit = 1000L, em_tol = 1e-10,
                       covariate_check = c("warn", "error", "none"),
                       misclass_slopes = c("shared", "separate"),
                       target = c("pooled", "main", "groups", "loglinear",
                                  "matrix"),
                       groups = NULL, target_matrix = NULL,
                       concentration = "ml", alpha = 0.5,
                       B = 200L, seed = NULL,
                       bootstrap = c("resample", "frw")) {
  estimator <- match.arg(estimator)
  target <- match.arg(target)
  if (!identical(concentration, "ml") &&
      (!is.numeric(concentration) || length(concentration) != 1L ||
       !is.finite(concentration) || concentration < 0))
    stop("concentration must be \"ml\" or one non-negative number.",
         call. = FALSE)
  if (target == "matrix" && estimator == "eb" && is.null(target_matrix))
    stop("target = 'matrix' needs target_matrix.", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || B < 2)
    stop("B must be at least 2.", call. = FALSE)
  num_ok <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) &&
    v >= 0
  if (!num_ok(kappa_max) || !num_ok(sigma_min) || !num_ok(min_class_n) ||
      !num_ok(em_maxit) || !num_ok(em_tol) || !num_ok(prevalence_prior) ||
      !num_ok(misclass_prior))
    stop("control_mc(): thresholds and EM settings must be single ",
         "non-negative numbers.", call. = FALSE)
  if (!is.numeric(il_feedback) || length(il_feedback) != 1L ||
      !il_feedback %in% c(0, 1))
    stop("control_mc(): il_feedback must be 0 or 1 (values in between ",
         "are not implemented).", call. = FALSE)
  prevalence <- match.arg(prevalence)
  structure(list(estimator = estimator,
                 prevalence = prevalence,
                 covariate_check = match.arg(covariate_check),
                 misclass_slopes = match.arg(misclass_slopes),
                 variance = match.arg(variance),
                 beta_equation = match.arg(beta_equation),
                 kappa_max = kappa_max, sigma_min = sigma_min,
                 min_class_n = min_class_n, on_ill = match.arg(on_ill),
                 on_no_root = match.arg(on_no_root),
                 bound_solver = match.arg(bound_solver),
                 prevalence_prior = prevalence_prior,
                 misclass_prior = misclass_prior,
                 il_feedback = il_feedback,
                 em_maxit = as.integer(em_maxit), em_tol = em_tol,
                 target = target, groups = groups,
                 target_matrix = target_matrix,
                 concentration = concentration, alpha = alpha,
                 B = as.integer(B), seed = seed,
                 bootstrap = match.arg(bootstrap)),
            class = "mc_control")
}

#' Estimate misclassification probabilities from a validation sample
#'
#' Estimates the misclassification matrix
#' \eqn{\Pi_{j\ell} = \Pr(\hat Z = j \mid Z = \ell)}, the latent prevalence
#' \eqn{\pi} and the predictive matrix
#' \eqn{W_{j\ell} = \Pr(Z = \ell \mid \hat Z = j)} from a validation sample,
#' using its design weights, and returns their sandwich covariance. The
#' result can be passed to \code{\link{mcglm}} through
#' \code{mc(z, estimate)} or \code{validation = estimate}, in which case
#' the uncertainty is propagated into the regression estimates.
#'
#' @details
#' \eqn{\hat\Pi} uses design-weighted column ratios
#' \eqn{\sum_V d_i 1\{\hat Z_i = j, Z_i = \ell\} / \sum_V d_i 1\{Z_i = \ell\}},
#' which are the same under the Hajek and Horvitz--Thompson estimators.
#' With \code{prevalence = "validation"} the prevalence is
#' \eqn{\sum_V d_i 1\{Z_i = \ell\}} divided by \eqn{\sum_V d_i} (Hajek) or
#' by the frame size \eqn{N} (HT). For an audit stratified by the proxy
#' (\code{strata = "z_hat"}) with weights \eqn{N_j / n_j}, the implied
#' \eqn{W} is the within-stratum proportion of each true category.
#' Covariances come from the stacked estimating functions. An external
#' sample with strata uses a stratum-centred, with-replacement meat. An
#' internal sample is the second phase of a two-phase design: with weights
#' that follow from the design (\eqn{N_h / n_h} within \code{strata}, or a
#' simple random subsample) its second-phase variance is that of drawing a
#' fixed number of units without replacement in each stratum, with the
#' finite-population factor \eqn{1 - n_h / N_h}; with user-supplied
#' \code{weights} the units are taken to be validated independently with
#' probabilities \eqn{1 / d_i} (Poisson sampling), for which the unit-level
#' meat is exact; it is conservative if such weights describe fixed stratum
#' sizes. The covariance propagated into \code{\link{mcglm}} for an
#' internal audit uses the same two-phase meat. Horvitz--Thompson
#' standard errors of an external sample with unequal \code{weights}
#' assume a fixed sample size (with-replacement approximation) by default;
#' if the sample size was random (every frame unit drawn independently)
#' they are too small unless the design is declared with
#' \code{validation_sample(sampling = "poisson")}, which adds the
#' variation of the realised size (the frame units that were not drawn).
#' The default Hajek estimator needs no such declaration.
#'
#' @param validation A \code{\link{validation_sample}} or the list form
#'   \code{list(z, z_hat)} / \code{list(z, index)}.
#' @param z_hat Main-study proxies (factor, character or integer codes
#'   \code{0, ..., K-1}). Required for internal validation and for
#'   \code{prevalence = "em"} or \code{"inverse"}; a factor also fixes the
#'   category labels and their order.
#' @param K Number of categories (default: from the labels).
#' @param levels Optional category labels in model order. Defaults to
#'   \code{levels(z_hat)} for a factor (sorted values for character),
#'   \code{"0", ..., "K-1"} for integer codes, and otherwise the audit's
#'   own labels. Use it so that the estimate matches the levels of the
#'   \code{mc()} variable when \code{z_hat} is not given.
#' @param main_weights Optional main-study frequency weights.
#' @param control A \code{\link{control_mc}} object.
#' @param misclass_formula Optional one-sided formula for misclassification
#'   that depends on covariates, \eqn{\Pr(\hat Z = j \mid Z = \ell, x)}:
#'   for each true class \eqn{\ell} a multinomial logit of the proxy with
#'   the correct classification as baseline, fitted on the validation rows
#'   with \eqn{Z = \ell} using their design weights. For \eqn{K = 2} these
#'   are logits of \eqn{p_{01}(x)} and \eqn{p_{10}(x)}; for \eqn{K > 2}
#'   the slopes are shared among the errors of a true class unless
#'   \code{control_mc(misclass_slopes = "separate")}. An error
#'   \eqn{\ell \to j} that no validation unit shows is a structural zero:
#'   its probability is fixed at 0 at every \eqn{x}, with a warning (and
#'   listed by \code{print()}); every true class needs correctly classified
#'   validation units. An error type that never occurs at one level of a
#'   covariate (separation) or a level without audited units of a class
#'   leaves maximum likelihood without finite estimates;
#'   \code{control_mc(misclass_prior = 1)} adds pseudo-units that keep the
#'   fit and its standard errors finite. \code{NULL} (default) estimates
#'   one matrix \eqn{\Pi}.
#' @param prevalence_formula Optional one-sided formula for a prevalence
#'   that depends on covariates, \eqn{\Pr(Z = \ell \mid x)}: a multinomial
#'   logit (binary logit for \eqn{K = 2}; Yi et al., 2019, Section 4.3),
#'   fitted on the validation sample (\code{prevalence = "validation"},
#'   design-weighted) or by maximum likelihood from the main study's proxies
#'   (\code{prevalence = "em"}). \code{NULL} (default) estimates one
#'   prevalence vector. Both models solve design-weighted estimating
#'   equations, so the Hajek and Horvitz--Thompson settings of
#'   \code{validation_sample()} give the same fit; without
#'   \code{prevalence_formula}, a \code{misclass_formula} fit uses the
#'   design-weighted (Hajek) prevalence.
#' @param data Main-study data frame with the variables of the formulas
#'   (rows aligned with \code{z_hat}). An external audit gives them in
#'   \code{validation_sample(data = )}.
#' @return An object of class \code{"mc_estimate"} with components
#'   \code{Pi}, \code{pi}, \code{W} (labelled by category), \code{K},
#'   \code{levels}, \code{eta} (free parameters), \code{vcov} (their
#'   covariance), \code{diagnostics}, the bound validation sample and the
#'   control settings. With a formula, \code{Pi} and \code{pi} are averages
#'   over the main-study rows (the validation rows without main-study
#'   data), \code{W} is \code{NULL}, and \code{prevalence$model} and
#'   \code{misclass$model} describe the models.
#' @references
#' Saerens, M., Latinne, P. and Decaestecker, C. (2002). Adjusting the
#' outputs of a classifier to new a priori probabilities: a simple
#' procedure. \emph{Neural Computation}, 14(1), 21--41.
#' \doi{10.1162/089976602753284446}.
#'
#' Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
#' regression analysis with covariate misclassification in main
#' study/validation study designs. \emph{The International Journal of
#' Biostatistics}, 15(1), 20170002. \doi{10.1515/ijb-2017-0002}.
#' @seealso \code{\link{validation_sample}}, \code{\link{diagnose_mc}},
#'   \code{\link{confint.mc_estimate}}, \code{\link{mcglm}}
#' @examples
#' set.seed(1)
#' z     <- rbinom(300, 1, 0.4)
#' z_hat <- ifelse(z == 1, rbinom(300, 1, 0.85), rbinom(300, 1, 0.1))
#' est <- estimate_mc(validation_sample(z, z_hat))
#' est
#' summary(est)
#'
#' # misclassification that depends on a covariate (external audit)
#' x1 <- rnorm(300)
#' z_hat2 <- ifelse(z == 1, rbinom(300, 1, plogis(1.5 + x1)),
#'                  rbinom(300, 1, plogis(-2 + x1)))
#' est_x <- estimate_mc(validation_sample(z, z_hat2,
#'                                        data = data.frame(x1 = x1)),
#'                      misclass_formula = ~ x1)
#' est_x
#' @export
estimate_mc <- function(validation, z_hat = NULL, K = NULL, levels = NULL,
                        main_weights = NULL, misclass_formula = NULL,
                        prevalence_formula = NULL, control = control_mc(),
                        data = NULL) {
  val <- as_validation_sample(validation)
  if (!inherits(control, "mc_control"))
    stop("control must be created by control_mc().", call. = FALSE)
  cats <- .mc_category_levels(val, z_hat, K, levels)
  .estimate_mc_codes(val, cats$z_hat, cats$levels, main_weights, control,
                     data = data, misclass_formula = misclass_formula,
                     prevalence_formula = prevalence_formula)
}

#' estimate_mc() on 0-based main-study codes and known category labels
#' @keywords internal
.estimate_mc_codes <- function(val, z_hat, levels, main_weights = NULL,
                               control = control_mc(), data = NULL,
                               misclass_formula = NULL,
                               prevalence_formula = NULL) {
  K <- length(levels)
  needs_main <- val$type == "internal" ||
    control$prevalence %in% c("em", "inverse") ||
    (control$estimator == "eb" && control$target == "main")
  if (needs_main && is.null(z_hat))
    stop("estimate_mc() needs the main-study proxies z_hat for internal ",
         "validation, for prevalence = 'em' or 'inverse' and for ",
         "target = 'main'.", call. = FALSE)
  if (!is.null(z_hat) && any(z_hat < 0L | z_hat >= K))
    stop("z_hat must be coded 0, ..., K-1 (K = ", K, ").", call. = FALSE)
  if (!is.null(main_weights) &&
      (length(main_weights) != length(z_hat) ||
       any(!is.finite(main_weights)) || any(main_weights <= 0)))
    stop("main_weights must be positive, one per main-study row.",
         call. = FALSE)
  .mc_check_formula(misclass_formula, "misclass_formula")
  .mc_check_formula(prevalence_formula, "prevalence_formula")
  has_mis  <- !is.null(misclass_formula)
  has_prev <- !is.null(prevalence_formula)
  rowwise  <- has_mis || has_prev
  if (rowwise && control$prevalence == "inverse")
    stop("prevalence = 'inverse' has no covariate-dependent version; use ",
         "control_mc(prevalence = 'validation') or 'em' with ",
         "misclass_formula or prevalence_formula.", call. = FALSE)
  if (has_mis) {
    if (control$estimator != "mle")
      stop("control_mc(estimator = '", control$estimator, "') shrinks a ",
           "constant misclassification matrix; use estimator = 'mle' with ",
           "misclass_formula.", call. = FALSE)
  }

  vb <- .mc_bind_validation(val, z_hat, K, main_weights, levels = levels)
  if (!rowwise) {
    nuis <- .mc_nuisance(vb, z_hat, K, control, main_weights)
    par <- nuis$map(nuis$eta)
    designs <- NULL
  } else {
    n_m <- if (is.null(z_hat)) NULL else length(z_hat)
    build <- function(f, what, need_v) {
      main <- NULL
      if (!is.null(data) || (!is.null(n_m) && !length(all.vars(f)))) {
        main <- .mc_model_design(f, data, what, n = n_m)
        if (!is.null(n_m) && nrow(main$x) != n_m)
          stop("estimate_mc(data = ) must have one row per main-study proxy.",
               call. = FALSE)
      } else if (needs_main) {
        .mc_model_design(f, NULL, what)          # informative error
      }
      v <- NULL
      cells_v <- NULL
      if (need_v) {
        if (vb$type == "internal") {
          v <- main[["x"]][vb$index, , drop = FALSE]
          if (!is.null(main$cells))
            cells_v <- lapply(main$cells, `[`, vb$index)
        } else {
          v <- .mc_model_design(f, val$data, what, n = vb$n,
                                terms = main$terms,
                                xlevels = main$xlevels)
          if (is.null(main)) main <- list(terms = v$terms,
                                          xlevels = v$xlevels)
          cells_v <- v$cells
          v <- v$x
        }
      }
      list(formula = f, terms = main[["terms"]], xlevels = main[["xlevels"]],
           main = main[["x"]], v = v, cells_main = main[["cells"]],
           cells_v = cells_v)
    }
    prev <- build(if (has_prev) prevalence_formula else ~ 1,
                  "prevalence_formula", control$prevalence == "validation")
    prev <- .mc_prev_cell_design(prev, control$prevalence)
    prev$cells_main <- prev$cells_v <- NULL
    mis <- if (has_mis) build(misclass_formula, "misclass_formula", TRUE)
    if (has_mis) mis$cells_main <- mis$cells_v <- NULL
    designs <- list(prev = prev, mis = mis)
    nuis <- .mc_nuisance_model(vb, z_hat, K, control, main_weights, prev,
                               mis, levels = levels)
    describe <- function(d) list(formula = d$formula, terms = d$terms,
                                 xlevels = d$xlevels,
                                 columns = colnames(if (is.null(d$main)) d$v
                                                    else d$main))
    nuis$prevalence$model <- if (has_prev) describe(prev)
    par <- .mc_average_par(nuis$map(nuis$eta), designs, K,
                           w_main = main_weights, w_v = vb$d * vb$w_v)
  }
  dimnames(par$Pi) <- list(z_hat = levels, z = levels)
  if (!is.null(par$W)) dimnames(par$W) <- list(z_hat = levels, z = levels)
  names(par$pi)    <- levels
  est <- c(par,
           list(K = K, levels = levels, eta = nuis$eta, vcov = nuis$vcov,
                map = nuis$map, rows = nuis$rows, score = nuis$score,
                A = nuis$A, shrinkage = nuis$shrinkage,
                meat_prior = nuis$meat_prior,
                blocks = nuis$blocks,
                prevalence = nuis$prevalence,
                misclass = list(model = if (has_mis)
                  c(describe(designs$mis),
                    list(slopes = if (nuis$mis_con$shared) "shared" else
                           "separate",
                         constraint = nuis$mis_con,
                         prior = nuis$mis_prior))),
                rowwise = rowwise, designs = designs, validation = vb,
                z_hat = if (needs_main) z_hat else NULL,
                main_weights = main_weights, control = control,
                main_dependent = needs_main))
  class(est) <- "mc_estimate"
  est$diagnostics <- diagnose_mc(est)
  if (control$on_ill == "regularize" && length(est$diagnostics$problems) &&
      control$estimator == "mle" && !has_mis) {
    reg <- control
    reg$estimator <- "eb"
    reg$target <- if (is.null(control$groups)) "pooled" else "groups"
    reg$on_ill <- "warn"
    warning("Estimated misclassification matrix: ",
            paste(est$diagnostics$problems, collapse = "; "),
            "; re-estimating with estimator = 'eb' (target = '", reg$target,
            "').", call. = FALSE)
    return(.estimate_mc_codes(val, z_hat, levels, main_weights, reg,
                              data = data,
                              prevalence_formula = prevalence_formula))
  }
  .mc_on_ill(est$diagnostics, control$on_ill)
  est
}

#' Average probabilities of a covariate-dependent estimate
#'
#' With a prevalence or misclassification model, reports
#' \eqn{\bar\pi_\ell} (the weighted mean of \eqn{\Pr(Z = \ell \mid x_i)})
#' and the marginal \eqn{\Pi_{j\ell} = \sum_i w_i \Pr(\hat Z = j \mid
#' Z = \ell, x_i) \Pr(Z = \ell \mid x_i) / \sum_i w_i \Pr(Z = \ell \mid
#' x_i)} over the main-study rows (\eqn{w_i}: main-study frequency
#' weights), or over the validation rows (\eqn{w_i}: design weights) when
#' the main-study covariates are not available.
#' @param w_main,w_v Weights of the main-study and validation rows
#'   (\code{NULL}: equal).
#' @keywords internal
.mc_average_par <- function(par, designs, K, w_main = NULL, w_v = NULL) {
  pr <- designs$prev
  ms <- designs$mis
  use_main <- !is.null(pr$main) && (is.null(ms) || !is.null(ms$main))
  P <- .mc_prev_probs(par$alpha, if (use_main) pr$main else pr$v)
  w <- if (use_main) w_main else w_v
  if (is.null(w)) w <- rep(1, nrow(P))
  if (!is.null(ms)) {
    V <- if (use_main) ms$main else ms$v
    Pi <- matrix(0, K, K)
    for (l in seq_len(K))
      Pi[, l] <- colSums(.mc_mis_probs(par$beta[[l]], V, l - 1L, K) *
                           (w * P[, l])) / sum(w * P[, l])
    par$Pi <- Pi
  }
  par$pi <- colSums(w * P) / sum(w)
  par$W <- NULL
  par
}

#' Nuisance estimates, estimating functions and covariance
#' @keywords internal
.mc_nuisance <- function(vb, z_hat, K, control, wt = NULL) {
  s <- K - 1L
  n_pi <- K * s
  prevalence <- control$prevalence
  internal <- vb$type == "internal"
  n_m <- if (is.null(z_hat)) 0L else length(z_hat)
  wt_m <- if (is.null(wt)) rep(1, n_m) else wt
  d <- vb$d
  dw <- d * vb$w_v
  Zv <- outer(vb$z, 0:s, "==") * 1
  Hv <- outer(vb$proxy, 0:s, "==") * 1
  Hm <- if (n_m) outer(z_hat, 0:s, "==") * 1 else NULL
  N_tot <- vb$N
  if (is.null(N_tot) && !is.null(vb$N_h))
    N_tot <- sum(tapply(vb$N_h, vb$strata, `[`, 1L), na.rm = TRUE)
  # Horvitz-Thompson prevalence of an external audit drawn by Poisson
  # sampling (validation_sample(sampling = "poisson")): the frame's N units
  # are the independent units, each contributing 1(drawn) d_i 1(Z_i = l) -
  # pi_l; the N - n that were not drawn contribute -pi_l (see rows()).
  poisson_ht <- !internal && identical(vb$sampling, "poisson") &&
    vb$estimator == "ht" && prevalence == "validation"

  # Pi uses design weights normalised to the number of validation units, so
  # that a shrinkage prior is weighed against the actual audit size.
  d_pi <- d * sum(vb$w_v) / sum(dw)
  C <- crossprod(Hv * (d_pi * vb$w_v), Zv)
  shrink <- .mc_shrink_setup(C, control, z_hat, wt)
  cc <- if (is.null(shrink)) 0 else shrink$c
  Tm <- if (is.null(shrink)) matrix(0, K, K) else shrink$T
  Pi_hat <- (C + cc * Tm) / rep(colSums(C) + cc, each = K)
  em_info <- NULL
  if (prevalence == "validation") {
    denom <- if (vb$estimator == "ht") N_tot else sum(dw)
    prev <- colSums(dw * Zv)[-1L] / denom
  } else if (prevalence == "em") {
    p_main <- colSums(wt_m * Hm) / sum(wt_m)
    em_info <- .mc_prevalence_em(p_main, Pi_hat, maxit = control$em_maxit,
                                 tol = control$em_tol)
    if (!em_info$converged)
      warning("The prevalence EM did not converge in ", em_info$iterations,
              " iterations (control_mc(em_maxit = )); the prevalence (",
              paste(signif(em_info$pi, 4), collapse = ", "),
              ") may not be the maximum-likelihood estimate.", call. = FALSE)
    prev <- em_info$pi[-1L]
  } else {
    prev <- (colSums(wt_m * Hm) / sum(wt_m))[-1L]
  }
  eta <- c(as.numeric(Pi_hat[-1L, , drop = FALSE]), prev)
  q <- length(eta)

  map <- function(eta) {
    eta <- unname(eta)
    P  <- matrix(eta[seq_len(n_pi)], s, K)
    Pi <- rbind(1 - colSums(P), P)
    pr <- eta[n_pi + seq_len(s)]
    pi <- if (prevalence == "inverse") {
      tryCatch(as.numeric(solve(Pi, c(1 - sum(pr), pr))),
               error = function(e)
                 stop("prevalence = 'inverse': the estimated Pi is singular.",
                      call. = FALSE))
    } else {
      c(1 - sum(pr), pr)
    }
    list(Pi = Pi, pi = pi, W = .mcglm_predictive_matrix(Pi, pi))
  }

  # Per-unit estimating-function rows at eta: m (main units, or NULL when
  # the main study does not enter) and v (validation units).
  rows <- function(eta) {
    pr <- map(eta)
    v <- matrix(0, vb$n, q)
    for (l in seq_len(K))
      v[, (l - 1L) * s + seq_len(s)] <- d_pi * Zv[, l] *
        (Hv[, -1L, drop = FALSE] - rep(pr$Pi[-1L, l], each = vb$n))
    pc <- n_pi + seq_len(s)
    m <- NULL
    if (prevalence == "validation") {
      if (vb$estimator == "hajek") {
        v[, pc] <- d * (Zv[, -1L, drop = FALSE] - rep(pr$pi[-1L], each = vb$n))
      } else if (internal) {
        # sum_V w d 1(Z = l) - N pi_l = 0, the total N spread over the main
        # units (N = sum(w) unless validation_sample(N =) says otherwise)
        v[, pc] <- d * Zv[, -1L, drop = FALSE]
        m <- matrix(0, n_m, q)
        m[, pc] <- -rep(N_tot / sum(wt_m) * pr$pi[-1L], each = n_m)
      } else if (poisson_ht) {
        v[, pc] <- d * Zv[, -1L, drop = FALSE] - rep(pr$pi[-1L], each = vb$n)
      } else {
        v[, pc] <- d * Zv[, -1L, drop = FALSE] -
          rep(N_tot / vb$n * pr$pi[-1L], each = vb$n)
      }
    } else if (prevalence == "em") {
      m <- matrix(0, n_m, q)
      m[, pc] <- pr$W[z_hat + 1L, -1L, drop = FALSE] -
        rep(pr$pi[-1L], each = n_m)
    } else {
      m <- matrix(0, n_m, q)
      m[, pc] <- Hm[, -1L, drop = FALSE] - rep(unname(eta[pc]), each = n_m)
    }
    list(m = m, v = v)
  }
  total <- function(eta) {
    r <- rows(eta)
    out <- colSums(vb$w_v * r$v)
    if (!is.null(r$m)) out <- out + colSums(wt_m * r$m)
    out[seq_len(n_pi)] <- out[seq_len(n_pi)] +
      .mc_shrink_penalty(map(eta)$Pi, cc, Tm)
    if (poisson_ht)    # the frame units that were not drawn
      out[n_pi + seq_len(s)] <- out[n_pi + seq_len(s)] -
        (N_tot - vb$n) * map(eta)$pi[-1L]
    out
  }
  A <- .mc_num_jacobian(total, eta)
  # rows for sandwiches; total() keeps the score rows
  rows_out <- .mc_shrink_wrap_rows(rows, eta, C, shrink, control, vb, d_pi,
                                   z_hat, wt_m, A, n_pi)
  # meat of the N - n frame units that were not drawn (rows (0, -pi))
  meat_frame <- NULL
  if (poisson_ht) {
    meat_frame <- matrix(0, q, q)
    pc <- n_pi + seq_len(s)
    meat_frame[pc, pc] <- max(N_tot - vb$n, 0) * tcrossprod(prev)
  }

  pi_hat <- map(eta)$pi
  if (prevalence == "inverse" &&
      (any(!is.finite(pi_hat)) || any(pi_hat <= 0 | pi_hat >= 1)))
    stop("prevalence = 'inverse': Pi^{-1} applied to the main-study proxy ",
         "frequencies gives prevalences (",
         paste(round(pi_hat, 4), collapse = ", "),
         ") outside (0, 1). Use prevalence = 'em'.", call. = FALSE)

  r <- rows_out(eta)
  B <- .mc_meat(r$m, r$v, vb, wt_m, n_m, phase2 = TRUE)
  if (!is.null(meat_frame)) B <- B + meat_frame
  V <- .mc_sandwich_or_na(A, B, "estimate_mc()")

  nms <- c(as.vector(outer(seq_len(s), 0:s,
                           function(j, l) sprintf("Pi[%d,%d]", j, l))),
           sprintf(if (prevalence == "inverse") "p_hat[%d]" else "pi[%d]",
                   seq_len(s)))
  names(eta) <- nms
  dimnames(V) <- list(nms, nms)
  list(eta = eta, map = map, rows = rows_out, score = total, A = A, vcov = V,
       shrinkage = shrink, meat_prior = meat_frame,
       blocks = list(Pi = seq_len(n_pi), prevalence = n_pi + seq_len(s)),
       prevalence = list(method = prevalence, em = em_info,
                         boundary = !is.null(em_info) && em_info$boundary))
}

#' Nuisance estimates with covariate-dependent probabilities
#'
#' Parameters, stored column-major:
#' \itemize{
#'   \item without a misclassification model, the free entries of \eqn{\Pi}
#'     (as in \code{.mc_nuisance}); with one, for each true class
#'     \eqn{\ell} the (K - 1) x q coefficients \eqn{\beta_\ell} of the logit
#'     of \eqn{\Pr(\hat Z = j \mid Z = \ell, x)} against
#'     \eqn{\hat Z = \ell}, with validation-unit estimating functions
#'     \eqn{d_i 1(Z_i = \ell)\{1(\hat Z_i = j) - \Pr(\hat Z = j \mid Z = \ell,
#'     x_i)\} x_i};
#'   \item the multinomial-logit coefficients \eqn{\alpha} ((K - 1) x q) of
#'     the prevalence (an intercept only without a prevalence model), with
#'     estimating functions, for \code{prevalence = "validation"},
#'     \eqn{d_i\{1(Z_i = \ell) - \pi_\ell(x_i)\} x_i} on validation units
#'     and, for \code{prevalence = "em"},
#'     \eqn{\{\Pr(Z = \ell \mid \hat Z_i, x_i) - \pi_\ell(x_i)\} x_i} on main
#'     units, the score of
#'     \eqn{\log \sum_\ell \Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)
#'     \pi_\ell(x_i)}.
#' }
#' Starting values come from \code{nnet::multinom} (EM with multinom
#' M-steps for \code{"em"}); Newton steps then solve the stacked equations.
#' @param prev,mis Designs from \code{.estimate_mc_codes}: lists with
#'   \code{main} and \code{v} (model matrices of the main-study and
#'   validation rows); \code{mis} is \code{NULL} without a
#'   misclassification model.
#' @param levels Category labels for messages.
#' @keywords internal
.mc_nuisance_model <- function(vb, z_hat, K, control, wt, prev, mis = NULL,
                               levels) {
  s <- K - 1L
  src <- control$prevalence
  n_m <- if (is.null(z_hat)) 0L else length(z_hat)
  wt_m <- if (is.null(wt)) rep(1, n_m) else wt
  d <- vb$d
  dw <- d * vb$w_v
  Zv <- outer(vb$z, 0:s, "==") * 1
  Hv <- outer(vb$proxy, 0:s, "==") * 1
  p_ref <- if (is.null(prev$main)) prev$v else prev$main
  q_w <- ncol(p_ref)
  n_alpha <- s * q_w
  has_mis <- !is.null(mis)
  q_m <- if (has_mis) ncol(mis$v) else 0L
  con <- NULL
  if (has_mis) {
    # Error types never seen in the audit are structural zeros; a class
    # with no correctly classified unit has no baseline and stops.
    zero <- lapply(seq_len(K) - 1L, function(l) {
      i <- vb$z == l
      seen <- tapply(dw[i], factor((vb$proxy[i] - l) %% K, levels = 0:s), sum)
      seen[is.na(seen)] <- 0
      if (seen[1L] <= 0)
        stop("misclass_formula: no validation unit with true category '",
             levels[l + 1L], "' is classified correctly; its ",
             "misclassification model cannot be estimated.", call. = FALSE)
      unname(seen[-1L] <= 0)
    })
    msg <- unlist(lapply(seq_len(K) - 1L, function(l) {
      j <- (which(zero[[l + 1L]]) + l) %% K
      if (length(j))
        sprintf("'%s' -> '%s'", levels[l + 1L], levels[j + 1L])
    }))
    if (length(msg))
      warning("misclass_formula: no validation unit has the error(s) ",
              paste(msg, collapse = ", "), " (true -> proxy); their ",
              "probabilities are fixed at 0.", call. = FALSE)
    con <- .mc_mis_constraint(colnames(mis$v), K, control$misclass_slopes,
                              zero)
  }
  n_pi <- if (has_mis) sum(con$m) else K * s
  # pseudo-units of control_mc(misclass_prior = c) (see mc-misprior.R)
  mprior <- if (has_mis)
    .mc_mis_prior_setup(control$misclass_prior, rbind(mis$v, mis$main),
                        vb$z, vb$proxy, dw, K)
  u_mis <- if (!is.null(mprior))
    .mc_mis_prior_unit(vb$z, dw, vb$w_v, K)

  # --- misclassification block: starting values ---
  shrink <- NULL
  cc <- 0
  Tm <- matrix(0, K, K)
  d_pi <- d * sum(vb$w_v) / sum(dw)
  if (has_mis) {
    beta0 <- lapply(seq_len(K) - 1L, function(l) {
      i <- vb$z == l
      m_l <- con$m[l + 1L]
      if (is.null(mprior) && sum(i) <= m_l)
        stop("misclass_formula: ", sum(i), " validation unit(s) with true ",
             "category '", levels[l + 1L], "' for ", m_l, " coefficients; ",
             "use control_mc(misclass_prior = 1) or fewer covariates.",
             call. = FALSE)
      .mc_mis_fit((vb$proxy[i] - l) %% K, mis$v[i, , drop = FALSE], dw[i], K,
                  con, l, prior = .mc_mis_prior_data(mprior, l, u_mis))
    })
    start_pi <- unlist(beta0)
    beta0 <- .mc_mis_beta(start_pi, con, K, q_m)
  } else {
    C <- crossprod(Hv * (d_pi * vb$w_v), Zv)
    shrink <- .mc_shrink_setup(C, control, z_hat, wt)
    cc <- if (is.null(shrink)) 0 else shrink$c
    Tm <- if (is.null(shrink)) matrix(0, K, K) else shrink$T
    Pi_hat <- (C + cc * Tm) / rep(colSums(C) + cc, each = K)
    start_pi <- as.numeric(Pi_hat[-1L, , drop = FALSE])
  }

  # P(Z_hat = z_hat_i | Z = l, x_i) for the main-study rows
  proxy_lik <- function(pr) {
    if (has_mis) .mc_mis_at(pr$beta, mis$main, z_hat, K)
    else pr$Pi[z_hat + 1L, , drop = FALSE]
  }
  pr0 <- if (has_mis) list(beta = beta0) else list(Pi = Pi_hat)

  # --- prevalence block: starting values ---
  # A saturated design (cell indicators) is solved cell by cell on the
  # probability scale: design-weighted class shares of the audit, or the
  # EM maximum likelihood with exact zeros. Classes with prevalence 0 in a
  # cell are fixed there and leave the free parameters; in each cell one
  # class (class 0 unless it is fixed) is 1 minus the others.
  em_iter <- NULL
  em_conv <- NULL
  cells <- prev$cells
  free <- NULL
  zero_cells <- NULL
  c_prior <- if (is.null(control$prevalence_prior)) 0 else
    control$prevalence_prior
  pi_bar <- NULL
  f_cell <- NULL
  if (!is.null(cells)) {
    if (src == "validation") {
      cnt <- crossprod(prev$v, dw * Zv)
      Pc <- cnt / rowSums(cnt)
      if (c_prior > 0) {
        # c pseudo-units per cell, on the scale of the design weights
        pi_bar <- colSums(cnt) / sum(cnt)
        f_cell <- rowSums(cnt) / colSums(prev$v * vb$w_v)
        Pc <- (cnt + outer(c_prior * f_cell, pi_bar)) /
          (rowSums(cnt) + c_prior * f_cell)
      }
    } else {
      L0 <- if (has_mis) proxy_lik(pr0)
      cell_lik <- function(i) {
        if (has_mis) return(list(L = L0[i, , drop = FALSE], w = wt_m[i]))
        n_j <- tapply(wt_m[i], factor(z_hat[i], levels = 0:s), sum)
        n_j[is.na(n_j)] <- 0
        list(L = Pi_hat, w = as.numeric(n_j))
      }
      if (c_prior > 0) {
        lk <- cell_lik(rep(TRUE, n_m))
        pi_bar <- .mc_cell_em(lk$L, lk$w)
        f_cell <- rep(1, q_w)
      }
      Pc <- t(vapply(seq_len(q_w), function(k) {
        lk <- cell_lik(prev$main[, k] == 1)
        if (c_prior > 0) .mc_cell_map_em(lk$L, lk$w, c_prior * pi_bar) else
          .mc_cell_em(lk$L, lk$w)
      }, numeric(K)))
    }
    zero <- matrix(Pc <= 0, q_w, K)
    dep <- apply(!zero, 1L, function(z) which(z)[1L])
    fr <- t(!zero)
    fr[cbind(dep, seq_len(q_w))] <- FALSE
    free <- fr[-1L, , drop = FALSE]
    pos <- which(rbind(FALSE, free))
    n_alpha <- sum(free)
    alpha <- t(Pc)[pos]
    if (any(zero)) {
      zi <- which(zero, arr.ind = TRUE)
      zi <- zi[order(zi[, 1L], zi[, 2L]), , drop = FALSE]
      zero_cells <- data.frame(class = levels[zi[, 2L]],
                               cell = cells$labels[zi[, 1L]],
                               stringsAsFactors = FALSE)
      warning(if (src == "validation")
                "prevalence: the validation sample has no unit of "
              else "prevalence: the maximum-likelihood prevalence is 0 for ",
              .mc_format_zero_cells(zero_cells), "; ",
              if (nrow(zero_cells) > 1L) "these are" else "it is",
              " fixed at 0.", call. = FALSE)
    }
  } else if (src == "validation") {
    alpha <- .mc_multinom(vb$z, prev$v, dw, K)
  } else {
    L0 <- proxy_lik(pr0)
    alpha <- .mc_multinom(z_hat, prev$main, wt_m, K)
    # The E step depends on a row only through its proxy likelihoods and
    # prevalence design: rows that share both are one row with their
    # summed weight (a main study of n rows has at most as many distinct
    # rows as proxy x covariate patterns).
    key <- do.call(paste, c(as.data.frame(cbind(L0, prev$main)),
                            sep = "\r"))
    grp <- match(key, key)
    first <- grp == seq_along(grp)
    L0a <- L0[first, , drop = FALSE]
    Xa <- prev$main[first, , drop = FALSE]
    wa <- as.numeric(rowsum(wt_m, grp, reorder = FALSE))
    n_a <- nrow(L0a)
    rows_big <- rep(seq_len(n_a), K)
    ll_old <- -Inf
    em_conv <- FALSE
    for (em_iter in seq_len(control$em_maxit)) {
      joint <- L0a * .mc_prev_probs(alpha, Xa)
      ll <- sum(wa * log(rowSums(joint)))
      if (abs(ll - ll_old) < control$em_tol * (1 + abs(ll))) {
        em_conv <- TRUE
        break
      }
      ll_old <- ll
      post <- joint / rowSums(joint)
      alpha <- .mc_multinom(rep(0:s, each = n_a),
                            Xa[rows_big, , drop = FALSE],
                            as.numeric(wa * post), K)
    }
  }
  i_free <- if (is.null(free)) seq_len(n_alpha) else which(as.vector(free))

  map <- function(eta) {
    eta <- unname(eta)
    if (has_mis) {
      beta <- .mc_mis_beta(eta[seq_len(n_pi)], con, K, q_m)
      Pi <- NULL
    } else {
      P  <- matrix(eta[seq_len(n_pi)], s, K)
      Pi <- rbind(1 - colSums(P), P)
      beta <- NULL
    }
    a <- eta[n_pi + seq_len(n_alpha)]
    if (is.null(cells)) {
      a <- matrix(a, s, q_w)
    } else {
      Pc <- matrix(0, K, q_w)
      Pc[pos] <- a
      Pc[cbind(dep, seq_len(q_w))] <- 1 - colSums(Pc)
      a <- structure(Pc, cells = TRUE)
    }
    list(Pi = Pi, beta = beta, alpha = a, pi = NULL, W = NULL)
  }
  # Estimating-function columns of the free prevalence parameters from the
  # residuals R (rows x (K - 1)) and the design W.
  prev_cols <- function(R, W) {
    out <- matrix(0, nrow(R), s * q_w)
    for (k in seq_len(q_w))
      out[, (k - 1L) * s + seq_len(s)] <- R * W[, k]
    out[, i_free, drop = FALSE]
  }

  rows <- function(eta) {
    pr <- map(eta)
    v <- matrix(0, vb$n, n_pi + n_alpha)
    if (has_mis) {
      v[, seq_len(n_pi)] <- .mc_mis_scores(pr$beta, mis$v, vb$proxy, d * Zv,
                                           con, K)
    } else {
      for (l in seq_len(K))
        v[, (l - 1L) * s + seq_len(s)] <- d_pi * Zv[, l] *
          (Hv[, -1L, drop = FALSE] - rep(pr$Pi[-1L, l], each = vb$n))
    }
    m <- NULL
    if (src == "validation") {
      R <- d * (Zv - .mc_prev_probs(pr$alpha, prev$v))[, -1L, drop = FALSE]
      v[, n_pi + seq_len(n_alpha)] <- prev_cols(R, prev$v)
    } else {
      P <- .mc_prev_probs(pr$alpha, prev$main)
      joint <- proxy_lik(pr) * P
      R <- (joint / rowSums(joint) - P)[, -1L, drop = FALSE]
      m <- matrix(0, n_m, n_pi + n_alpha)
      m[, n_pi + seq_len(n_alpha)] <- prev_cols(R, prev$main)
    }
    list(m = m, v = v)
  }
  # Dirichlet prior of the cell prevalences: c f_k (pi_bar - pi_k)
  prior_pen <- function(eta) {
    Pc <- unclass(map(eta)$alpha)
    attr(Pc, "cells") <- NULL
    pen <- c_prior * sweep(pi_bar - Pc, 2L, f_cell, `*`)
    as.vector(pen[-1L, , drop = FALSE])[i_free]
  }
  total <- function(eta) {
    r <- rows(eta)
    out <- colSums(vb$w_v * r$v)
    if (!is.null(r$m)) out <- out + colSums(wt_m * r$m)
    if (!is.null(pi_bar))
      out[n_pi + seq_len(n_alpha)] <- out[n_pi + seq_len(n_alpha)] +
        prior_pen(eta)
    if (!has_mis)
      out[seq_len(n_pi)] <- out[seq_len(n_pi)] +
        .mc_shrink_penalty(map(eta)$Pi, cc, Tm)
    if (!is.null(mprior))
      out[seq_len(n_pi)] <- out[seq_len(n_pi)] +
        .mc_mis_prior_score(map(eta)$beta, mprior, con, K, u_mis)
    out
  }
  eta <- c(start_pi, as.numeric(alpha))
  scale <- sum(vb$w_v) + sum(wt_m)
  sol <- nleqslv::nleqslv(eta, function(e) total(e) / scale,
                          jac = function(e) .mc_num_jacobian(total, e) / scale,
                          control = list(maxit = 100, ftol = 1e-12))
  if (sol$termcd > 2)
    warning("estimate_mc(): the ",
            if (has_mis) "misclassification or prevalence" else "prevalence",
            " model did not converge (termcd = ", sol$termcd, ").",
            call. = FALSE)
  eta <- sol$x
  if (has_mis && is.null(mprior)) {
    lp <- unlist(lapply(seq_len(K), function(l)
      mis$v[vb$z == l - 1L, , drop = FALSE] %*% t(map(eta)$beta[[l]])))
    if (length(lp) && max(abs(lp)) > 15)
      warning("estimate_mc(): the misclassification model predicts ",
              "probabilities within 3e-7 of 0 or 1 for some validation ",
              "units (separation); its estimates and standard errors are ",
              "unreliable. Use control_mc(misclass_prior = 1) or fewer ",
              "covariates in misclass_formula.", call. = FALSE)
  }
  if (is.null(cells) && q_w > 1L) {
    no_mle <- if (src == "validation")
      .mc_prev_no_mle(map(eta)$alpha, prev$v, vb$z, dw, levels) else
      .mc_prev_no_mle(map(eta)$alpha, prev$main, levels = levels)
    if (!is.null(no_mle))
      warning("estimate_mc(): the prevalence model has no maximum ",
              "likelihood estimate: ", no_mle, ". There the class's logit ",
              "runs off to minus infinity, so its coefficients and standard ",
              "errors are meaningless. A prevalence_formula with factors ",
              "only fixes such cells at 0 (and confint() gives them ",
              "intervals); otherwise drop or merge the levels.",
              call. = FALSE)
  }
  A <- .mc_num_jacobian(total, eta)
  # rows for sandwiches; total() keeps the score rows
  rows_out <- if (has_mis) rows else
    .mc_shrink_wrap_rows(rows, eta, C, shrink, control, vb, d_pi, z_hat,
                         wt_m, A, n_pi)
  r <- rows_out(eta)
  B <- .mc_meat(r$m, r$v, vb, wt_m, n_m, phase2 = TRUE)
  meat_prior <- NULL
  if (!is.null(mprior)) {
    meat_prior <- matrix(0, length(eta), length(eta))
    meat_prior[seq_len(n_pi), seq_len(n_pi)] <-
      .mc_mis_prior_info(map(eta)$beta, mprior, con, K, u_mis^2)
    B <- B + meat_prior
  }
  V <- .mc_sandwich_or_na(A, B, "estimate_mc()")

  cols_w <- colnames(p_ref)   # model matrices: always named
  nms_pi <- if (has_mis) {
    cols_m <- colnames(mis$v)
    unlist(lapply(seq_len(K) - 1L, function(l) {
      obs <- which(!con$zero[[l + 1L]])
      if (!length(obs)) return(character(0))
      if (!con$shared)
        return(as.vector(outer(obs, cols_m, function(c, k)
          sprintf("Pi[%d,%d]:%s", (c + l) %% K, l, k))))
      c(sprintf("Pi[%d,%d]:%s", (obs + l) %% K, l, cols_m[con$icol]),
        sprintf("Pi[err,%d]:%s", l, cols_m[-con$icol]))
    }))
  } else {
    as.vector(outer(seq_len(s), 0:s,
                    function(j, l) sprintf("Pi[%d,%d]", j, l)))
  }
  nms_alpha <- if (is.null(cells)) {
    as.vector(outer(seq_len(s), cols_w,
                    function(l, k) sprintf("alpha[%d,%s]", l, k)))
  } else if (q_w == 1L) {
    sprintf("pi[%d]", seq_len(s))
  } else {
    as.vector(outer(seq_len(s), cells$labels,
                    function(l, k) sprintf("pi[%d,%s]", l, k)))
  }
  nms <- c(nms_pi, nms_alpha[i_free])
  names(eta) <- nms
  dimnames(V) <- list(nms, nms)
  list(eta = eta, map = map, rows = rows_out, score = total, A = A, vcov = V,
       shrinkage = shrink, meat_prior = meat_prior,
       mis_prior = if (!is.null(mprior)) c(mprior, list(u = u_mis)),
       blocks = list(Pi = seq_len(n_pi), prevalence = n_pi + seq_len(n_alpha)),
       mis_con = if (has_mis) con,
       prevalence = list(method = src,
                         em = list(iterations = em_iter,
                                   converged = em_conv),
                         boundary = FALSE, zero = zero_cells,
                         prior = if (!is.null(pi_bar))
                           list(c = c_prior, pi_bar = pi_bar)))
}

#' Estimating-function rows with an estimated shrinkage target
#'
#' For \code{estimator = "eb"} replaces the \eqn{\Pi} block of the rows at
#' the estimate by those of \code{.mc_shrink_rows}, so that every sandwich
#' built from \code{rows()} and the Jacobian \code{A} (the estimate's own
#' covariance and the stacked covariances of \code{\link{mcglm}}) includes
#' the estimation of the target and of the concentration. The score
#' (\code{total}) and its Jacobian are unchanged. Other estimators keep
#' their rows.
#' @param rows \code{function(eta)} returning \code{m} and \code{v}.
#' @param eta Estimate.
#' @param A Jacobian of the stacked score at \code{eta}.
#' @param n_pi Number of free \eqn{\Pi} parameters (the first block).
#' @inheritParams .mc_shrink_rows
#' @return \code{function(eta)}.
#' @keywords internal
.mc_shrink_wrap_rows <- function(rows, eta, C, shrink, control, vb, d_pi,
                                 z_hat, wt_m, A, n_pi) {
  if (is.null(shrink) || !identical(shrink$estimator, "eb")) return(rows)
  # a given target and a given concentration: nothing is estimated and the
  # penalised estimating equations are the whole story
  if (identical(shrink$target, "matrix") &&
      identical(shrink$c_boundary, "fixed")) return(rows)
  i_pi <- seq_len(n_pi)
  adj <- .mc_shrink_rows(C, shrink, control, vb, d_pi, z_hat, wt_m,
                         A[i_pi, i_pi, drop = FALSE])
  r0 <- rows(eta)
  dv <- adj$v - r0$v[, i_pi, drop = FALSE]
  q <- ncol(r0$v)
  function(eta) {
    r <- rows(eta)
    r$v[, i_pi] <- r$v[, i_pi, drop = FALSE] + dv
    if (!is.null(adj$m)) {
      if (is.null(r$m)) r$m <- matrix(0, nrow(adj$m), q)
      r$m[, i_pi] <- r$m[, i_pi, drop = FALSE] + adj$m
    }
    r
  }
}

#' Sandwich covariance, or NA with a warning when the bread is singular
#'
#' A singular bread arises at a boundary prevalence (EM) or with an empty
#' cell, where the delta-method covariance is not defined.
#' @keywords internal
.mc_sandwich_or_na <- function(A, B, label) {
  A_inv <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(A_inv)) {
    warning(label, ": the stacked estimating equations have a singular ",
            "Jacobian (e.g. a prevalence on the boundary); covariances are ",
            "set to NA.", call. = FALSE)
    return(matrix(NA_real_, nrow(B), ncol(B)))
  }
  A_inv %*% B %*% t(A_inv)
}

#' Central-difference Jacobian of a vector function
#' @keywords internal
.mc_num_jacobian <- function(f, x, h = 1e-6) {
  f0 <- f(x)
  J <- vapply(seq_along(x), function(k) {
    e <- replace(numeric(length(x)), k, h)
    (f(x + e) - f(x - e)) / (2 * h)
  }, numeric(length(f0)))
  matrix(J, length(f0), length(x))
}

#' Meat of a stacked sandwich over main and validation units
#'
#' @param G_m Rows of main-study units (n x k) or \code{NULL}.
#' @param G_v Rows of validation units (n_V x k).
#' @param vb Bound validation sample.
#' @param wt_m Main-study frequency weights.
#' @param n_m Number of main-study rows.
#' @param phase2 For an internal sample: whether \code{G_v} is everything
#'   in a unit's row that depends on its being validated (\code{G_m} is
#'   then what the unit contributes whether validated or not). If so, and
#'   the design weights follow from the design (\eqn{N_h / n_h} within
#'   strata, \eqn{N / n} for a simple random subsample), the second-phase
#'   variance is that of sampling a fixed number of units without
#'   replacement in each stratum; see Details.
#' @details Internal validation rows are added to their main-study unit
#'   (one unit, one row) and the meat is the frequency-weighted sum of
#'   outer products. This is the two-phase variance when units are
#'   validated independently (Poisson sampling with the inclusion
#'   probabilities \eqn{1 / d_i}): the first-phase variance plus
#'   \eqn{\sum_V (1 - 1/d_i) v_i v_i^\top}. When a fixed number
#'   \eqn{n_h} of the \eqn{N_h} units of a stratum is validated, the
#'   second-phase variance is \eqn{\sum_h (1 - n_h/N_h)\sum_{V_h}
#'   (v_i - \bar v_h)(v_i - \bar v_h)^\top} instead, so with
#'   \code{phase2 = TRUE} the meat is reduced by \eqn{\sum_h (1 - n_h/N_h)
#'   n_h \bar v_h \bar v_h^\top}. The two agree when the validation rows
#'   have mean zero in every stratum (ratio estimators under simple random
#'   subsampling); the unit-level meat overstates the variance when the
#'   stratum means differ, as they do for an audit stratified on the
#'   proxy. For an external sample the validation part is added
#'   separately: stratum-centred with factor \eqn{n_h/(n_h - 1)} when
#'   strata are given, the plain sum of outer products otherwise.
#' @keywords internal
.mc_meat <- function(G_m, G_v, vb, wt_m, n_m, phase2 = FALSE) {
  k <- ncol(G_v)
  if (vb$type == "internal") {
    G <- if (is.null(G_m)) matrix(0, n_m, k) else G_m
    G[vb$index, ] <- G[vb$index, , drop = FALSE] + G_v
    B <- crossprod(G * wt_m, G)
    if (phase2) B <- .mc_meat_phase2(B, G_v, vb)
    return(B)
  }
  B <- if (is.null(G_m)) matrix(0, k, k) else crossprod(G_m * wt_m, G_m)
  if (is.null(vb$strata)) return(B + crossprod(G_v * vb$w_v, G_v))
  for (h in levels(droplevels(vb$strata))) {
    Gh <- G_v[vb$strata == h, , drop = FALSE]
    nh <- nrow(Gh)
    if (nh > 1L) {
      Gc <- sweep(Gh, 2, colMeans(Gh))
      B <- B + nh / (nh - 1) * crossprod(Gc)
    } else {
      B <- B + crossprod(Gh)
    }
  }
  B
}

#' Second-phase correction of the meat of an internal validation sample
#'
#' Subtracts \eqn{\sum_h (1 - n_h/N_h) n_h \bar v_h \bar v_h^\top} from the
#' unit-level meat when the design weights are \eqn{N_h / n_h} (strata, or
#' one stratum for a simple random subsample); see \code{.mc_meat}. User
#' design weights describe unit-level inclusion probabilities, for which the
#' unit-level (Poisson-sampling) meat is kept. The uncorrected meat is
#' returned if the corrected one is not positive semi-definite.
#' @param B Unit-level meat.
#' @param G_v Rows of the validation units.
#' @param vb Bound validation sample.
#' @keywords internal
.mc_meat_phase2 <- function(B, G_v, vb) {
  if (isTRUE(vb$user_weights) || !length(vb$d) || any(!is.finite(vb$d)))
    return(B)
  strata <- if (is.null(vb$strata)) factor(rep("all", vb$n)) else
    droplevels(vb$strata)
  w <- vb$w_v
  D <- matrix(0, ncol(G_v), ncol(G_v))
  for (h in levels(strata)) {
    i <- strata == h
    nh <- sum(w[i])
    # sampling fraction n_h / N_h = 1 / d (d is constant within a stratum)
    f <- min(1, 1 / mean(vb$d[i]))
    if (f >= 1) next
    vbar <- colSums(G_v[i, , drop = FALSE] * w[i]) / nh
    D <- D + (1 - f) * nh * tcrossprod(vbar)
  }
  if (!any(D != 0)) return(B)
  Bc <- B - D
  ev <- eigen((Bc + t(Bc)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(ev)) || min(ev) < -1e-8 * max(abs(ev), 1e-300)) return(B)
  Bc
}

#' @export
print.mc_estimate <- function(x, digits = 4L, ...) {
  vb <- x$validation
  cat(sprintf("Estimated misclassification (K = %d) from an %s validation sample (n = %d)\n",
              x$K, vb$type, vb$n))
  cat(sprintf("Prevalence: %s; estimator: %s%s\n", x$prevalence$method,
              if (vb$estimator == "ht") "Horvitz-Thompson" else "Hajek",
              if (vb$user_weights) ", design weights" else ""))
  if (!is.null(x$shrinkage))
    cat(sprintf("Shrinkage: %s towards the %s target, concentration c = %.4g\n",
                x$shrinkage$estimator, x$shrinkage$target, x$shrinkage$c))
  if (is.null(x$misclass$model)) {
    cat("\nPi = P(z_hat = row | z = column):\n")
  } else {
    cat("\nMisclassification model ", deparse(x$misclass$model$formula),
        if (identical(x$misclass$model$slopes, "shared"))
          " (slopes shared within each true class)",
        "; average Pi = P(z_hat = row | z = column):\n", sep = "")
  }
  print(round(x$Pi, digits))
  if (!is.null(x$misclass$model$prior))
    cat(sprintf(paste0("Prior: %g pseudo-unit(s) per coefficient (per cell ",
                       "with factors) and true class, classified as the ",
                       "class's audited units\n"),
                x$misclass$model$prior$c))
  zero <- x$misclass$model$constraint$zero
  if (any(unlist(zero))) {
    lev <- rownames(x$Pi)
    K <- length(lev)
    fixed <- unlist(lapply(seq_len(K) - 1L, function(l) {
      j <- (which(zero[[l + 1L]]) + l) %% K
      if (length(j)) sprintf("%s -> %s", lev[l + 1L], lev[j + 1L])
    }))
    cat("Fixed at 0 (not seen in the audit; true -> proxy): ",
        paste(fixed, collapse = ", "), "\n", sep = "")
  }
  if (is.null(x$prevalence$model)) {
    cat("\nLatent prevalence pi:\n")
  } else {
    cat("\nPrevalence model ", deparse(x$prevalence$model$formula),
        "; average latent prevalence:\n", sep = "")
  }
  print(round(x$pi, digits))
  if (!is.null(x$prevalence$zero))
    cat("Prevalence fixed at 0: ", .mc_format_zero_cells(x$prevalence$zero),
        "\n", sep = "")
  if (length(x$diagnostics$problems))
    cat("\nDiagnostics:", paste(x$diagnostics$problems, collapse = "; "), "\n")
  invisible(x)
}

#' @export
summary.mc_estimate <- function(object, ...) {
  se <- sqrt(pmax(diag(object$vcov), 0))
  tab <- cbind(Estimate = object$eta, `Std. Error` = se)
  structure(list(coefficients = tab, diagnostics = object$diagnostics,
                 estimate = object),
            class = "summary.mc_estimate")
}

#' @export
print.summary.mc_estimate <- function(x, digits = 4L, ...) {
  print(x$estimate, digits = digits)
  cat(sprintf("\nFree parameters (indices are 0-based codes of %s; row/category 0 implied):\n",
              paste(x$estimate$levels, collapse = ", ")))
  print(round(x$coefficients, digits))
  cat("\n")
  print(x$diagnostics)
  invisible(x)
}

#' @export
vcov.mc_estimate <- function(object, ...) object$vcov
