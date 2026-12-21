#' Bias-Corrected GLM Estimation with Misclassified Covariates
#'
#' Fits a GLM in which one covariate is observed through a misclassified
#' proxy and applies the bias-correction estimators of Battaglia,
#' Christensen, Hansen and Sacher (2025) and Yi, Yan, Liao and Spiegelman
#' (2019). The estimators are \emph{naive} (uncorrected proxy-score),
#' \emph{BCA} (additive bias correction), \emph{BCM} (multiplicative bias
#' correction), \emph{CS} (drift-corrected score), \emph{CS-AKN}
#' (Akazawa--Kinukawa--Nakamura corrected score), \emph{SUB} (subtraction
#' correction, the default corrected estimator), \emph{EC} (expectation
#' correction), \emph{IL} (induced likelihood) and \emph{one-step} (joint
#' mixture likelihood via \pkg{RTMB}). Both binary and multicategory latent
#' regressors are supported. Misclassification probabilities are either
#' supplied or, for SUB, EC, IL and CS-AKN, estimated from an internal or
#' external validation sample (argument \code{validation}; see
#' \code{vignette("validation", "mismeasured")}).
#'
#' @section Model and notation:
#' Let \eqn{Y_i} denote a scalar response, \eqn{x_i \in \mathbb{R}^r} a
#' vector of cleanly observed covariates (typically including an
#' intercept), and \eqn{Z_i \in \{0, 1, \dots, K-1\}} a latent categorical
#' regressor that is observed only through a proxy \eqn{\hat Z_i}.
#' For the binary case (\eqn{K = 2}) we let
#' \eqn{\xi_i = (Z_i, x_i^\top)^\top} and
#' \eqn{\hat\xi_i = (\hat Z_i, x_i^\top)^\top}; for \eqn{K > 2},
#' \eqn{Z_i} is dummy-encoded with baseline category 0 and
#' \eqn{\xi_i = (d_i^\top, x_i^\top)^\top}.
#' The parameter is \eqn{\psi = (\gamma^\top, \alpha^\top)^\top}, where
#' \eqn{\gamma \in \mathbb{R}^{K-1}} are the coefficients on the
#' (dummy-coded) latent regressor and \eqn{\alpha \in \mathbb{R}^r}
#' the coefficients on \eqn{x_i}. The conditional mean is
#' \eqn{E[Y_i | Z_i, x_i] = \mu(\psi^\top \xi_i)} for
#' \eqn{\mu = g^{-1}} the inverse canonical link.
#'
#' \emph{Misclassification mechanism.}
#' For \eqn{K = 2}, the mechanism is summarized by the false-positive
#' rate \eqn{p_{01} = \Pr(\hat Z = 1 \mid Z = 0)}, the false-negative
#' rate \eqn{p_{10} = \Pr(\hat Z = 0 \mid Z = 1)} and the prevalence
#' \eqn{\pi = \Pr(Z = 1)}. For \eqn{K > 2}, by the \eqn{K \times K}
#' matrix \eqn{\Pi_{j\ell} = \Pr(\hat Z = j - 1 \mid Z = \ell - 1)}
#' (column-stochastic) and the prevalence vector
#' \eqn{(\pi_0, \dots, \pi_{K-1})}. Misclassification is assumed
#' nondifferential: \eqn{\hat Z \perp\!\!\!\perp (Y, x) \mid Z}.
#'
#' \emph{Prevalence and covariates.} BCA, BCM, CS, SUB, EC and IL use
#' \eqn{\Pr(Z = \ell)} and assume that \eqn{Z} is independent of \eqn{x};
#' when the latent category depends on the covariates they are biased (Yi
#' et al., 2019, Sections 3.5 and 4.3). All methods, CS-AKN included,
#' also assume misclassification probabilities that do not depend on
#' \eqn{x}. With a validation sample, \code{prevalence_formula} and
#' \code{misclass_formula} model both on covariates (see
#' \emph{Covariate-dependent misclassification}); with known
#' probabilities, \code{p01}, \code{p10} and \code{pi_z} can be given per
#' observation. For an internal validation sample, \code{mcglm} tests both
#' assumptions in the audit (\code{$covariate_tests}) and warns when
#' \eqn{p < 0.01}; see \code{\link{control_mc}(covariate_check = )}.
#'
#' \emph{Estimators.}
#' Let \eqn{\hat\psi} solve the proxy score
#' \eqn{\hat U_n(\psi) = n^{-1} \sum_i \hat\xi_i \{Y_i - \mu(\psi^\top \hat\xi_i)\} = 0}
#' (this is the naive GLM estimator). Define the per-observation drift
#' \eqn{m_i(\psi) = (-c_1 \delta_i(\psi),\, -c_2 \delta_i(\psi)\, x_i)^\top}
#' with \eqn{\delta_i(\psi) = \mu(\gamma + \alpha^\top x_i) - \mu(\alpha^\top x_i)},
#' \eqn{c_1 = p_{01}(1 - \pi)} and
#' \eqn{c_2 = p_{01}(1 - \pi) - p_{10} \pi}, and let
#' \eqn{\hat I(\psi) = n^{-1} \sum_i \dot\mu(\psi^\top \hat\xi_i) \hat\xi_i \hat\xi_i^\top}
#' and \eqn{\hat M(\psi) = \partial \hat m / \partial \psi^\top}. Then:
#'
#' \describe{
#'   \item{BCA:}{\eqn{\hat\psi_{\mathrm{bca}} = \hat\psi - \hat I(\hat\psi)^{-1} \hat m(\hat\psi)}}
#'   \item{BCM:}{\eqn{\hat\psi_{\mathrm{bcm}} = \hat\psi - (\hat I(\hat\psi) + \hat M(\hat\psi))^{-1} \hat m(\hat\psi)}}
#'   \item{CS:}{solves \eqn{n^{-1} \sum_i \phi_i(\psi) = 0} with
#'     \eqn{\phi_i(\psi) = \hat\xi_i \{Y_i - \mu(\psi^\top \hat\xi_i)\} - m_i(\psi)}}
#'   \item{SUB:}{solves \eqn{n^{-1} \sum_i \hat\xi_i \{Y_i - \nu_i(\psi)\} = 0}
#'     with \eqn{\nu_i(\psi) = \sum_\ell \Pr(Z = \ell \mid \hat Z_i)\,
#'     \mu(\gamma_\ell + \alpha^\top x_i)}. Since
#'     \eqn{m_i(\psi) = E_\psi[\hat\xi_i\{Y_i - \mu(\psi^\top\hat\xi_i)\} \mid x_i]},
#'     CS subtracts the conditional expectation of the naive score given
#'     \eqn{x_i}, whereas SUB subtracts it given \eqn{(\hat Z_i, x_i)};
#'     both have the same Jacobian and SUB has the smaller middle matrix,
#'     so SUB is at least as efficient as CS when the probabilities are
#'     known. (This comparison is the package's: Yi et al., 2019, Section
#'     3.5, compare SUB with their corrected score, which is CS_AKN, and
#'     find SUB the more efficient in a logistic model with known
#'     probabilities.)}
#'   \item{EC:}{solves \eqn{\sum_i \sum_\ell \omega_{i\ell}(\psi)\,
#'     S_{i\ell}(\psi) = 0}, the posterior mean of the complete-data score
#'     \eqn{S_{i\ell}} at \eqn{Z_i = \ell}, with weights
#'     \eqn{\omega_{i\ell} \propto \Pr(Z = \ell \mid \hat Z_i)\,
#'     f(Y_i \mid Z = \ell, x_i; \psi)} (Yi et al., 2019, Section 3.3). It
#'     uses the full response distribution (Poisson, Bernoulli, or normal
#'     with a jointly estimated \eqn{\sigma}).}
#'   \item{IL:}{maximises the induced likelihood
#'     \eqn{\prod_i \sum_\ell \Pr(Z = \ell \mid \hat Z_i)\,
#'     f(Y_i \mid Z = \ell, x_i; \psi)}. Its score is the EC estimating
#'     function, so with known probabilities EC and IL coincide (and equal
#'     one-step with \code{fix_omega = TRUE}); they are the efficient
#'     estimators for a correctly specified response distribution. They
#'     assume that distribution within every class (one \eqn{\sigma} for
#'     all classes in the Gaussian case) and are inconsistent when it is
#'     wrong, e.g. for overdispersed counts fitted as Poisson or skewed or
#'     heteroscedastic errors; SUB and CS_AKN need only the mean model.
#'     With a
#'     validation sample, EC plugs in the estimated probabilities while IL
#'     estimates them jointly with \eqn{\psi} from the main study and the
#'     validation sample (Yi et al., 2019, Section 4.1).}
#'   \item{one-step:}{maximizes the integrated mixture likelihood
#'     \eqn{\prod_i \sum_\ell \pi_\ell\, \Pi_{\hat z_i+1, \ell+1}\, f(Y_i \mid Z = \ell, \psi)}
#'     by automatic differentiation (\pkg{RTMB}).}
#' }
#'
#' Multicategory analogues replace \eqn{(p_{01}, p_{10}, \pi)} with
#' \eqn{(\Pi, \pi_z)} throughout; see Appendix B of Battaglia et al.
#' (2025) for explicit formulas.
#'
#' \emph{Inference.}
#' All estimators report an asymptotic variance through
#' \code{\link{vcov.mcglm}}: \eqn{A^{-1} C A^{-1}} for naive; for BCA and
#' BCM the sandwich of their estimating equations stacked with the naive
#' score, which is valid at fixed misclassification probabilities (see
#' \code{vcov_corrected}; \code{vcov_corrected = FALSE} gives
#' \eqn{A^{-1} C A^{-1}}, the variance of the theorems on bias-corrected
#' estimators under drifting misclassification);
#' \eqn{J^{-1} S J^{-\top}} for CS
#' (Z-estimator sandwich, with \eqn{J = -(\hat I + \hat M)},
#' \eqn{S = E[\phi_i \phi_i^\top]}), and the inverse Hessian of the
#' integrated log-likelihood for one-step. SUB and EC use the Z-estimator
#' sandwich \eqn{J^{-1} S J^{-\top}} (EC with the Louis-identity Jacobian),
#' or, with a validation sample, the stacked sandwich for the regression
#' and misclassification parameters (Yi et al., 2019, Section 4.2). IL with
#' a validation sample uses the sandwich of its joint (pseudo-)likelihood.
#'
#' @section Required inputs by method:
#' Only the chosen \code{method}s' inputs are validated; you do not have
#' to supply parameters for methods you are not fitting.
#'
#' \tabular{lll}{
#'   \strong{Method}    \tab \strong{Binary (K = 2)}                    \tab \strong{Multicategory (K > 2)} \cr
#'   \code{"naive"}    \tab \emph{none}                                 \tab \emph{none} \cr
#'   \code{"bca"}, \code{"bcm"}, \code{"cs"} \tab \code{p01}/\code{p10}/\code{pi_z}, or \code{Pi}, or \code{validation} \tab \code{Pi} and \code{pi_z}, or \code{validation} \cr
#'   \code{"cs_akn"} \tab \code{Pi} or \code{p01}/\code{p10}, or \code{validation} \tab \code{Pi}, or \code{validation} \cr
#'   \code{"sub"}, \code{"ec"}, \code{"il"} \tab \code{p01}/\code{p10}/\code{pi_z} or \code{Pi} (+ \code{pi_z}), or \code{validation} \tab \code{Pi} (+ \code{pi_z}), or \code{validation} \cr
#'   \code{"onestep"} (\code{fix_omega = FALSE}) \tab \emph{none} (mixture weights estimated; not for 0/1 responses) \tab \emph{none} \cr
#'   \code{"onestep"} (\code{fix_omega = TRUE})  \tab \code{p01}, \code{p10}, \code{pi_z}, or \code{Pi} \tab \code{Pi} (+ \code{pi_z})
#' }
#'
#' @section Grouped binomial responses and missing values:
#' \code{weights} are frequencies: a row with weight \eqn{w} stands for
#' \eqn{w} independent units with the same data. A binomial (or
#' quasibinomial) response may also be given as in \code{glm()}: as
#' \code{cbind(successes, failures)} in a formula (frequency weights then
#' multiply the counts), or as the proportion of successes with
#' \code{weights} = number of trials. It is
#' fitted as the equivalent 0/1 data -- for each row a row with \code{y =
#' 1} and frequency weight successes and a row with \code{y = 0} and
#' frequency weight failures -- so every method, its standard errors and
#' the validation-based variances are those of a call on the 0/1 rows:
#' the trials of a row are independent units that share the proxy and the
#' covariates (aggregated data). If a row is instead one unit observed
#' repeatedly, so that its trials share the true category, they are
#' correlated given the proxy and the standard errors are somewhat too
#' small, as they are for the 0/1 rows. The stored \code{n}, \code{y}, \code{xi_hat},
#' \code{weights} and \code{estfun()} refer to the 0/1 rows
#' (\code{trials$row} maps them to the rows of the data), while
#' \code{fitted()} and \code{residuals()} have one value per row of the
#' data; an internal \code{validation} unit is attached to both rows of
#' its data row. A row of a \code{cbind()} response without trials
#' contributes nothing and has \code{NA} fitted values and residuals. A
#' response strictly between 0 and 1 for which
#' \code{weights * y} is not a whole number of successes (or without
#' weights) is a fractional response: the estimating-equation methods are
#' then quasi-likelihood fits with weights read as frequencies (a warning
#' says so when weights are given), \code{"onestep"} warns that it has no
#' likelihood, and \code{"ec"} and \code{"il"} are an error.
#'
#' Rows with a missing value (\code{NA}) in the response, in the
#' \code{mc()} variable (\code{z_hat}) or in a covariate (\code{x}) are
#' dropped, as \code{glm()} does
#' under the default \code{na.action}, together with their \code{weights},
#' their per-observation \code{p01}, \code{p10} and \code{pi_z} and their
#' entry in an internal \code{validation} sample (whose \code{index} is
#' renumbered); the fit is identical to one on the complete rows, and
#' \code{na.action} in the result lists the dropped rows (its attribute
#' \code{"missing"} counts them by source) and \code{print()} reports
#' them. The matrix
#' interface says how many rows were dropped; \code{options(na.action =
#' "na.fail")} makes them an error. An \code{estimate_mc()} object built
#' on an internal validation sample cannot follow dropped rows and is an
#' error in that case. Missing \code{weights}, missing values in the
#' variables of \code{misclass_formula} or \code{prevalence_formula}, and
#' missing values in \code{newdata} of \code{predict()} remain errors.
#'
#' \emph{Auto-derivations performed by} \code{mcglm}\emph{:}
#' \itemize{
#'   \item If \code{Pi} is supplied with \code{nrow(Pi) == 2},
#'     \code{p01 = Pi[2, 1]} and \code{p10 = Pi[1, 2]} are extracted.
#'   \item If \code{Pi} and \code{z_hat} are available but \code{pi_z}
#'     is not, \code{pi_z} is estimated by maximum likelihood from the
#'     observed proxy frequencies (\code{.mcglm_estimate_pi_z}).
#'   \item From \code{p01}, \code{p10}, and \code{pi_z}, the drift parameters
#'     \eqn{c_1 = p_{01}(1 - \pi)} and \eqn{c_2 = c_1 - p_{10}\pi} are computed
#'     automatically.
#' }
#'
#' The formula interface
#' (\code{y ~ mc(z, Pi) + ...}) extracts \code{Pi} automatically and is
#' the recommended entry point.
#'
#' @section Covariate-dependent misclassification:
#' \emph{Known probabilities (K = 2).} \code{p01}, \code{p10} and
#' \code{pi_z} may be given as one value per observation,
#' \eqn{p_{01}(x_i)}, \eqn{p_{10}(x_i)} and
#' \eqn{\rho(x_i) = \Pr(Z_i = 1 \mid x_i)}, for example predictions from a
#' model fitted elsewhere; scalars and vectors can be mixed. Each method
#' then uses them row by row: \code{"bca"}, \code{"bcm"} and \code{"cs"}
#' the drift with \eqn{c_1(x_i) = p_{01}(x_i)\{1 - \rho(x_i)\}} and
#' \eqn{c_2(x_i) = c_1(x_i) - p_{10}(x_i)\rho(x_i)}, which is the
#' conditional mean of the naive score given \eqn{x_i} under
#' nondifferential misclassification; \code{"sub"}, \code{"ec"} and
#' \code{"il"} the predictive probabilities
#' \eqn{\Pr(Z_i = \ell \mid \hat Z_i, x_i)}; and \code{"cs_akn"} the surrogate
#' \eqn{(\hat Z_i - p_{01}(x_i)) / (1 - p_{01}(x_i) - p_{10}(x_i))}, which needs
#' only the two rates. With a constant prevalence these methods (except
#' \code{"cs_akn"}) are biased when \eqn{Z} depends on \eqn{x}; supplying
#' \eqn{\rho(x_i)} removes that bias. The probabilities are treated as
#' known: the standard errors do not include their estimation
#' uncertainty. Not available for \code{"onestep"} (use \code{"il"}) or
#' for \code{family = "multinomial"}; per-observation rates cannot be
#' combined with \code{Pi}, and with \code{validation} they are estimated
#' instead (below).
#'
#' \emph{Estimated probabilities.} With \code{validation},
#' \code{misclass_formula = ~ v} fits, for each true category \eqn{\ell},
#' a multinomial logit of \eqn{\hat Z} on \eqn{v} with the correct
#' classification as baseline, on the validation rows with
#' \eqn{Z = \ell}: for K = 2 the logits of \eqn{p_{01}(v)} and
#' \eqn{p_{10}(v)}; for K > 2 the slopes are shared by the errors of a
#' category unless \code{control_mc(misclass_slopes = "separate")}.
#' \code{prevalence_formula = ~ v} fits a multinomial logit of
#' \eqn{\Pr(Z = \ell \mid v)}. Both use the audit's design weights,
#' which matter when the audit is stratified on \eqn{\hat Z}. The methods
#' then use the per-row probabilities (for K > 2, per-row matrices
#' \eqn{\Pi(v_i)} and prevalences), and the coefficients of both models
#' enter the stacked sandwich (\code{variance = "bootstrap"} refits them);
#' \code{"il"} estimates them jointly with the regression. The covariates
#' \eqn{v} may include variables outside the outcome model; this assumes
#' \eqn{Y \perp v \mid (Z, x)} and misclassification that is
#' nondifferential given \eqn{(Z, x, v)}. Every corrected method except
#' \code{"onestep"} accepts both formulas (the prevalence model is not used
#' by \code{"cs_akn"}, which suits accurate classifiers only; see
#' \code{method}).
#'
#' @param formula Either a formula of the form
#'   \code{y ~ mc(z, Pi) + x1 + x2}, where \code{\link{mc}()} marks the
#'   misclassified covariate \eqn{\hat Z_i} together with its
#'   misclassification matrix \eqn{\Pi}; or, when using the matrix
#'   interface, a numeric response vector of length \eqn{n}.
#' @param data A data frame (required for the formula interface). The
#'   variable named in \code{mc()} should be a \code{\link{factor}} or
#'   integer-valued vector with levels coded as \eqn{0, 1, \dots, K-1}.
#' @param family A \code{\link[stats]{family}} object or one of
#'   the strings \code{"poisson"}, \code{"binomial"}, \code{"gaussian"}
#'   (any \eqn{K}, all methods), or \code{"multinomial"}
#'   (\code{naive} and \code{onestep} only).
#' @param method Character vector of estimators to fit. Any subset of
#'   \code{c("naive", "bca", "bcm", "cs", "cs_akn", "sub", "ec", "il",
#'   "onestep")}; the
#'   default is \code{c("naive", "bca", "bcm", "sub")} (version 0.7.1 and
#'   earlier used \code{c("naive", "bca", "bcm", "cs")}). The \code{"sub"}
#'   entry selects
#'   the subtraction correction of Yi et al. (2019), which solves
#'   \eqn{\sum_i \hat\xi_i\{Y_i - \nu(\hat Z_i, x_i; \psi)\} = 0} with
#'   \eqn{\nu(j, x; \psi) = \sum_\ell \Pr(Z = \ell \mid \hat Z = j)\,
#'   \mu(\gamma_\ell + \alpha^\top x)}; it needs \eqn{\Pi} and
#'   \eqn{\pi_z} (or \eqn{p_{01}, p_{10}, \pi_z}). \code{"ec"} and
#'   \code{"il"} select the expectation correction and the induced
#'   likelihood of Yi et al. (2019), which use the full response
#'   distribution (count response for poisson, 0/1 for binomial) and need
#'   the same inputs as \code{"sub"}. The \code{"cs_akn"} entry
#'   selects the corrected score of Akazawa, Kinukawa and Nakamura (1998),
#'   built on the unbiased surrogate \eqn{x = Q^{-1}(u - p_0)}; it is a
#'   different estimator from \code{"cs"} (a corrected score in the sense
#'   of Nakamura, 1990, whereas \code{"cs"} subtracts the conditional
#'   expectation of the naive score given \eqn{x}). It needs only
#'   \eqn{\Pi} (not \eqn{\pi_z}) and is unsupported for
#'   \code{family = "multinomial"}. It is the corrected score of Yi et
#'   al. (2019, eq. 17) and, unlike \code{"cs"}, \code{"sub"},
#'   \code{"ec"} and \code{"il"}, does not assume that \eqn{Z} is
#'   independent of \eqn{x}; the price is a larger variance. A nearly
#'   singular \eqn{Q} is flagged according to \code{mc_control}
#'   (\code{kappa_max} for \eqn{K > 2}, \code{sigma_min} for
#'   \eqn{|1 - p_{01} - p_{10}|} when \eqn{K = 2}). With rates that vary
#'   by observation (supplied per observation or estimated with
#'   \code{misclass_formula}), \eqn{|1 - p_{01}(x_i) - p_{10}(x_i)|} below
#'   \code{sigma_min} in any row (for \eqn{K > 2}: the smallest singular
#'   value of \eqn{Q(x_i)} below \code{sigma_min} or its condition number
#'   above \code{kappa_max}) stops the fit unless \code{on_ill = "none"}.
#'   With \code{misclass_formula}, use \code{"cs_akn"} only for accurate
#'   classifiers, whose estimated error rates stay far from chance at every
#'   observed covariate value: it inverts \eqn{Q(x_i)} row by row, so a
#'   few rows where the classifier is close to guessing dominate the
#'   corrected score. In a simulation with \eqn{K = 3} and error rates
#'   reaching about 0.5 at extreme covariate values the stop fired in about
#'   a third of the samples, and the fits it let through still had
#'   heavy-tailed standard errors. Otherwise use \code{"sub"}, \code{"ec"}
#'   or \code{"il"} with a prevalence model.
#'   When \code{"sub"}, \code{"cs"} or \code{"cs_akn"} finds no root,
#'   their estimates are \code{NA} and a warning reports a range test of
#'   the class means implied by \eqn{\Pi} (see \code{\link{diagnose_mc}}
#'   and \code{\link{control_mc}(on_no_root = )}). With
#'   \code{on_no_root = "bound"} and the \code{mc()} term as the only
#'   covariate they are refitted with the class means held inside the
#'   range of the outcome instead.
#' @param p01 False-positive rate \eqn{p_{01} = \Pr(\hat Z = 1 \mid Z = 0)}
#'   (\code{K = 2} only): one value, or one per observation (see
#'   \emph{Covariate-dependent misclassification}). Auto-extracted from
#'   \code{Pi} when supplied.
#' @param p10 False-negative rate \eqn{p_{10} = \Pr(\hat Z = 0 \mid Z = 1)}
#'   (\code{K = 2} only): one value, or one per observation.
#'   Auto-extracted from \code{Pi} when supplied.
#' @param pi_z Latent prevalence: a scalar
#'   \eqn{\pi = \Pr(Z = 1)} or one value \eqn{\Pr(Z_i = 1 \mid x_i)} per
#'   observation (\code{K = 2}), or a \eqn{K}-vector
#'   \eqn{(\pi_0, \dots, \pi_{K-1})} of class probabilities, in the
#'   order of the levels of a factor proxy or named by them (names are
#'   matched, as for \code{Pi}). If
#'   \code{NULL}, \code{pi_z} is estimated from \code{z_hat} and
#'   \code{Pi} by maximum likelihood (EM; equal to
#'   \eqn{\Pi^{-1} \hat\pi_{\text{obs}}} when that is a valid probability
#'   vector, the boundary estimate with a warning otherwise). The
#'   standard errors of \code{"sub"}, \code{"cs"}, \code{"ec"},
#'   \code{"il"} and \code{"onestep"} (fixed mixture weights) and of the
#'   range test then include its sampling variance; a boundary estimate
#'   is treated as known. \code{"cs_akn"} does not use the prevalence, and
#'   \code{"bca"} and \code{"bcm"} keep their drifting-regime variance.
#'   With a known \code{Pi}, \code{"ec"} and \code{"il"} are the same
#'   two-step estimator: the prevalence from the proxies, then the
#'   induced likelihood given it.
#' @param Pi The \eqn{K \times K} misclassification matrix
#'   \eqn{\Pi_{j\ell} = \Pr(\hat Z = j - 1 \mid Z = \ell - 1)}; columns
#'   must sum to 1. Extracted automatically from the \code{mc()} term
#'   when using the formula interface. Without dimnames, rows (proxy
#'   category) and columns (true category) are taken in the order of the
#'   factor levels of the \code{mc()} variable (or of the codes
#'   \code{0, ..., K-1}). When \code{Pi} has row or column names and the
#'   \code{mc()} variable is a factor or character vector, they are
#'   matched to its levels \emph{by name} (in any order), and names that
#'   are not the levels are an error.
#' @param K Number of latent categories. Auto-detected from \code{Pi}
#'   or, failing that, from the levels of \code{z_hat}.
#' @param iterate Logical. If \code{TRUE}, iterate the BCA/BCM updates
#'   to convergence. The iterated BCM solves the corrected score equation,
#'   so it equals \code{"cs"} and reports the CS sandwich. The iterated
#'   BCA is the fixed point of \eqn{\psi = \hat\psi - \hat I(\hat\psi)^{-1}
#'   \hat m(\psi)}; it equals \code{"cs"} for the identity link only.
#'   Convergence is recorded in \code{$convergence}; an iteration that
#'   does not converge (for BCM: the corrected score has no root) gives
#'   \code{NA} estimates with a warning, or an error with
#'   \code{control_mc(on_no_root = "error")}.
#' @param jacobian Character. Either \code{"analytical"} (default) or
#'   \code{"numerical"}. Controls how the drift Jacobian
#'   \eqn{M = \partial m / \partial \psi} is evaluated for the
#'   multicategory (\eqn{K \ge 3}) BCM and CS estimators. The analytical
#'   form is exact and faster; the numerical form (forward differences)
#'   is provided as a fallback for cross-checking. The binary case
#'   (\eqn{K = 2}) always uses the analytical Jacobian.
#' @param fix_omega Logical or \code{NULL}, for the one-step estimator.
#'   If \code{TRUE}, the mixture weights
#'   \eqn{\omega_{j\ell} = \Pi_{j\ell}\pi_\ell} are fixed at the values
#'   implied by the misclassification probabilities; if \code{FALSE}, they
#'   are estimated jointly with \eqn{\psi} via a softmax parameterization
#'   and the supplied probabilities are not used (a message says so).
#'   \code{NULL} (default) fixes the weights whenever the probabilities are
#'   available (\code{Pi}, also inside \code{mc()}, or \code{p01},
#'   \code{p10} and \code{pi_z}, or \code{validation}) and estimates them
#'   otherwise; versions up to 0.7.1 defaulted to \code{FALSE} and ignored
#'   a supplied \code{Pi}. Free weights are identified by the response
#'   distribution only: a mixture of Poisson or of normal distributions
#'   is not Poisson or normal, but a mixture of Bernoulli (or multinomial)
#'   distributions is again one, so for a 0/1 or multinomial response the
#'   weights and \eqn{\psi} are separated only through the functional form
#'   in the covariates. \code{mcglm} then warns: in a simulation with a
#'   0/1 response, \eqn{n = 2000} and a true coefficient of 0.8 the
#'   free-weight estimates ranged from 0.5 to 15.
#' @param vcov_corrected Logical, for BCA and BCM with known probabilities.
#'   If \code{TRUE} (default), their variance is the sandwich of the
#'   estimating equations that define them, stacked with the naive score.
#'   It is valid at fixed misclassification probabilities: besides the
#'   naive score it carries the sampling variability of the estimated
#'   drift \eqn{\hat m} and information \eqn{\hat I}, and the dependence
#'   of the correction on \eqn{\hat\psi}. If \code{FALSE}, the
#'   drifting-regime variance of Battaglia et al. (2025) is used, the
#'   naive sandwich \eqn{A^{-1} C A^{-1}} at the naive estimate, which
#'   assumes misclassification probabilities that shrink with \eqn{n} and
#'   is too small otherwise: in simulations with \eqn{p_{01} = 0.15},
#'   \eqn{p_{10} = 0.20} and \eqn{n = 4000} its standard errors for
#'   \eqn{\gamma} were 0.61 to 0.74 of the Monte Carlo standard deviation
#'   (BCM coverage 77--80\%), against 0.95 to 1.03 for the default; at
#'   rates of 2--3\% the two agree. Both share the same point estimate.
#'   Versions up to 0.7.1 defaulted to \code{FALSE}. With
#'   \code{validation} the stacked sandwich is always used and includes
#'   the estimated probabilities. Note that BCA keeps a first-order bias
#'   at fixed probabilities, which no variance repairs; use \code{"sub"},
#'   \code{"cs"} or iterated BCM there.
#' @param weights Optional positive frequency weights of length \eqn{n};
#'   numbers of trials for a binomial response given as a proportion (see
#'   the section on grouped binomial responses).
#' @param validation Optional validation (audit) sample in which the true
#'   category is observed next to the proxy: a
#'   \code{\link{validation_sample}} (with optional design weights, strata
#'   and Hajek/Horvitz--Thompson estimator), an \code{\link{estimate_mc}}
#'   result, or the list forms \code{list(z = true_codes, z_hat =
#'   proxy_codes)} (external) and \code{list(z = true_codes, index =
#'   regression_row_numbers)} (internal; proxies taken from those rows).
#'   Equivalently, pass an \code{estimate_mc()} result inside the formula
#'   as \code{mc(z, estimate)}. Categories are matched to the levels of the
#'   \code{mc()} variable \emph{by label} (factor, character, or numbers
#'   compared as labels; integer codes \code{0, ..., K-1} for an
#'   integer-coded proxy), and every true category must occur. Its effect
#'   depends on the method:
#'   \describe{
#'     \item{\code{"sub"}}{\eqn{\Pi} and \eqn{\pi_z} are \emph{estimated}
#'       (see \code{\link{estimate_mc}} and \code{mc_control}); supplying
#'       \code{Pi} (also inside \code{mc()}), \code{p01}, \code{p10},
#'       or \code{pi_z} is then an error. With
#'       internal validation the validated rows enter the estimating
#'       equation through their true category, or through the
#'       design-weighted equation when the audit has user-supplied strata
#'       or weights (see \code{\link{control_mc}(beta_equation = )}). The
#'       reported
#'       covariance is the stacked sandwich for the regression and
#'       misclassification parameters (or conditional on the latter with
#'       \code{control_mc(variance = "conditional")}); the estimates are in
#'       \code{$nuisance} and \code{$mc_estimate}.}
#'     \item{\code{"ec"}}{as \code{"sub"}: the estimated probabilities are
#'       plugged into the expectation-corrected score and the stacked
#'       sandwich propagates their uncertainty. With an external audit
#'       whose class shares differ from the main study's, use
#'       \code{control_mc(prevalence = "em")}: \eqn{\Pi} then comes from
#'       the audit alone and \eqn{\pi} and \eqn{\psi} from the main study
#'       (a two-step estimator). With the default \code{"validation"} the
#'       audit's shares are used for the main study. \code{"ec"} returns
#'       the solution on the boundary when a class mean implied by
#'       \eqn{\Pi} lies outside the range of the outcome, where
#'       \code{"sub"}, \code{"cs"} and \code{"cs_akn"} have none (see
#'       \code{\link{diagnose_mc}}).}
#'     \item{\code{"il"}}{the misclassification probabilities are
#'       estimated \emph{jointly} with \eqn{\psi} by maximising the
#'       likelihood of the main study and the validation sample, so the
#'       main study also informs \eqn{\Pi} and \eqn{\pi}; the
#'       \code{estimate_mc()} result only provides starting values.
#'       Internal validation rows contribute their complete-data
#'       likelihood; selection into an internal audit may depend on the
#'       observed \eqn{(Y, \hat Z, x)} and design weights are not needed.
#'       External validation units contribute
#'       \eqn{\log \Pi_{\hat z z}} and, with
#'       \code{prevalence = "validation"}, \eqn{\log \pi_z} (design
#'       weights, normalised to sum to \eqn{n_V}, give a
#'       pseudo-likelihood). The estimates are in \code{$nuisance$il}.
#'       With \code{control_mc(il_feedback = 0)} the main study does not
#'       inform \eqn{\Pi} (it comes from the audit alone, with the design
#'       weights of an internal audit), and
#'       \code{fit$transport_test} tests whether the main study agrees
#'       with it.}
#'     \item{misclassification and prevalence models}{with
#'       \code{misclass_formula} or \code{prevalence_formula}, the methods
#'       use the per-row probabilities of the fitted models (see
#'       \emph{Covariate-dependent misclassification}), e.g. \code{"sub"},
#'       \code{"ec"} and \code{"il"} use
#'       \eqn{\Pr(Z = \ell \mid \hat Z_i, x_i) \propto
#'       \Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)\, \pi_\ell(x_i)}. The
#'       coefficients are part of the stacked sandwich (\code{"il"}: of
#'       the joint likelihood). The models' variables come from
#'       \code{data} (formula interface) and, for an external audit, from
#'       \code{validation_sample(data = )}.}
#'     \item{\code{"cs_akn"}}{\eqn{\Pi} is estimated from the validation
#'       sample and plugged into the unbiased surrogate; the stacked
#'       sandwich propagates its uncertainty. The prevalence is not used,
#'       so neither its source nor a dependence of \eqn{Z} on \eqn{x}
#'       matters; the design of the audit does (a \eqn{\hat Z}-stratified
#'       audit must be declared, otherwise \eqn{\hat\Pi} is biased). With
#'       an internal audit selected on the proxy, the corrected score is
#'       biased among the rows that were not audited, so
#'       \code{beta_equation = "auto"} uses the design-weighted equation
#'       for every internal audit that is not a simple random sample;
#'       \code{"sub"} and \code{"ec"} are more precise for a
#'       \eqn{\hat Z}-stratified audit.}
#'     \item{\code{"cs"}, \code{"bca"}, \code{"bcm"}, \code{"onestep"}}{use
#'       the estimated probabilities as plug-ins (their point estimates do
#'       not use the audit's true categories; \code{"onestep"} uses fixed
#'       weights, \code{fix_omega = FALSE} is an error). Their covariance adds the uncertainty of
#'       the estimated probabilities through the stacked estimating
#'       functions, for any audit design: \code{"cs"} and \code{"onestep"}
#'       as Z-estimators, \code{"bca"} and \code{"bcm"} through their
#'       estimating equations stacked with the naive score. Probabilities
#'       supplied together with the audit must equal its estimates.}
#'   }
#'   With \code{NULL}, all methods condition on the supplied
#'   probabilities, including when \code{pi_z} is inferred from proxy
#'   frequencies.
#' @param mc_control A \code{\link{control_mc}} object: how the
#'   misclassification probabilities are estimated from \code{validation}
#'   (prevalence source, diagnostics) and how their estimation enters the
#'   fit (\code{variance}, \code{beta_equation}). When \code{validation}
#'   is already an \code{estimate_mc()} result, its own estimation settings
#'   are kept and only \code{variance}, \code{beta_equation} and
#'   \code{covariate_check} are taken from here.
#' @param misclass_formula Optional one-sided formula, e.g. \code{~ x1 +
#'   region}, for misclassification probabilities that depend on
#'   covariates, estimated from \code{validation} (see
#'   \emph{Covariate-dependent misclassification} and
#'   \code{control_mc(misclass_slopes = )} for K > 2). Errors that no
#'   validation unit shows are fixed at probability 0, with a warning (see
#'   \code{\link{estimate_mc}}); \code{control_mc(misclass_prior = 1)}
#'   keeps the fit finite when an error type is absent at one level of a
#'   covariate or a level has no audited unit of a class. A variable of
#'   \code{misclass_formula} that \code{prevalence_formula} lacks gives a
#'   warning when a method that uses the prevalence (all but
#'   \code{"cs_akn"}) is requested: \eqn{\Pr(Z \mid \hat Z, v)} then
#'   uses a prevalence that ignores \eqn{v}, which biases those methods
#'   when the true category depends on \eqn{v}; add the variable to
#'   \code{prevalence_formula}. \code{NULL} (default) estimates one
#'   misclassification matrix.
#' @param prevalence_formula Optional one-sided formula for a prevalence
#'   \eqn{\Pr(Z = \ell \mid x)} that depends on covariates, estimated from
#'   \code{validation} (with \code{control_mc(prevalence = "validation")},
#'   design-weighted) or from the main study's proxies
#'   (\code{prevalence = "em"}); \code{"il"} estimates it jointly.
#'   \code{NULL} (default) estimates one prevalence vector.
#' @param J Number of response categories (multinomial family only;
#'   auto-detected).
#' @param homoskedastic Logical. For one-step Gaussian fits, assume a
#'   single residual variance across mixture components; if
#'   \code{FALSE}, binary fits estimate one variance per latent class,
#'   while \eqn{K > 2} fits estimate one baseline variance and one
#'   pooled nonbaseline variance.
#' @param optim_control List of control parameters passed to
#'   \code{\link[stats]{nlminb}} for the one-step estimator.
#' @param z_hat Integer vector of observed proxy values
#'   \eqn{\hat Z_i \in \{0, \dots, K-1\}} (matrix interface only).
#' @param x Covariate matrix \eqn{[x_1, \dots, x_n]^\top} of dimension
#'   \eqn{n \times r}; should include an intercept column when one is
#'   desired (matrix interface only).
#'
#' @return An object of class \code{"mcglm"} with components:
#'   \describe{
#'     \item{coefficients}{Named list of coefficient vectors
#'       \eqn{\hat\psi}, one per method.}
#'     \item{vcov}{Named list of asymptotic variance-covariance
#'       matrices, one per method (sandwich estimators from the
#'       paper's theorems).}
#'     \item{se}{Named list of standard errors per method.}
#'     \item{naive_fit}{The \code{\link[stats]{glm}} object from the
#'       naive fit (\code{NULL} for multinomial).}
#'     \item{method, family, K, n, p}{Metadata.}
#'     \item{weights}{Frequency weights used (\code{NULL} if
#'       unweighted).}
#'     \item{loglik_onestep, npar_onestep, vcov_onestep, fix_omega}{One-step
#'       log-likelihood, full optimized parameter count, variance, and
#'       whether the mixture weights were fixed (when \code{onestep} is
#'       fit).}
#'     \item{onestep_par}{The optimised parameter vector of
#'       \code{"onestep"} (\code{theta}: coefficients, free mixture weights
#'       if any, log residual scale for the gaussian family) and
#'       \code{homoskedastic}; used by \code{estfun()} and
#'       \code{bread()}.}
#'     \item{na.action}{Row numbers dropped for a missing value in the
#'       response, the proxy or a covariate (absent when there are
#'       none).}
#'     \item{trials}{For a grouped binomial response: \code{n}, the number
#'       of rows of the data, and \code{row}, the data row of each 0/1 row
#'       of the fit.}
#'     \item{convergence}{Named list with the convergence record of the
#'       iteratively solved methods (\code{converged}, \code{iterations}
#'       and, for the root-finding methods, the solver code
#'       \code{termcd}); \code{"bca"} and \code{"bcm"} have an entry when
#'       \code{iterate = TRUE}. \code{status = "boundary"} marks a
#'       solution on the boundary of the parameter space: a bounded refit
#'       (\code{control_mc(on_no_root = "bound")}), or an \code{"ec"} or
#'       \code{"il"} fit with a binomial or Poisson outcome whose class
#'       contrast exceeds 15 in absolute value (a class mean numerically at
#'       0 or 1, no finite root), which is reported with
#'       \code{converged = FALSE}, a warning and \code{NA} standard
#'       errors.}
#'     \item{call, formula}{The matched call and the formula
#'       (\code{NULL} if the matrix interface was used).}
#'     \item{covariate_tests}{With an internal validation sample, the
#'       covariate checks: a data frame with one row per check
#'       (\code{check} \code{"prevalence"}: true category on \eqn{x};
#'       \code{"misclassification"}: proxy on \eqn{x} within each true
#'       class, \code{part} \code{"p01"}, \code{"p10"} or
#'       \code{"z = <level>"}, and \code{"all"} for the combined test),
#'       with \code{statistic}, \code{df}, \code{p.value}, \code{n}
#'       (validation units, frequency weights counted) and a
#'       \code{note} when a check could not be run. Checks run without
#'       design weights (an audit stratified on \eqn{\hat Z} keeps the
#'       misclassification test valid) and are skipped when the audit has
#'       user-supplied design weights.}
#'     \item{replicates}{With \code{control_mc(variance = "bootstrap")} or
#'       \code{"posterior"}: \code{type}, \code{B}, \code{failed} (refits
#'       that stopped with an error and were left out), \code{no_root}
#'       (per method, the replicates in which it had no root and was
#'       refitted with the class means held in the range of the outcome),
#'       \code{coefficients} (per method, a \code{B} x p matrix; a
#'       coefficient of a class held where its link is infinite is
#'       \eqn{\pm}\code{Inf}, an unknown one \code{NA}), \code{class_means}
#'       and \code{vcov_means} (per method that has inversion intervals,
#'       the replicates' unconstrained class means and their covariance)
#'       and \code{delta_kept} (methods that keep their delta-method
#'       covariance).}
#'   }
#'   See \code{\link{summary.mcglm}}, \code{\link{vcov.mcglm}},
#'   \code{\link{confint.mcglm}}, \code{\link{predict.mcglm}}, and
#'   \code{\link{logLik.mcglm}} for downstream methods.
#'
#' @references
#' Nakamura, T. (1990). Corrected score function for errors-in-variables
#' models: methodology and application to generalized linear models.
#' \emph{Biometrika}, 77(1), 127--137. \doi{10.1093/biomet/77.1.127}.
#' Originating reference for the corrected-score concept.
#'
#' Akazawa, K., Kinukawa, N. and Nakamura, T. (1998). A note on the
#' corrected score function adjusting for misclassification.
#' \emph{Journal of the Japan Statistical Society}, 28(1), 115--123.
#' \doi{10.14490/jjss1995.28.115}. Establishes the existence of a corrected
#' score for misclassified discrete covariates and gives explicit forms for
#' normal, Poisson and binary logistic GLMs; source of the \code{"cs_akn"}
#' method.
#'
#' Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019). Parametric
#' regression analysis with covariate misclassification in main
#' study/validation study designs. \emph{The International Journal of
#' Biostatistics}, 15(1), 20170002. \doi{10.1515/ijb-2017-0002}.
#' Source of the subtraction correction (\code{"sub"}), expectation
#' correction (\code{"ec"}) and induced likelihood (\code{"il"}), and of
#' their main study/validation study designs.
#'
#' Battaglia, L., Christensen, T., Hansen, S. and Sacher, S. (2025).
#' Inference for regression with variables generated by AI or machine
#' learning. \emph{arXiv preprint arXiv:2402.15585}.
#' \doi{10.48550/arXiv.2402.15585}. Drifting-asymptotics
#' framework for linear models with AI/ML-generated covariates;
#' originating reference for the BCA/BCM and one-step estimators.
#'
#' Warmuz, M. and Beręsewicz, M. (2026). Mass imputation inference for
#' non-probability samples with misclassified auxiliary variables. Working
#' paper. Extends the drifting-regime
#' BCA/BCM to GLMs, derives the corrected-score estimator under fixed
#' misclassification probabilities for binary and multicategory latent
#' regressors with explicit drift formulas, and gives the plug-in
#' robustness conditions used here when \eqn{(\Pi, \pi)} are estimated
#' from auxiliary data.
#'
#' @seealso \code{\link{simex}} for SIMEX and MC-SIMEX corrections;
#'   \code{\link{mc}} for the formula-interface marker;
#'   \code{\link{summary.mcglm}}, \code{\link{vcov.mcglm}},
#'   \code{\link{confint.mcglm}}.
#'
#' @examples
#' # --- Formula interface (binary misclassification, Poisson) ---
#' set.seed(42)
#' n  <- 2000
#' Pi <- matrix(c(0.90, 0.10,    # Pi[2,1] = p01 = 0.10
#'                0.15, 0.85),   # Pi[1,2] = p10 = 0.15
#'              nrow = 2, byrow = FALSE)
#' z      <- rbinom(n, 1, 0.4)               # latent Z, prevalence pi = 0.4
#' z_hat  <- z
#' z_hat[z == 0] <- rbinom(sum(z == 0), 1, 0.10)        # flip 0 -> 1
#' z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.15)    # flip 1 -> 0
#' x1 <- rnorm(n)
#' y  <- rpois(n, exp(0.8 * z + -0.5 + 0.7 * x1))
#' df <- data.frame(y = y, z = factor(z_hat), x1 = x1)
#'
#' fit <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
#'              method = c("naive", "bca", "bcm", "cs"))
#' fit
#' summary(fit)
#' confint(fit, method = "cs")
#'
#' # Same problem with the AKN98 unbiased-surrogate corrected score
#' # (needs only Pi, not pi_z). The two CS variants give population-
#' # equivalent estimators and agree closely in large samples.
#' fit_akn <- mcglm(y ~ mc(z, Pi) + x1, data = df, family = "poisson",
#'                  method = c("cs", "cs_akn"))
#' coef(fit_akn, method = "cs_akn")
#'
#' # --- Subtraction correction with an external validation sample ---
#' # Pi and pi_z are estimated from (z_val, z_hat_val); mc() takes no matrix.
#' z_val     <- rbinom(300, 1, 0.4)
#' z_hat_val <- ifelse(z_val == 1, rbinom(300, 1, 0.85), rbinom(300, 1, 0.10))
#' fit_v <- mcglm(y ~ mc(z) + x1, data = df, family = "poisson",
#'                method = c("naive", "sub"),
#'                validation = list(z = z_val, z_hat = z_hat_val))
#' summary(fit_v)
#' fit_v$nuisance$sub$Pi
#'
#' # --- Matrix interface, supplying p01/p10/pi_z directly ---
#' x_mat <- cbind(1, x1)
#' fit2 <- mcglm(y, z_hat = as.integer(z_hat), x = x_mat,
#'               family = "poisson", method = c("naive", "cs"),
#'               p01 = 0.10, p10 = 0.15, pi_z = 0.4)
#'
#' # --- Multicategory misclassification (K = 3) ---
#' \donttest{
#' set.seed(3)
#' n   <- 1000
#' Pi3 <- matrix(c(0.8, 0.1, 0.1,
#'                 0.1, 0.8, 0.1,
#'                 0.1, 0.1, 0.8), 3, 3, byrow = TRUE)
#' pi3 <- c(0.5, 0.3, 0.2)
#' Z   <- sample(0:2, n, replace = TRUE, prob = pi3)
#' Zh  <- vapply(Z, function(z) sample(0:2, 1, prob = Pi3[, z + 1]), 0L)
#' x1  <- rnorm(n)
#' y   <- rpois(n, exp(c(0, 1.0, -0.9)[Z + 1] + 0.8 - 0.7 * x1))
#' fit3 <- mcglm(y, z_hat = Zh, x = cbind(1, x1), family = "poisson",
#'               method = c("naive", "cs"), Pi = Pi3, pi_z = pi3)
#' coef(fit3, method = "cs")
#' }
#'
#' @export
mcglm <- function(formula, data = NULL, family = "poisson",
                  method = c("naive", "bca", "bcm", "sub"),
                  p01 = NULL, p10 = NULL, pi_z = NULL,
                  Pi = NULL, K = NULL,
                  iterate = FALSE,
                  jacobian = c("analytical", "numerical"),
                  fix_omega = NULL,
                  vcov_corrected = TRUE,
                  weights = NULL,
                  J = NULL,
                  homoskedastic = TRUE,
                  optim_control = list(),
                  z_hat = NULL, x = NULL, validation = NULL,
                  misclass_formula = NULL, prevalence_formula = NULL,
                  mc_control = control_mc()) {

  cl <- match.call()
  # --- Rows of the fit. Rows with a missing value in the response, the
  # proxy or a covariate are dropped, as glm() does under the default
  # na.action, and a grouped binomial response (cbind(successes, failures),
  # or successes / trials with weights = trials) becomes its 0/1 rows with
  # frequency weights. Everything given per row follows. Done first, so
  # that the validation step and the replicate-based variances see the
  # same rows. ---
  na_omit <- NULL
  trials  <- NULL
  formula_given <- formula
  rw <- .mcglm_response_rows(formula, data, family, weights, z_hat = z_hat,
                             x = x)
  if (!is.null(rw)) {
    n_all <- rw$n
    rows <- function(v) if (is.null(v) || length(v) != n_all || n_all == 1L)
      v else v[rw$row]
    if (inherits(formula, "formula")) {
      data <- data[rw$row, , drop = FALSE]
      if (!is.null(rw[["formula"]])) formula <- rw[["formula"]]
      if (!is.null(rw$y)) data[[rw$name]] <- rw$y
    } else {
      formula <- if (is.null(rw$y)) formula[rw$row] else rw$y
      z_hat <- rows(z_hat)
      if (!is.null(x) && NROW(x) == n_all)
        x <- as.matrix(x)[rw$row, , drop = FALSE]
      if (length(rw$dropped))
        message("mcglm(): ", .mcglm_missing_label(rw), " dropped (n = ",
                n_all - length(rw$dropped), ").")
    }
    weights <- if (is.null(rw$wt)) rows(weights) else rw$wt
    p01  <- rows(p01)
    p10  <- rows(p10)
    pi_z <- rows(pi_z)
    if (!is.null(validation) && !inherits(validation, "mc_estimate")) {
      val <- as_validation_sample(validation)
      if (val$type == "internal")
        validation <- .mc_rows_validation(val, rw$row)
    }
    if (length(rw$dropped))
      na_omit <- structure(rw$dropped, class = "omit", missing = rw$missing)
    if (!is.null(rw$y))
      trials <- list(n = n_all - length(rw$dropped),
                     row = match(rw$row, setdiff(seq_len(n_all), rw$dropped)))
  }
  args0 <- mget(names(formals(sys.function())), envir = environment())
  jacobian <- match.arg(jacobian)
  if (!inherits(mc_control, "mc_control"))
    stop("mc_control must be created by control_mc().", call. = FALSE)
  formula_obj <- NULL

  # --- Dispatch: formula vs matrix interface ---
  if (inherits(formula, "formula")) {
    # the formula as given: a cbind() response is fitted through a 0/1
    # column of the expanded data
    formula_obj <- formula_given
    caller_env <- parent.frame()
    # Offsets are never plumbed into the corrected estimators; reject
    # rather than silently fit without them.
    if (!is.null(attr(terms(formula, data = data), "offset")))
      stop("offset() terms are not supported by mcglm(); the corrected ",
           "estimators would ignore the offset and give biased estimates.",
           call. = FALSE)
    parsed <- .mcglm_parse_formula(formula, data, caller_env)
    y     <- parsed$y
    z_hat <- parsed$z_hat
    x     <- parsed$x
    if (is.null(Pi) && !is.null(parsed$Pi)) Pi <- parsed$Pi
    if (is.null(K))  K  <- parsed$K
    if (!is.null(parsed$estimate)) {
      if (!is.null(validation))
        stop("Give the validation either in mc(z, estimate) or through ",
             "validation =, not both.", call. = FALSE)
      validation <- parsed$estimate
    }
    z_levels <- parsed$z_levels
    x_levels <- parsed$x_levels
    x_names  <- colnames(parsed$x)
    check_labels <- .mcglm_formula_labels(formula)
  } else {
    # Matrix interface: first arg is y. Coefficients keep the positional
    # gamma/alpha names; no factor-level bookkeeping applies.
    y <- formula
    z_levels <- NULL
    x_levels <- NULL
    x_names  <- NULL
    check_labels <- list(z = "z_hat", covariates = NULL)
  }

  if (!is.null(Pi))
    Pi <- .mcglm_align_Pi(.validate_mc_matrix(Pi, "Pi"), z_levels)
  .mcglm_check_response(y)
  # an estimate_mc() object of an internal audit is tied to the rows it was
  # built on and cannot follow dropped or expanded ones
  if (!is.null(rw) && inherits(validation, "mc_estimate") &&
      identical(validation$validation$type, "internal"))
    stop(if (length(na_omit))
           paste0(.mcglm_missing_label(rw), " dropped") else
           "The grouped binomial response is fitted as its 0/1 rows",
         ", but the estimate_mc() object was built on the original rows of ",
         "an internal validation sample. Give the validation sample itself ",
         "(validation = validation_sample(...))",
         if (length(na_omit)) ", or remove the incomplete rows first",
         ".", call. = FALSE)
  if (!is.null(fix_omega) &&
      !(is.logical(fix_omega) && length(fix_omega) == 1L && !is.na(fix_omega)))
    stop("fix_omega must be TRUE, FALSE or NULL.", call. = FALSE)
  n_obs <- if (is.matrix(y)) nrow(y) else length(y)
  .check_probability <- function(value, name) {
    if (is.null(value)) return(invisible(NULL))
    if (!is.numeric(value) || !(length(value) %in% c(1L, n_obs)) ||
        any(!is.finite(value)) || any(value < 0 | value > 1))
      stop(name, " must be one finite probability in [0, 1] or, for ",
           "covariate-dependent misclassification, one per observation ",
           "(length ", n_obs, ").", call. = FALSE)
    invisible(NULL)
  }
  .check_probability(p01, "p01")
  .check_probability(p10, "p10")
  if (!is.null(pi_z) &&
      (!is.numeric(pi_z) || !length(pi_z) || any(!is.finite(pi_z)) ||
       any(pi_z < 0 | pi_z > 1)))
    stop("pi_z must contain finite probabilities in [0, 1].", call. = FALSE)
  # a pi_z named by the levels of the mc() variable is matched by name
  pi_z <- .mcglm_align_pi_z(pi_z, z_levels)
  per_obs_rates <- length(p01) > 1L || length(p10) > 1L
  if (per_obs_rates && !is.null(Pi))
    stop("Give per-observation p01 and p10 without Pi (including a ",
         "matrix in mc()); Pi describes misclassification that is the same ",
         "for every observation.", call. = FALSE)
  .mc_check_formula(misclass_formula, "misclass_formula")
  .mc_check_formula(prevalence_formula, "prevalence_formula")
  has_formula <- !is.null(misclass_formula) || !is.null(prevalence_formula)
  if (has_formula && is.null(validation))
    stop("misclass_formula and prevalence_formula are estimated from a ",
         "validation sample (validation = ); for known covariate-dependent ",
         "probabilities give p01, p10 and pi_z per observation.",
         call. = FALSE)
  if (!is.null(validation) && (per_obs_rates || length(pi_z) == n_obs))
    stop("Per-observation p01, p10 or pi_z cannot be combined with a ",
         "validation sample; with validation, model the probabilities ",
         "through misclass_formula and prevalence_formula.", call. = FALSE)

  # --- Validation sample: probabilities are estimated, not supplied ---
  if (!is.null(validation)) {
    supplied <- c(Pi = !is.null(Pi), p01 = !is.null(p01),
                  p10 = !is.null(p10), pi_z = !is.null(pi_z))
    estimated_by <- intersect(method, .mcglm_validated_methods)
    if (length(estimated_by) && any(supplied))
      stop("With a validation sample, method(s) ",
           paste(estimated_by, collapse = ", "), " estimate the ",
           "misclassification probabilities from it; remove ",
           paste(names(supplied)[supplied], collapse = ", "),
           " (including a matrix given in mc()).", call. = FALSE)
    .mcglm_check_z_hat(z_hat)
    if (inherits(validation, "mc_estimate")) {
      if (has_formula)
        stop("The estimate_mc() object already fixes the misclassification ",
             "and prevalence models; give misclass_formula and ",
             "prevalence_formula to estimate_mc() instead.", call. = FALSE)
      if (!is.null(K) && K != validation$K)
        stop("K = ", K, " differs from the estimate_mc() object's K = ",
             validation$K, ".", call. = FALSE)
      K <- validation$K
    } else {
      K_v <- K
      if (is.null(K_v)) {
        unique_z <- sort(unique(as.integer(z_hat)))
        K_v <- if (all(unique_z %in% c(0L, 1L))) 2L else length(unique_z)
      }
      validation <- .estimate_mc_codes(
        as_validation_sample(validation), as.integer(z_hat),
        .mcglm_model_levels(z_levels, K_v), main_weights = weights,
        control = mc_control, data = data,
        misclass_formula = misclass_formula,
        prevalence_formula = prevalence_formula)
    }
    if (isTRUE(validation$rowwise)) {
      if (any(supplied))
        stop("With a misclassification or prevalence model the ",
             "probabilities are estimated from the validation sample; ",
             "remove ", paste(names(supplied)[supplied], collapse = ", "),
             " (including a matrix given in mc()).", call. = FALSE)
      if ("onestep" %in% method)
        stop("method = 'onestep' assumes constant misclassification ",
             "probabilities and prevalence; with misclass_formula or ",
             "prevalence_formula use 'sub', 'ec', 'cs', 'bca', 'bcm' or ",
             "'cs_akn'.", call. = FALSE)
      .mcglm_check_prevalence_vars(validation, method)
      validation <- .mc_complete_designs(validation, data, length(z_hat))
      .mcglm_check_estimate(validation, as.integer(z_hat), validation$K,
                            weights)
      if (validation$K == 2L) {
        # per-row probabilities at the main-study rows
        par_i <- .mc_with_rows(validation$map(validation$eta),
                               as.integer(z_hat), validation)
        p01  <- par_i$p01_i
        p10  <- par_i$p10_i
        pi_z <- par_i$rho_i
        Pi   <- NULL
      } else {
        # averages; .mcglm_fit() gives bca/bcm/cs the per-row probabilities
        Pi   <- unname(validation$Pi)
        pi_z <- unname(validation$pi)
      }
    } else {
      if (any(supplied))
        .mc_check_supplied(validation, validation$K, Pi = Pi, pi_z = pi_z,
                           p01 = p01, p10 = p10)
      if (!any(supplied)) {
        Pi   <- unname(validation$Pi)
        pi_z <- unname(if (validation$K == 2L) validation$pi[2L] else
          validation$pi)
      }
    }
  }

  # --- Derive p01/p10 from 2x2 Pi ---
  if (!is.null(Pi) && nrow(Pi) == 2L) {
    if (is.null(p01)) p01 <- Pi[2, 1]
    if (is.null(p10)) p10 <- Pi[1, 2]
  }

  # --- Estimate pi_z from observed data + Pi if not supplied ---
  pi_em <- FALSE
  if (is.null(pi_z) && !is.null(Pi) && !is.null(z_hat)) {
    .mcglm_check_z_hat(z_hat)
    # invalid weights are reported by .mcglm_fit(); use only valid ones here
    w_pi <- if (is.numeric(weights) && length(weights) == length(z_hat) &&
                all(is.finite(weights)) && all(weights > 0))
      as.numeric(weights)
    pi_z <- .mcglm_estimate_pi_z(as.integer(z_hat), Pi, w = w_pi)
    pi_em <- TRUE
  }

  # --- Derive c1/c2 from (p01, p10, pi_z) ---
  c1 <- NULL
  c2 <- NULL
  if (!is.null(p01) && !is.null(pi_z))
    c1 <- p01 * (1 - pi_z)
  if (!is.null(p01) && !is.null(p10) && !is.null(pi_z))
    c2 <- p01 * (1 - pi_z) - p10 * pi_z

  # --- Core fitting ---
  out <- .mcglm_fit(y = y, z_hat = z_hat, x = x, family = family,
                    method = method, p01 = p01, p10 = p10, pi_z = pi_z,
                    Pi = Pi, K = K, c1 = c1, c2 = c2, iterate = iterate,
                    jacobian = jacobian,
                    fix_omega = fix_omega,
                    vcov_corrected = vcov_corrected,
                    weights = weights, J = J,
                    homoskedastic = homoskedastic,
                    optim_control = optim_control,
                    z_levels = z_levels, x_names = x_names,
                    validation = validation, mc_control = mc_control,
                    check_labels = check_labels, pi_em = pi_em)
  out$call     <- cl
  out$formula  <- formula_obj
  out$z_levels <- z_levels
  out$x_levels <- x_levels
  if (!is.null(na_omit)) out$na.action <- na_omit
  if (!is.null(trials))  out$trials <- trials
  if (!is.null(out$mc_estimate) &&
      mc_control$variance %in% c("bootstrap", "posterior"))
    out <- .mcglm_replicate(out, args0)
  out
}


#' Names used by the covariate checks of mcglm()
#'
#' @param formula The model formula.
#' @return List with \code{z} (the variable in \code{mc()}) and
#'   \code{covariates} (the other right-hand-side terms).
#' @keywords internal
.mcglm_formula_labels <- function(formula) {
  tt <- stats::terms(formula, specials = "mc")
  labels <- attr(tt, "term.labels")
  is_mc <- grepl("^mc\\(", labels)
  list(z = deparse(str2lang(labels[is_mc][1L])[[2L]]),
       covariates = labels[!is_mc])
}


#' Category labels of an mcglm model
#'
#' The levels of a factor or character \code{mc()} variable, otherwise the
#' integer codes \code{"0", ..., "K-1"}.
#' @keywords internal
.mcglm_model_levels <- function(z_levels, K) {
  if (!is.null(z_levels) && length(z_levels) == K) as.character(z_levels)
  else as.character(seq_len(K) - 1L)
}


#' Validate z_hat coding for the mcglm matrix interface
#' @keywords internal
.mcglm_check_z_hat <- function(z_hat) {
  if (is.factor(z_hat))
    stop("z_hat must be an integer vector coded 0, ..., K-1, not a factor ",
         "(as.integer(factor) is 1-based and would distort the estimates).",
         call. = FALSE)
  if (any(!is.finite(z_hat)) || any(z_hat != round(z_hat)))
    stop("z_hat must contain finite integer codes 0, ..., K-1.",
         call. = FALSE)
  invisible(TRUE)
}

#' Rows of an mcglm() fit
#'
#' \code{mcglm()} drops the rows with a missing value (\code{NA} or
#' \code{NaN}) in the response, the \code{mc()} variable or a covariate, as
#' \code{glm()} does under the default \code{na.action = na.omit}
#' (\code{options(na.action = "na.fail")} makes them an error instead), and
#' turns a grouped binomial response into its 0/1 rows: \code{y = 1} with
#' frequency weight successes and \code{y = 0} with frequency weight
#' failures. A grouped response is \code{cbind(successes, failures)} in a
#' formula, or a proportion with a whole number of successes in
#' \code{weights} = trials.
#' @param formula The model formula, or the response vector (matrix
#'   interface).
#' @param data The data frame of the formula interface.
#' @param family,weights As in \code{mcglm()}.
#' @param z_hat,x Proxy and covariate matrix of the matrix interface.
#' @return \code{NULL} when the rows are used as they are, otherwise a list
#'   with \code{n} (rows given), \code{row} (source row of each row of the
#'   fit), \code{dropped} (rows with a missing value), \code{missing} (their
#'   number by source: response, proxy, covariates), \code{name} (the
#'   response column) and, for a grouped response, the 0/1 response
#'   \code{y}, the frequency weights \code{wt} and, for \code{cbind()}, the
#'   \code{formula} with the response replaced by the column \code{name}.
#' @keywords internal
.mcglm_response_rows <- function(formula, data, family, weights,
                                 z_hat = NULL, x = NULL) {
  name <- NULL
  counts <- NULL          # cbind(successes, failures)
  is_formula <- inherits(formula, "formula")
  y <- if (is_formula) {
    if (!is.data.frame(data) || length(formula) < 3L) return(NULL)
    lhs <- formula[[2L]]
    if (is.call(lhs) && identical(lhs[[1L]], as.name("cbind"))) {
      counts <- .mcglm_cbind_response(lhs, data, environment(formula), family)
      counts[, 1L] + counts[, 2L]       # NA where either count is missing
    } else {
      name <- .mcglm_response_name(lhs)
      .mcglm_response_value(lhs, data, environment(formula))
    }
  } else {
    formula
  }
  if (is.null(y) || !is.null(dim(y)) || !is.numeric(y)) return(NULL)
  n <- length(y)
  na_y <- is.na(y)
  na_z <- na_x <- rep(FALSE, n)
  if (is_formula) {
    mis <- .mcglm_formula_missing(formula, data)
    if (!is.null(mis)) {
      na_z <- mis$z
      na_x <- mis$x
    }
  } else {
    if (length(z_hat) == n && !is.factor(z_hat)) na_z <- is.na(z_hat)
    if (!is.null(x) && NROW(x) == n && (is.numeric(x) || is.logical(x)))
      na_x <- rowSums(is.na(as.matrix(x))) > 0
  }
  keep <- !(na_y | na_z | na_x)
  missing <- c(response = sum(na_y), proxy = sum(na_z),
               covariates = sum(na_x))
  if (!all(keep) && identical(getOption("na.action"), "na.fail"))
    stop(if (missing[["proxy"]] == 0L && missing[["covariates"]] == 0L)
           paste0("The response has ", sum(!keep), " missing value(s)") else
           paste0(sum(!keep), " row(s) have missing values (",
                  .mcglm_missing_counts(missing, is_formula), ")"),
         " and options(na.action = \"na.fail\") is set.", call. = FALSE)
  row <- which(keep)
  out <- list(n = n, row = row, dropped = which(!keep), name = name,
              missing = missing, by_formula = is_formula)

  fam <- if (is.character(family) && identical(family, "multinomial")) "" else
    tryCatch(.normalize_family(family)$family, error = function(e) "")
  w <- if (is.numeric(weights) && length(weights) == n) weights[row] else NULL
  if (!is.null(counts)) {
    # cbind(successes, failures): frequency weights multiply the counts
    if (!is.null(weights) && is.null(w))
      stop("weights must be numeric of length ", n, ".", call. = FALSE)
    s  <- counts[row, 1L]
    f  <- counts[row, 2L]
    if (!is.null(w)) {
      if (any(!is.finite(w)) || any(w <= 0))
        stop("weights must contain only finite positive values")
      s <- s * w
      f <- f * w
    }
    i1 <- which(s > 0)
    i0 <- which(f > 0)
    out$row <- row[c(i1, i0)]
    out$y   <- rep(c(1, 0), c(length(i1), length(i0)))
    out$wt  <- c(s[i1], f[i0])
    out$name <- make.unique(c(names(data), ".mcglm_y"))[length(data) + 1L]
    out$formula <- formula
    out$formula[[2L]] <- as.name(out$name)
    return(out)
  }
  yk <- y[row]
  grouped <- fam %in% c("binomial", "quasibinomial") && !is.null(w) &&
    length(yk) && all(is.finite(yk)) && all(yk >= 0 & yk <= 1) &&
    any(yk != 0 & yk != 1) && all(is.finite(w)) && all(w > 0) &&
    all(abs(w * yk - round(w * yk)) <= 1e-6 * pmax(1, w))
  if (grouped) {
    s  <- round(w * yk)
    f  <- w - s
    i1 <- which(s > 0)
    i0 <- which(f > 1e-8)
    out$row <- row[c(i1, i0)]
    out$y   <- rep(c(1, 0), c(length(i1), length(i0)))
    out$wt  <- c(s[i1], f[i0])
  } else if (all(keep)) {
    return(NULL)
  }
  out
}

#' Response of the formula interface
#'
#' The left-hand side is a column of \code{data} or, as in \code{glm()}, an
#' expression evaluated in it (e.g. \code{I(successes / trials)} or
#' \code{log(y)}). A column whose name is the deparsed expression takes
#' precedence, so that rows prepared by \code{.mcglm_response_rows} are
#' found again.
#' @param lhs The left-hand side of the formula.
#' @param data,env Where it is evaluated.
#' @return \code{.mcglm_response_name}: the label of the response.
#'   \code{.mcglm_response_value}: its values, or \code{NULL} when it is
#'   neither a column nor an expression that evaluates to one value per row.
#' @keywords internal
.mcglm_response_value <- function(lhs, data, env) {
  y <- data[[.mcglm_response_name(lhs)]]
  if (!is.null(y) || !is.call(lhs)) return(y)
  y <- tryCatch(eval(lhs, data, env), error = function(e) NULL)
  if (is.null(y) || !is.null(dim(y)) || length(y) != NROW(data)) return(NULL)
  if (inherits(y, "AsIs")) y <- unclass(y)
  y
}

#' @rdname dot-mcglm_response_value
#' @keywords internal
.mcglm_response_name <- function(lhs)
  paste(deparse(lhs, width.cutoff = 500L), collapse = "")

#' Counts of a cbind(successes, failures) response
#'
#' @param lhs The left-hand side of the formula, a call to \code{cbind}.
#' @param data,env Where it is evaluated.
#' @param family The family of the fit; it must be binomial.
#' @return An n x 2 matrix of whole, non-negative counts (\code{NA} kept).
#' @keywords internal
.mcglm_cbind_response <- function(lhs, data, env, family) {
  fam <- if (is.character(family) && identical(family, "multinomial")) "" else
    tryCatch(.normalize_family(family)$family, error = function(e) "")
  if (!fam %in% c("binomial", "quasibinomial"))
    stop("A cbind(successes, failures) response needs family = binomial.",
         call. = FALSE)
  Y <- tryCatch(eval(lhs, data, env), error = function(e)
    stop("The response ", deparse(lhs)[1L], " could not be evaluated: ",
         conditionMessage(e), call. = FALSE))
  if (!is.numeric(Y) || !is.matrix(Y) || ncol(Y) != 2L ||
      nrow(Y) != nrow(data))
    stop("A cbind() response must have two numeric columns, successes and ",
         "failures, with one row per row of the data.", call. = FALSE)
  ok <- !is.na(Y)
  if (any(!is.finite(Y[ok])) || any(Y[ok] < 0) ||
      any(abs(Y[ok] - round(Y[ok])) > 1e-8))
    stop("The successes and failures of a cbind() response must be ",
         "non-negative whole numbers.", call. = FALSE)
  Y[ok] <- round(Y[ok])
  unname(Y)
}

#' Rows of a formula fit with a missing proxy or covariate
#'
#' @param formula,data The model formula and its data.
#' @return \code{NULL} when the formula cannot be read here (the parser
#'   then reports why), otherwise a list of two logical vectors: \code{z}
#'   (the \code{mc()} variable is missing) and \code{x} (a variable of the
#'   other terms is missing).
#' @keywords internal
.mcglm_formula_missing <- function(formula, data) {
  tryCatch({
    tt <- stats::terms(formula, specials = "mc", data = data)
    idx <- attr(tt, "specials")$mc
    if (length(idx) != 1L) return(NULL)
    mc_call <- as.list(attr(tt, "variables"))[-1L][[idx]]
    z <- data[[as.character(mc_call[[2L]])]]
    if (is.null(z)) return(NULL)
    term <- which(attr(tt, "factors")[idx, , drop = TRUE] != 0)
    x_terms <- stats::drop.terms(tt, term, keep.response = FALSE)
    mf <- stats::model.frame(x_terms, data = data, na.action = stats::na.pass)
    list(z = is.na(z),
         x = if (ncol(mf)) !stats::complete.cases(mf) else rep(FALSE, nrow(data)))
  }, error = function(e) NULL)
}

#' Wording for the rows dropped for missing values
#' @param rw Value of \code{.mcglm_response_rows}.
#' @keywords internal
.mcglm_missing_label <- function(rw) {
  k <- length(rw$dropped)
  m <- rw$missing
  if (is.null(m) || (m[["proxy"]] == 0L && m[["covariates"]] == 0L))
    return(paste0(k, " row(s) with a missing response were"))
  paste0(k, " row(s) with missing values (",
         .mcglm_missing_counts(m, isTRUE(rw$by_formula)), ") were")
}

#' @rdname dot-mcglm_missing_label
#' @param missing Number of rows by source.
#' @param formula_interface Whether the fit used a formula.
#' @keywords internal
.mcglm_missing_counts <- function(missing, formula_interface = TRUE) {
  lab <- c(response = "response",
           proxy = if (formula_interface) "mc() variable" else "z_hat",
           covariates = if (formula_interface) "covariates" else "x")
  keep <- missing > 0L
  paste0(lab[names(missing)[keep]], ": ", missing[keep], collapse = ", ")
}

#' Note on dropped rows for print() and summary()
#' @param na_action The \code{na.action} component of a fit.
#' @keywords internal
.mcglm_dropped_note <- function(na_action) {
  m <- attr(na_action, "missing")
  k <- length(na_action)
  if (is.null(m) || (m[["proxy"]] == 0L && m[["covariates"]] == 0L))
    return(paste0(k, " row(s) dropped: missing response"))
  paste0(k, " row(s) dropped: missing values (",
         .mcglm_missing_counts(m), ")")
}

#' Internal validation sample for the rows of the fit
#'
#' @param val An internal \code{"mc_validation"} object.
#' @param row Source row of each row of the fit (rows may be left out, or
#'   appear twice for a grouped binomial response).
#' @return The validation sample with \code{index} pointing at the rows of
#'   the fit; validated units on dropped rows leave the audit.
#' @keywords internal
.mc_rows_validation <- function(val, row) {
  pos <- which(row %in% val$index)
  src <- match(row[pos], val$index)
  validation_sample(val$z[src], index = pos, weights = val$weights[src],
                    strata = if (val$strata_type == "z_hat") "z_hat"
                             else val$strata[src],
                    estimator = val$estimator, N = val$N,
                    N_strata = val$N_strata)
}

#' Check the response of mcglm()
#'
#' Rows with a missing response have been dropped by then; an infinite
#' response is an error, as in \code{glm()}.
#' @keywords internal
.mcglm_check_response <- function(y) {
  if (is.null(y) || !length(y))
    stop("The response is empty (after dropping rows with a missing ",
         "response, if any).", call. = FALSE)
  if (is.factor(y) || is.character(y))
    stop("The response must be numeric (0/1 for the binomial family), not ",
         "a factor or character vector.", call. = FALSE)
  bad <- !is.finite(suppressWarnings(as.numeric(y)))
  if (any(bad))
    stop("The response has ", sum(bad), " missing or non-finite value(s) ",
         "(first at row ", which(bad)[1L], ").", call. = FALSE)
  invisible(TRUE)
}

#' Match a labelled misclassification matrix to the levels of the proxy
#'
#' A \code{Pi} without dimnames is used by position (rows and columns in
#' the order of the factor levels, or of the codes \code{0, ..., K-1}).
#' When \code{Pi} has row or column names and the proxy is a factor or
#' character variable, they must be the levels: \code{Pi} is reordered to
#' the level order by name, and names that are not the levels are an error
#' (as in \code{\link{simex}}).
#' @param Pi Validated K x K matrix.
#' @param z_levels Levels of the \code{mc()} variable, or \code{NULL} for an
#'   integer-coded proxy (labels cannot be checked then, except that names
#'   that are a permutation of \code{"0", ..., "K-1"} are matched).
#' @param variable Name of the \code{mc()} variable, for messages.
#' @return \code{Pi} in the order of the levels.
#' @keywords internal
.mcglm_align_Pi <- function(Pi, z_levels = NULL, variable = "z_hat") {
  K <- nrow(Pi)
  rn <- rownames(Pi)
  cn <- colnames(Pi)
  if (is.null(rn) && is.null(cn)) return(Pi)
  coded <- is.null(z_levels)
  lv <- if (coded) as.character(seq_len(K) - 1L) else as.character(z_levels)
  if (length(lv) != K) return(Pi)      # dimension mismatch is reported later
  is_perm <- function(nm) is.null(nm) || (!anyDuplicated(nm) && setequal(nm, lv))
  if (!is_perm(rn) || !is_perm(cn)) {
    # integer codes carry no labels: a named Pi cannot be checked
    if (coded) return(Pi)
    bad <- if (!is_perm(cn)) list("column", cn) else list("row", rn)
    stop("mc(", variable, "): ", bad[[1L]], " names of Pi (",
         paste(bad[[2L]], collapse = ", "), ") do not match the levels of '",
         variable, "' (", paste(lv, collapse = ", "), "). Name the rows ",
         "(proxy category) and columns (true category) of Pi by the levels, ",
         "or remove the dimnames to use Pi by position.", call. = FALSE)
  }
  # rows and columns are each matched by their own names; an unnamed
  # dimension follows the named one
  ro <- if (is.null(rn)) match(lv, cn) else match(lv, rn)
  co <- if (is.null(cn)) match(lv, rn) else match(lv, cn)
  Pi <- Pi[ro, co, drop = FALSE]
  dimnames(Pi) <- list(lv, lv)
  Pi
}

#' Match a labelled prevalence vector to the levels of the proxy
#'
#' The counterpart of \code{.mcglm_align_Pi} for \code{pi_z} with K > 2
#' classes: an unnamed \code{pi_z} is used by position (the order of the
#' factor levels); a \code{pi_z} named by the levels is reordered to the
#' level order, and other names are an error.
#' @param pi_z Prevalence vector or \code{NULL}.
#' @param z_levels Levels of the \code{mc()} variable, or \code{NULL} for an
#'   integer-coded proxy.
#' @return \code{pi_z} in the order of the levels.
#' @keywords internal
.mcglm_align_pi_z <- function(pi_z, z_levels = NULL) {
  nm <- names(pi_z)
  if (is.null(nm) || is.null(z_levels) || length(z_levels) < 3L ||
      length(pi_z) != length(z_levels))
    return(pi_z)
  lv <- as.character(z_levels)
  if (anyDuplicated(nm) || !setequal(nm, lv))
    stop("names of pi_z (", paste(nm, collapse = ", "), ") do not match ",
         "the levels of the mc() variable (", paste(lv, collapse = ", "),
         "). Name pi_z by the levels, or remove the names to use it by ",
         "position.", call. = FALSE)
  pi_z[lv]
}

#' Parse mcglm formula extracting mc() term
#' @keywords internal
.mcglm_parse_formula <- function(formula, data, env, require_y = TRUE,
                                 z_levels = NULL, x_levels = NULL) {
  if (is.null(data))
    stop("'data' argument is required when using the formula interface.")

  lhs <- formula[[2]]
  # Extract response (optional for prediction on new data)
  y_name <- .mcglm_response_name(lhs)
  y <- .mcglm_response_value(lhs, data, env)
  if (is.null(y) && require_y)
    stop("Response variable '", y_name, "' not found in data.")

  # Let R's formula machinery identify mc() and preserve ordinary formula
  # semantics (intercept removal, transformations, interactions, contrasts).
  tt <- terms(formula, specials = "mc", data = data)
  special_idx <- attr(tt, "specials")$mc
  if (length(special_idx) != 1L)
    stop("Formula must contain exactly one mc() term, e.g., y ~ mc(z, Pi) + x")

  variables <- as.list(attr(tt, "variables"))[-1L]
  mc_call <- variables[[special_idx]]
  if (!is.call(mc_call) || !identical(mc_call[[1L]], as.name("mc")) ||
      length(mc_call) < 2L || !is.symbol(mc_call[[2L]]))
    stop("mc() must contain a bare variable name, e.g. mc(z, Pi).",
         call. = FALSE)

  factors <- attr(tt, "factors")
  mc_term_idx <- which(factors[special_idx, , drop = TRUE] != 0)
  if (length(mc_term_idx) != 1L || attr(tt, "order")[mc_term_idx] != 1L)
    stop("mc() must appear as one bare main-effect term; interactions and ",
         "transformations involving mc() are not supported.", call. = FALSE)

  var_name <- as.character(mc_call[[2L]])
  # Pi may instead be supplied to mcglm()/a wrapper, and prediction does not
  # need it. Preserve the existing behavior that an unresolvable expression
  # yields NULL and is validated later by the fitting caller when required.
  mat_val <- if (length(mc_call) >= 3L) {
    tryCatch(eval(mc_call[[3L]], data, env), error = function(e) NULL)
  } else {
    NULL
  }
  estimate <- NULL
  if (inherits(mat_val, "mc_estimate")) {
    estimate <- mat_val
    mat_val <- NULL
  }
  mc_info <- list(variable = var_name,
                  Pi = if (is.null(mat_val)) NULL else as.matrix(mat_val))

  # Remove the mc() term without reconstructing the formula from strings.
  # This retains the original intercept, contrast, and environment metadata.
  x_terms <- stats::drop.terms(tt, mc_term_idx, keep.response = FALSE)

  # Get z_hat from data
  z_var <- data[[mc_info$variable]]
  if (is.null(z_var))
    stop("mc() variable '", mc_info$variable, "' not found in data.")

  Pi <- mc_info$Pi

  # Convert z to 0-based integer. When reference levels are supplied
  # (prediction on new data), recode AGAINST THEM: a factor in new data
  # carries its own level set/order, and coding by that would silently
  # mis-map categories.
  if (is.factor(z_var) || is.character(z_var)) {
    if (is.null(z_levels)) {
      if (is.character(z_var)) z_var <- factor(z_var)
      z_levels <- levels(z_var)
      z_hat <- as.integer(z_var) - 1L
    } else {
      idx <- match(as.character(z_var), z_levels)
      if (anyNA(idx))
        stop("mc() variable '", mc_info$variable, "' has level(s) ",
             paste0("'", unique(as.character(z_var)[is.na(idx)]), "'",
                    collapse = ", "),
             " not present in the training levels (",
             paste(z_levels, collapse = ", "), ").", call. = FALSE)
      z_hat <- idx - 1L
    }
  } else {
    if (!is.null(z_levels))
      z_levels <- NULL  # integer coding: levels do not apply
    .mcglm_check_z_hat(z_var)
    z_hat <- as.integer(z_var)
  }

  # Determine K (reference levels, when supplied, fix K regardless of
  # which categories happen to appear in this particular data set)
  K <- if (!is.null(Pi)) nrow(Pi)
       else if (!is.null(estimate)) estimate$K
       else if (!is.null(z_levels)) length(z_levels)
       else length(unique(z_hat))

  # Validate Pi when provided; a labelled Pi is matched to the levels of
  # the mc() variable by name
  if (!is.null(Pi)) {
    Pi <- .mcglm_align_Pi(.validate_mc_matrix(Pi, "Pi"), z_levels,
                          variable = mc_info$variable)
  }

  # Build x matrix from remaining terms; x_levels (when supplied) recode
  # factor covariates in new data against the training levels, exactly
  # like predict.lm()'s xlev mechanism
  mf <- model.frame(x_terms, data = data, xlev = x_levels,
                    na.action = na.pass)
  if (anyNA(mf))
    stop("Covariates contain missing values after applying the ",
         "training factor levels; check for NA values or factor ",
         "levels not seen during fitting.", call. = FALSE)
  x <- model.matrix(x_terms, data = mf)
  x_levels_out <- .getXlevels(attr(mf, "terms"), mf)
  if (is.null(x_levels_out)) x_levels_out <- list()

  out <- list(y = if (is.null(y)) NULL else as.numeric(y),
              z_hat = z_hat, x = x, Pi = Pi, K = K,
              z_levels = z_levels,
              x_levels = if (is.null(x_levels)) x_levels_out else x_levels)
  # Only present for mc(z, estimate_mc_object), keeping the exported
  # mc_parse_formula() value unchanged otherwise.
  if (!is.null(estimate)) out$estimate <- estimate
  out
}


#' Core mcglm fitting (internal, called by mcglm after dispatch)
#' @keywords internal
.mcglm_fit <- function(y, z_hat, x, family = "poisson",
                       method = c("naive", "bca", "bcm", "sub"),
                       p01 = NULL, p10 = NULL, pi_z = NULL,
                       Pi = NULL, K = NULL,
                       c1 = NULL, c2 = NULL,
                       iterate = FALSE,
                       jacobian = c("analytical", "numerical"),
                       fix_omega = NULL,
                       vcov_corrected = TRUE,
                       weights = NULL,
                       J = NULL,
                       homoskedastic = TRUE,
                       optim_control = list(),
                       z_levels = NULL,
                       x_names = NULL, validation = NULL,
                       mc_control = control_mc(),
                       check_labels = list(z = "z_hat",
                                           covariates = NULL),
                       pi_em = FALSE) {

  # --- input validation ---
  .mcglm_check_response(y)
  y     <- as.numeric(y)
  .mcglm_check_z_hat(z_hat)
  z_hat <- as.integer(z_hat)
  x     <- as.matrix(x)
  n     <- length(y)
  jacobian <- match.arg(jacobian)
  method <- match.arg(method,
                      c("naive", "bca", "bcm", "cs", "cs_akn", "sub",
                        "ec", "il", "onestep"),
                      several.ok = TRUE)

  stopifnot(nrow(x) == n, length(z_hat) == n)

  # --- validate frequency weights ---
  wt <- NULL
  if (!is.null(weights)) {
    wt <- as.numeric(weights)
    if (length(wt) != n)
      stop("weights must have length n (", n, "), got ", length(wt))
    if (any(!is.finite(wt)) || any(wt <= 0))
      stop("weights must contain only finite positive values")
  }

  # --- multinomial family ---
  is_multinomial <- is.character(family) && family == "multinomial"
  if (is_multinomial) {
    unsupported <- setdiff(method, c("naive", "onestep"))
    if (length(unsupported) > 0)
      stop("For multinomial family, only 'naive' and 'onestep' methods are ",
           "supported. Unsupported: ", paste(unsupported, collapse = ", "))
    if ("cs_akn" %in% method)
      stop("'cs_akn' is not supported for multinomial responses (AKN98 ",
           "covers univariate-response GLMs only).")
    y <- as.integer(y)
    if (is.null(J)) J <- length(unique(y))
    if (any(y < 0L) || any(y >= J))
      stop("For multinomial, y must be integers in {0, ..., J-1}")
  } else {
    family <- .normalize_family(family)
  }

  # A binomial response that is not 0/1. Whole numbers of successes in
  # weights = trials were turned into 0/1 rows by mcglm(); what is left is
  # a fractional response, for which the estimating-equation methods are
  # quasi-likelihood fits with weights read as frequencies.
  grouped <- !is_multinomial &&
    family$family %in% c("binomial", "quasibinomial") && any(y != 0 & y != 1)
  if (grouped && any(y < 0 | y > 1))
    stop("For the binomial family the response must be 0/1 or a proportion ",
         "in [0, 1].", call. = FALSE)
  if (grouped && !is.null(wt) && any(wt != 1))
    warning("mcglm(): the binomial response is not 0/1 and weights * y is ",
            "not a whole number of successes, so the weights are read as ",
            "frequencies of a fractional response. If they are numbers of ",
            "trials, give the unrounded proportions (successes / trials); ",
            "otherwise the standard errors are too small.", call. = FALSE)
  if (grouped && any(c("ec", "il") %in% method))
    stop("'ec' and 'il' with family = binomial need a 0/1 response, or a ",
         "proportion with a whole number of successes in weights = trials; ",
         "a fractional response has no binomial likelihood.", call. = FALSE)
  if (grouped && "onestep" %in% method)
    warning("mcglm(): method 'onestep' maximises a Bernoulli mixture ",
            "likelihood, which a fractional response does not have; its ",
            "estimates and standard errors are unreliable here. Use 'sub', ",
            "'cs' or 'cs_akn'.", call. = FALSE)

  # Determine binary vs multicategory. Prefer Pi: length(unique(z_hat))
  # undercounts K when a category is unobserved in the sample.
  if (is.null(K)) {
    if (!is.null(Pi)) {
      K <- nrow(Pi)
    } else {
      unique_z <- sort(unique(z_hat))
      K <- if (all(unique_z %in% c(0L, 1L))) 2L else length(unique_z)
    }
  }
  is_binary <- (K == 2L)

  # ec/il use the full class densities: check the response before fitting.
  if (any(c("ec", "il") %in% method) && !is_multinomial)
    invisible(.mcglm_ec_model(y, x, K, family))

  if (!is.null(pi_z)) {
    expected <- if (is_binary) unique(c(1L, n)) else K
    if (!(length(pi_z) %in% expected))
      stop("pi_z must have length ", paste(expected, collapse = " or "),
           " for K = ", K, ".", call. = FALSE)
    if (!is_binary && abs(sum(pi_z) - 1) > 1e-6)
      stop("For K > 2, pi_z must sum to 1.", call. = FALSE)
  }

  if (any(z_hat < 0L) || any(z_hat >= K))
    stop("z_hat must be coded 0, ..., K-1 (K = ", K, "); got values in [",
         min(z_hat), ", ", max(z_hat), "]. 1-based coding silently ",
         "distorts binary estimates and indexes out of bounds for K > 2.",
         call. = FALSE)

  # A category declared in Pi/K but absent from z_hat makes its gamma
  # non-identifiable (empty dummy column -> NA), and the drift terms of
  # bca/bcm/cs depend on that gamma, so the whole correction is
  # infeasible. Fail here with the actual cause instead of the
  # downstream singular-matrix / non-finite errors.
  z_counts <- tabulate(z_hat + 1L, nbins = K)
  if (any(z_counts == 0L)) {
    empty <- which(z_counts == 0L) - 1L
    lab <- if (!is.null(z_levels) && length(z_levels) == K) {
      paste0("'", z_levels[empty + 1L], "' (code ", empty, ")")
    } else {
      paste0("code ", empty)
    }
    stop("Category ", paste(lab, collapse = ", "), " of z_hat has no ",
         "observations, but K = ", K, " (from Pi or the K argument). ",
         "Its gamma coefficient is not identifiable and the ",
         "misclassification correction depends on it. Either collapse ",
         "Pi to the observed categories (drop the row and column, then ",
         "renormalize the columns to sum to 1) or check the factor ",
         "level coding of z_hat.", call. = FALSE)
  }

  # Per-observation (covariate-dependent) probabilities: K = 2 only, and
  # only for the methods whose estimating functions are built row by row.
  per_obs <- .mcglm_per_obs(p01, p10, pi_z, K = K)
  if (!is_binary && (length(p01) > 1L || length(p10) > 1L))
    stop("Per-observation p01 and p10 are available for K = 2 only.",
         call. = FALSE)
  if (per_obs) {
    if (is_multinomial)
      stop("Per-observation p01, p10 or pi_z are not supported for ",
           "family = 'multinomial'.", call. = FALSE)
    if ("onestep" %in% method)
      stop("Per-observation p01, p10 or pi_z are not supported for method ",
           "'onestep'; use 'il', its equivalent with known probabilities.",
           call. = FALSE)
  }

  # --- one-step: fixed or free mixture weights ---
  # Supplied (or estimated) misclassification probabilities are used unless
  # free weights are asked for; they are never dropped silently.
  if ("onestep" %in% method) {
    have_omega <- !is.null(pi_z) &&
      if (is_binary) !is.null(p01) && !is.null(p10) else !is.null(Pi)
    if (is.null(fix_omega)) {
      fix_omega <- have_omega
    } else if (!fix_omega && have_omega && is.null(validation)) {
      message("mcglm(): method 'onestep' with fix_omega = FALSE estimates ",
              "the mixture weights from the data; the supplied ",
              "misclassification probabilities are not used by it. Omit ",
              "fix_omega (or set it to TRUE) to use them.")
    }
    fam_name <- if (is_multinomial) "multinomial" else family$family
    if (!fix_omega && fam_name %in% c("binomial", "quasibinomial",
                                      "multinomial"))
      warning("mcglm(): method 'onestep' with free mixture weights ",
              "(fix_omega = FALSE) is not identified by a categorical (",
              fam_name, ") response: a mixture of such distributions is ",
              "again one of them, so the weights and the coefficients are ",
              "separated only by the functional form in the covariates. ",
              "The estimates can be far from the truth and their standard ",
              "errors unreliable. Supply the misclassification ",
              "probabilities (Pi, or p01, p10 and pi_z) for fixed weights, ",
              "or use method 'ec' or 'il'.", call. = FALSE)
  } else if (is.null(fix_omega)) {
    fix_omega <- FALSE
  }

  # --- validate misclassification parameters ---
  needs_correction <- any(method %in% c("bca", "bcm", "cs", "cs_akn", "sub",
                                        "ec", "il", "onestep"))
  needs_cs_akn     <- "cs_akn" %in% method
  if (needs_correction) {
    if (is_binary) {
      needs_bca_bcm_cs <- any(method %in% c("bca", "bcm", "cs"))
      needs_onestep    <- "onestep" %in% method
      if (needs_bca_bcm_cs && (is.null(c1) || is.null(c2)))
        stop("For binary bca/bcm/cs, supply Pi or p01/p10/pi_z (or validation).")
      if (needs_onestep && fix_omega && (is.null(p01) || is.null(p10) || is.null(pi_z)))
        stop("For onestep with fix_omega=TRUE, supply p01, p10, and pi_z.")
      if (needs_cs_akn) {
        if (is.null(Pi)) {
          if (is.null(p01) || is.null(p10))
            stop("For binary cs_akn, supply Pi or both p01 and p10.")
          if (length(p01) == 1L && length(p10) == 1L)
            Pi <- matrix(c(1 - p01, p01, p10, 1 - p10), 2L, 2L)
        }
      }
    } else {
      needs_bca_bcm_cs <- any(method %in% c("bca", "bcm", "cs"))
      needs_onestep    <- "onestep" %in% method
      if (needs_bca_bcm_cs) {
        if (is.null(Pi) || is.null(pi_z))
          stop("For multicategory bca/bcm/cs, supply Pi and pi_z.")
        Pi   <- as.matrix(Pi)
        pi_z <- as.numeric(pi_z)
        stopifnot(nrow(Pi) == K, ncol(Pi) == K, length(pi_z) == K)
      }
      if (needs_onestep && fix_omega && (is.null(Pi) || is.null(pi_z)))
        stop("For multicategory onestep with fix_omega=TRUE, supply Pi and pi_z.")
      if (needs_cs_akn) {
        if (is.null(Pi))
          stop("For multicategory cs_akn, supply Pi.")
        Pi <- as.matrix(Pi)
        stopifnot(nrow(Pi) == K, ncol(Pi) == K)
      }
    }
  }

  # A validation sample (an estimate_mc() object by now) makes "sub" use
  # the estimated probabilities with a stacked sandwich and adds the
  # validation term to the "cs" covariance; bca/bcm use the estimated
  # probabilities as plug-ins.
  vd  <- NULL
  est <- NULL
  # probabilities of the K > 2 drift (per row with a validation model)
  Pi_fit <- Pi
  pi_fit <- pi_z
  if (!is.null(validation)) {
    # mcglm() has turned the validation sample into an estimate_mc() object
    model_levels <- .mcglm_model_levels(z_levels, K)
    if (!identical(validation$levels, model_levels))
      stop("The estimate_mc() object's categories (",
           paste(validation$levels, collapse = ", "), ") differ from the ",
           "model's (", paste(model_levels, collapse = ", "), "). Build it ",
           "with estimate_mc(..., z_hat = <the mc() variable>) or ",
           "levels = levels(<the mc() variable>).", call. = FALSE)
    est <- validation
    vd  <- est$validation
    if (isTRUE(est$rowwise) && !is_binary) {
      par_i <- .mc_with_rows(est$map(est$eta), z_hat, est)
      Pi_fit <- par_i$Pi_i
      pi_fit <- par_i$P
    }
    covariate_tests <- .mcglm_covariate_checks(
      vd, est, x, K, method, labels = model_levels,
      z_name = check_labels$z,
      covariates = check_labels$covariates,
      min_n = mc_control$min_class_n)
    if (length(covariate_tests$messages) &&
        mc_control$covariate_check != "none") {
      if (mc_control$covariate_check == "error")
        stop(paste(covariate_tests$messages, collapse = "\n"), call. = FALSE)
      for (msg in covariate_tests$messages) warning(msg, call. = FALSE)
    }
    if (!any(method %in% c("bca", "bcm", "cs", "onestep",
                           .mcglm_validated_methods)))
      stop("validation requires a corrected method (method = 'sub', 'ec', ",
           "'il', 'cs_akn', 'cs', 'bca', 'bcm' or 'onestep').", call. = FALSE)
    if (is_multinomial)
      stop("validation is not supported for family = 'multinomial'.",
           call. = FALSE)
    if ("onestep" %in% method && !fix_omega)
      stop("validation is not supported for method(s) onestep with ",
           "fix_omega = FALSE, which estimates the mixture weights from the ",
           "main study only; use fix_omega = TRUE or method = 'il'.",
           call. = FALSE)
    if ("onestep" %in% method && !homoskedastic &&
        identical(.normalize_family(family)$family, "gaussian"))
      stop("validation with method = 'onestep' needs homoskedastic = TRUE ",
           "for the gaussian family.", call. = FALSE)
    validation <- list(type = vd$type, n = vd$n, index = vd$index)
  }

  # --- SUB / EC / IL need the full (Pi, pi_z) through P(Z | Z_hat, x) ---
  known_Wi <- NULL
  needs_W <- intersect(c("sub", "ec", "il"), method)
  if (length(needs_W) && is.null(vd)) {
    have_rates <- !is.null(Pi) || (is_binary && !is.null(p01) && !is.null(p10))
    if (!have_rates || is.null(pi_z))
      stop("For ", paste(needs_W, collapse = "/"), ", supply Pi (or p01 ",
           "and p10 when K = 2) and pi_z.", call. = FALSE)
    if (!is.null(Pi))
      stopifnot(nrow(as.matrix(Pi)) == K, ncol(as.matrix(Pi)) == K)
    known_Wi <- .mcglm_known_Wi(z_hat, K, Pi = Pi, p01 = p01, p10 = p10,
                                pi_z = pi_z)
  }

  # --- build xi_hat once ---
  if (!is_multinomial) {
    xi_hat <- .mcglm_build_xi_hat(z_hat, x, K)
  }

  # --- AKN98 unbiased surrogate (built once, reused for fit + variance) ---
  x_akn   <- NULL
  if (needs_cs_akn && is.null(vd)) {
    if (is.null(Pi)) {
      # per-observation p01, p10 (K = 2): E[x_akn_i | Z_i] = Z_i row by row
      .akn_check_rates(p01, p10, mc_control)
      x_akn <- matrix((z_hat - p01) / (1 - p01 - p10), ncol = 1L)
    } else {
      .akn_check_Q(Pi, K, mc_control)
      Q_pack <- .akn_build_Q(Pi, K)
      x_akn  <- .akn_unbiased_surrogate(z_hat, Q_pack$Q_inv, Q_pack$p0, K)
    }
  }

  # --- fit ---
  results     <- list()
  convergence <- list()
  nuisance    <- list()
  extra_vcov  <- list()
  row_funs    <- list()   # estimating-function rows, for on_no_root = "bound"
  record_fit  <- function(name, fit) {
    results[[name]]     <<- fit$coefficients
    convergence[[name]] <<- fit[c("converged", "termcd", "iterations")]
    row_funs[[name]]    <<- fit$rows
  }
  # bca/bcm: convergence is recorded for the iterated versions, which can
  # fail (the fixed point of bca, the corrected-score root of bcm)
  bc_failed   <- character()
  record_bc   <- function(name, fit) {
    results[[name]] <<- fit$coefficients
    if (iterate) convergence[[name]] <<- fit[c("converged", "iterations")]
    if (!isTRUE(fit$converged)) bc_failed <<- c(bc_failed, name)
  }
  onestep_vcov   <- NULL
  onestep_loglik <- NULL
  onestep_npar   <- NULL
  onestep_theta  <- NULL
  naive_glm_fit  <- NULL

  if (is_multinomial) {
    naive_mn <- .mcglm_fit_naive_multinomial(y, z_hat, x, J, K, wt = wt)
    psi      <- naive_mn$coefficients
    results$naive <- psi
    p_total  <- length(psi)

    if ("onestep" %in% method) {
      os <- .mcglm_fit_onestep_multinomial(y, z_hat, x, J, K,
                                           p01 = p01, p10 = p10, pi_z = pi_z,
                                           Pi = Pi, fix_omega = fix_omega,
                                           optim_control = optim_control,
                                           wt = wt)
      results$onestep <- os$coefficients
      onestep_vcov    <- os$vcov
      onestep_loglik  <- os$loglik
      onestep_npar    <- os$npar
      onestep_theta   <- os$par
    }

  } else if (is_binary) {
    naive <- .mcglm_fit_naive_bin(y, xi_hat, family, wt = wt)
    psi   <- naive$coefficients
    results$naive <- psi
    p_total <- length(psi)
    naive_glm_fit <- naive$glm_fit

    if ("bca" %in% method)
      record_bc("bca", .mcglm_fit_bca_bin(psi, y, xi_hat, x, family, c1, c2,
                                          iterate = iterate, wt = wt,
                                          details = TRUE))
    if ("bcm" %in% method)
      record_bc("bcm", .mcglm_fit_bcm_bin(psi, y, xi_hat, x, family, c1, c2,
                                          iterate = iterate, wt = wt,
                                          details = TRUE))
    if ("cs"  %in% method)
      record_fit("cs", .mcglm_fit_cs_bin(psi, y, xi_hat, x, family, c1, c2,
                                         wt = wt))
    if ("cs_akn" %in% method && is.null(vd))
      record_fit("cs_akn", .mcglm_fit_cs_akn(psi, y, x_akn, x, K, family,
                                             wt = wt))

    if ("onestep" %in% method) {
      os <- .mcglm_fit_onestep_bin(y, z_hat, x, family, p01, p10, pi_z,
                                   fix_omega = fix_omega,
                                   homoskedastic = homoskedastic,
                                   optim_control = optim_control, wt = wt)
      results$onestep <- os$coefficients
      onestep_vcov    <- os$vcov
      onestep_loglik  <- os$loglik
      onestep_npar    <- os$npar
      onestep_theta   <- os$par
    }

  } else {
    naive <- .mcglm_fit_naive_multi(y, xi_hat, family, wt = wt)
    psi   <- naive$coefficients
    results$naive <- psi
    p_total <- length(psi)
    naive_glm_fit <- naive$glm_fit

    if ("bca" %in% method)
      record_bc("bca", .mcglm_fit_bca_multi(psi, y, xi_hat, z_hat, x, K,
                                            family, Pi_fit, pi_fit,
                                            iterate = iterate, wt = wt,
                                            details = TRUE))
    if ("bcm" %in% method)
      record_bc("bcm", .mcglm_fit_bcm_multi(psi, y, xi_hat, z_hat, x, K,
                                            family, Pi_fit, pi_fit,
                                            iterate = iterate, wt = wt,
                                            jacobian = jacobian,
                                            details = TRUE))
    if ("cs"  %in% method)
      record_fit("cs", .mcglm_fit_cs_multi(psi, y, xi_hat, z_hat, x, K,
                                           family, Pi_fit, pi_fit, wt = wt,
                                           jacobian = jacobian))
    if ("cs_akn" %in% method && is.null(vd))
      record_fit("cs_akn", .mcglm_fit_cs_akn(psi, y, x_akn, x, K, family,
                                             wt = wt))

    if ("onestep" %in% method) {
      os <- .mcglm_fit_onestep_multi(y, z_hat, x, K, family, Pi, pi_z,
                                     fix_omega = fix_omega,
                                     homoskedastic = homoskedastic,
                                     optim_control = optim_control, wt = wt)
      results$onestep <- os$coefficients
      onestep_vcov    <- os$vcov
      onestep_loglik  <- os$loglik
      onestep_npar    <- os$npar
      onestep_theta   <- os$par
    }
  }

  if ("sub" %in% method && !is_multinomial) {
    if (is.null(vd)) {
      sub_fit <- .mcglm_fit_sub(results$naive, y, xi_hat, x, K, family,
                                known_Wi, wt = wt)
    } else {
      sub_fit <- .mcglm_fit_sub_validated(results$naive, y, xi_hat, z_hat,
                                          x, K, family, est, wt = wt,
                                          control = mc_control)
      extra_vcov$sub <- sub_fit$vcov
      nuisance$sub   <- sub_fit$nuisance
    }
    results$sub     <- sub_fit$coefficients
    convergence$sub <- sub_fit[c("converged", "termcd", "iterations")]
    row_funs$sub    <- sub_fit$rows
  }
  if ("cs_akn" %in% method && !is.null(vd) && !is_multinomial) {
    akn_fit <- .mcglm_fit_cs_akn_validated(results$naive, y, x, z_hat, K,
                                           family, est, wt = wt,
                                           control = mc_control)
    results$cs_akn     <- akn_fit$coefficients
    extra_vcov$cs_akn  <- akn_fit$vcov
    convergence$cs_akn <- akn_fit[c("converged", "termcd", "iterations")]
    nuisance$cs_akn    <- akn_fit$nuisance
    row_funs$cs_akn    <- akn_fit$rows
  }

  # sub, cs and cs_akn solve one moment system in a class-saturated model:
  # without a root (a class mean implied by Pi outside the range of y) the
  # solver diverges. Report NA with a range test of the implied class means,
  # or (on_no_root = "bound") refit with the class means held in the range.
  no_root <- intersect(c("sub", "cs", "cs_akn"), names(convergence))
  no_root <- no_root[!vapply(convergence[no_root],
                             function(cv) isTRUE(cv$converged), NA)]
  bounded <- list()
  bound_info <- list()
  if (length(no_root)) {
    rt <- tryCatch(
      .mcglm_range_test(y, z_hat, K, family, wt, est, Pi, pi_z, p01, p10,
                        .mcglm_model_levels(z_levels, K),
                        pi_em = isTRUE(pi_em) && is.null(vd)),
      error = function(e) NULL)
    codes <- vapply(convergence[no_root], function(cv) as.numeric(cv$termcd),
                    numeric(1))
    msg <- paste0("mcglm(): ", paste0("'", no_root, "'", collapse = ", "),
                  " found no root of the estimating equation (solver code ",
                  paste(codes, collapse = ", "), ")")
    diagnosis <- if (is.null(rt)) "" else paste0(" ", .mc_range_message(rt))
    if (mc_control$on_no_root == "error")
      stop(msg, ".", diagnosis, call. = FALSE)
    not_bounded <- character()
    if (mc_control$on_no_root == "bound") {
      lv <- .mcglm_model_levels(z_levels, K)
      if (is.null(lv)) lv <- as.character(seq_len(K) - 1L)
      par0 <- if (!is.null(est)) .mc_with_rows(est$map(est$eta), z_hat, est)
      for (m in no_root) {
        rf <- row_funs[[m]]
        if (is.null(rf)) {
          not_bounded[[m]] <- "the method has no estimating-function rows"
          next
        }
        # validated sub / cs_akn rows take the probabilities as an argument
        rows_par <- if (length(formals(rf)) == 2L) rf else
          if (m == "cs" && !is.null(est))
            .mcglm_cs_rows(y, xi_hat, x, K, .normalize_family(family))
        rows <- if (length(formals(rf)) == 2L)
          local({ f <- rf; function(psi) f(psi, par0) }) else rf
        with_cov <- ncol(x) != 1L || any(x[, 1L] != 1)
        bf <- if (with_cov)
          .mcglm_bound_fit_cov(rows, x, K, family, y, wt, rt,
                               start = unname(results$naive)) else
          .mcglm_bound_fit(rows, x, K, family, y, wt,
                           solver = mc_control$bound_solver)
        if (!bf$ok) {
          not_bounded[[m]] <- bf$reason
          next
        }
        extra_vcov[[m]] <- if (is.null(rows_par)) bf$jac(bf$vcov_mu) else
          .mcglm_bound_vcov_validated(bf, rows_par, est, y, x, z_hat, K,
                                      family, wt = wt, control = mc_control)
        results[[m]] <- bf$coefficients
        at <- !is.na(bf$at)
        convergence[[m]] <- c(convergence[[m]][c("termcd", "iterations")],
                              list(converged = bf$kkt,
                                   status = if (any(at)) "boundary" else
                                     "interior",
                                   at_bound = stats::setNames(
                                     ifelse(bf$at[at] == "lower",
                                            bf$range[1L], bf$range[2L]),
                                     lv[at]),
                                   solver = bf$solver))
        bounded[[m]] <- bf
        if (with_cov) next     # no inversion intervals with covariates
        # unconstrained class means for confint(type = "inversion")
        V_free <- if (is.null(rows_par)) bf$vcov_free else
          tryCatch(.mcglm_bound_vcov_free(bf, rows_par, est, y, x, z_hat, K,
                                          family, wt = wt,
                                          control = mc_control),
                   error = function(e) matrix(NA_real_, K, K))
        bound_info[[m]] <- list(mu = bf$mu, mu_free = bf$mu_free,
                                vcov_free = V_free, at = bf$at,
                                range = bf$range)
      }
      rng <- .mc_mean_range(family)
      rng <- paste0("[", rng[1L], ", ", rng[2L],
                    if (is.finite(rng[2L])) "]" else ")")
      labels <- vapply(bounded, .mcglm_bound_label, "", levels = lv)
      for (lab in unique(labels)) {
        ms <- names(labels)[labels == lab]
        msg <- paste0(msg, "; ", paste0("'", ms, "'", collapse = ", "),
                      if (length(ms) > 1L) " were" else " was",
                      " refitted with the class means held in ", rng, " (",
                      lab, ")")
      }
      no_root <- setdiff(no_root, names(bounded))
    }
    if (length(no_root)) {
      reason <- unique(not_bounded)
      msg <- paste0(msg, "; ", if (length(bounded))
        paste0(paste0("'", no_root, "'", collapse = ", "), " ",
               if (length(no_root) > 1L) "are" else "is", " set to NA") else
        paste0(if (length(no_root) > 1L) "their" else "its",
               " estimates are set to NA"),
        if (length(reason))
          paste0(" (on_no_root = \"bound\" was not applied: ",
                 paste(reason, collapse = "; "), ")"))
    }
    warning(msg, ".", diagnosis, call. = FALSE)
    for (m in no_root) {
      results[[m]][] <- NA_real_
      extra_vcov[[m]] <- NULL
      nuisance[[m]] <- NULL
    }
  }
  # Iterated bca/bcm that did not converge are not returned as estimates:
  # the last iterate can be arbitrarily far away (iterated bcm solves the
  # "cs" equation, which has no root when a class mean implied by Pi lies
  # outside the range of the outcome).
  if (length(bc_failed)) {
    which_bc <- paste0("'", bc_failed, "'", collapse = ", ")
    msg <- if (iterate)
      paste0("mcglm(): the iteration of ", which_bc,
             " (iterate = TRUE) did not converge",
             if ("bcm" %in% bc_failed)
               paste0("; iterated 'bcm' solves the corrected-score ",
                      "equation of 'cs', which then has no root (see ",
                      "diagnose_mc())"),
             ". ") else
      paste0("mcglm(): the correction of ", which_bc, " is not finite ",
             "(singular information or Jacobian at the naive estimate). ")
    hint <- if (iterate)
      "Use iterate = FALSE for the one-step corrections." else ""
    if (mc_control$on_no_root == "error") stop(msg, hint, call. = FALSE)
    warning(msg, if (length(bc_failed) > 1L) "Their" else "Its",
            " estimates are set to NA. ", hint, call. = FALSE)
    for (m in bc_failed) results[[m]][] <- NA_real_
  }

  # Plug-in methods: point estimates use the estimated probabilities;
  # with variance = "delta" their covariance adds the estimation
  # uncertainty through the stacked estimating functions. bca and bcm keep
  # it under variance = "posterior" too (Rubin's rule does not apply to
  # their drifting-regime formulas; see .mcglm_replicate()).
  delta <- identical(mc_control$variance, "delta")
  if (!is.null(vd) && !is_multinomial &&
      mc_control$variance %in% c("delta", "posterior")) {
    if (delta && "cs" %in% method && !"cs" %in% c(no_root, names(bounded)))
      extra_vcov$cs <- .mcglm_cs_validated_vcov(
        unname(results$cs), y, xi_hat, z_hat, x, K, family, est, wt = wt,
        control = mc_control)
    for (m in setdiff(intersect(c("bca", "bcm"), method), bc_failed))
      extra_vcov[[m]] <- .mcglm_bc_validated_vcov(
        m, unname(results$naive), unname(results[[m]]), y, xi_hat, z_hat,
        x, K, family, est, wt = wt, iterate = iterate)
    if (delta && "onestep" %in% method)
      onestep_vcov <- .mcglm_onestep_validated_vcov(
        unname(results$onestep), y, xi_hat, z_hat, x, K, family, est,
        wt = wt, control = mc_control)
  }

  # EC and IL coincide when the probabilities are known; with a validation
  # sample EC is two-stage and IL estimates (psi, Pi, pi) jointly.
  ec_il <- intersect(c("ec", "il"), method)
  transport_test <- NULL
  if (length(ec_il) && !is_multinomial) {
    fits <- list()
    if (is.null(vd)) {
      ec_fit <- .mcglm_fit_ec(results$naive, y, xi_hat, z_hat, x, K, family,
                              NULL, wt = wt, Wi = known_Wi,
                              label = toupper(paste(ec_il, collapse = "/")))
      for (m in ec_il) fits[[m]] <- ec_fit
    } else {
      if ("ec" %in% ec_il)
        fits$ec <- .mcglm_fit_ec_validated(results$naive, y, xi_hat, z_hat,
                                           x, K, family, est, wt = wt,
                                           control = mc_control)
      if ("il" %in% ec_il) {
        fits$il <- .mcglm_fit_il_validated(results$naive, y, xi_hat, z_hat,
                                           x, K, family, est, wt = wt,
                                           control = mc_control)
        transport_test <- fits$il$transport_test
      }
    }
    for (m in ec_il) {
      f <- fits[[m]]
      # A class contrast that ran off to infinity: report the boundary
      # solution as not converged, without standard errors
      g_max <- if (isTRUE(f$converged))
        .mcglm_ec_boundary(f$coefficients, K, family)
      if (!is.null(g_max)) {
        warning(m, ": the solution is on the boundary of the parameter ",
                "space (|gamma| = ", signif(g_max, 3), ", a class mean ",
                "numerically at 0 or 1). The estimating equation has no ",
                "finite root: the estimates are a boundary solution and their ",
                "standard errors are set to NA. Usual causes are a ",
                "misclassification matrix that the data contradict, a weak ",
                "proxy or a small audit; see diagnose_mc().", call. = FALSE)
        f$converged <- FALSE
        f$status <- "boundary"
        f$vcov[] <- NA_real_
      }
      results[[m]]     <- f$coefficients
      extra_vcov[[m]]  <- f$vcov
      convergence[[m]] <- f[intersect(c("converged", "termcd", "iterations",
                                        "status"), names(f))]
      nu <- f$nuisance
      if (is.null(nu) && !is.null(f$sigma)) nu <- list(sigma = f$sigma)
      if (!is.null(nu)) nuisance[[m]] <- nu
    }
  }

  # --- parameter names ---
  if (is_multinomial) {
    s <- K - 1
    r <- ncol(x)
    block_size <- s + r
    nms <- character(p_total)
    for (jj in seq_len(J - 1)) {
      offset <- (jj - 1) * block_size
      if (s == 1) {
        nms[offset + 1] <- paste0("y", jj, ":gamma")
      } else if (s > 1) {
        nms[offset + seq_len(s)] <- paste0("y", jj, ":gamma", seq_len(s))
      }
      nms[offset + s + seq_len(r)] <- paste0("y", jj, ":alpha", seq_len(r) - 1)
    }
  } else {
    # Formula fits with factor inputs get informative names: gammas
    # labelled by the (non-baseline) factor levels of the mc() variable,
    # alphas by the model.matrix column names. Integer z / matrix
    # interface keeps the positional gamma/alpha names.
    alpha_nms <- if (!is.null(x_names) && length(x_names) == ncol(x)) {
      x_names
    } else {
      paste0("alpha", seq_len(ncol(x)) - 1)
    }
    gamma_nms <- if (!is_binary && !is.null(z_levels) &&
                     length(z_levels) == K) {
      paste0("gamma_", z_levels[-1])
    } else {
      if (is_binary) "gamma" else paste0("gamma", seq_len(K - 1))
    }
    nms <- c(gamma_nms, alpha_nms)
  }
  results <- lapply(results, function(v) {
    v <- as.numeric(v)
    names(v) <- nms
    v
  })

  # --- per-method asymptotic variance ---
  vcov_list <- list()
  if (!is_multinomial) {
    for (nm in names(results)) {
      psi_nm <- unname(results[[nm]])
      V <- tryCatch(
        if (nm %in% c(no_root, bc_failed)) {
          matrix(NA_real_, p_total, p_total)
        } else if (nm %in% names(extra_vcov)) {
          extra_vcov[[nm]]
        } else if (nm == "naive") {
          if (is_binary)
            .mcglm_vcov_naive(psi_nm, y, xi_hat, family, wt = wt)
          else
            .mcglm_vcov_naive_multi(psi_nm, y, xi_hat, z_hat, x, K, family,
                                    wt = wt)
        } else if (nm %in% c("bca", "bcm")) {
          have_probs <- (!is.null(p01) && !is.null(p10) && !is.null(pi_z)) ||
                        (!is.null(c1) && !is.null(c2))
          if (is_binary) {
            .mcglm_vcov_bc_bin(psi_nm, y, xi_hat, x, family,
                               p01 = p01, p10 = p10, pi_z = pi_z,
                               c1 = c1, c2 = c2,
                               psi_naive = unname(results$naive),
                               type = nm,
                               corrected = vcov_corrected && have_probs,
                               wt = wt, iterate = iterate)
          } else {
            have_multi <- !is.null(Pi) && !is.null(pi_z)
            .mcglm_vcov_bc_multi(psi_nm, y, xi_hat, z_hat, x, K, family,
                                 Pi = Pi_fit, pi_z = pi_fit,
                                 psi_naive = unname(results$naive),
                                 type = nm,
                                 corrected = vcov_corrected && have_multi,
                                 wt = wt,
                                 jacobian = jacobian, iterate = iterate)
          }
        } else if (nm == "cs") {
          if (is_binary)
            .mcglm_vcov_cs_bin(psi_nm, y, xi_hat, x, family, p01, p10, pi_z,
                               c1 = c1, c2 = c2,
                               wt = wt)
          else
            .mcglm_vcov_cs_multi(psi_nm, y, xi_hat, z_hat, x, K, family,
                                 Pi_fit, pi_fit, wt = wt,
                                 jacobian = jacobian)
        } else if (nm == "cs_akn") {
          .mcglm_vcov_cs_akn(psi_nm, y, x_akn, x, K, family, wt = wt)
        } else if (nm == "sub") {
          .mcglm_vcov_sub(psi_nm, y, xi_hat, x, K, family, known_Wi,
                          wt = wt)
        } else if (nm == "onestep") {
          onestep_vcov
        },
        error = function(e) {
          warning("Variance computation failed for method '", nm, "': ",
                  conditionMessage(e))
          NULL
        }
      )
      if (!is.null(V)) {
        dimnames(V) <- list(nms, nms)
      }
      vcov_list[[nm]] <- V
    }
  } else if (!is.null(onestep_vcov)) {
    vcov_list$onestep <- onestep_vcov
  }

  # --- known Pi without pi_z: the prevalence came from the proxies ---
  # Add its variance to the methods that use it (cs_akn does not; bca and
  # bcm keep their drifting-regime variance).
  pi_em <- isTRUE(pi_em) && is.null(vd) && !is_multinomial && !is.null(Pi)
  if (pi_em) {
    w_em <- if (is.null(wt)) rep(1, n) else wt
    h_em <- .mcglm_pi_em_if(z_hat, as.matrix(Pi), w_em)
    pi_vec <- if (K == 2L) c(1 - pi_z, pi_z) else pi_z
    gauss <- identical(.normalize_family(family)$family, "gaussian")
    em_methods <- intersect(c("sub", "cs", "ec", "il", "onestep"),
                            names(vcov_list))
    if ("onestep" %in% em_methods &&
        (!isTRUE(fix_omega) || (gauss && !homoskedastic)))
      em_methods <- setdiff(em_methods, "onestep")
    for (nm in if (is.null(h_em)) character(0) else em_methods) {
      V <- vcov_list[[nm]]
      if (is.null(V) || !all(is.finite(V)) || nm %in% names(bounded)) next
      theta <- unname(results[[nm]])
      if (gauss && nm %in% c("ec", "il", "onestep"))
        theta <- c(theta, if (nm == "onestep") onestep_theta[p_total + 1L]
                   else log(nuisance[[nm]]$sigma))
      ex <- tryCatch(
        .mcglm_pi_em_extra(theta,
                           .mcglm_pi_em_rows(nm, y, xi_hat, z_hat, x, K,
                                             family, as.matrix(Pi), p01, p10),
                           pi_vec, h_em, w_em),
        error = function(e) NULL)
      if (is.null(ex) || !all(is.finite(ex$V))) {
        warning("mcglm(): the variance of the prevalence estimated from ",
                "the proxies could not be added to that of method '", nm,
                "'; its standard errors treat the prevalence as known.",
                call. = FALSE)
        next
      }
      i <- seq_len(p_total)
      vcov_list[[nm]] <- V + ex$V[i, i, drop = FALSE]
      if (nm == "onestep") onestep_vcov <- vcov_list[[nm]]
    }
  }

  se_list <- lapply(vcov_list, function(V) {
    if (is.null(V)) return(NULL)
    s <- sqrt(pmax(diag(V), 0))
    names(s) <- rownames(V)
    s
  })

  out <- list(
    coefficients = results,
    vcov         = vcov_list,
    se           = se_list,
    naive_fit    = naive_glm_fit,
    method       = method,
    family       = family,
    K            = K,
    n            = n,
    p            = p_total,
    weights      = wt,
    y            = y,
    z_hat        = z_hat,
    x            = x,
    is_multinomial = is_multinomial,
    misclass     = list(c1 = c1, c2 = c2, p01 = p01, p10 = p10,
                        pi_z = pi_z, Pi = Pi,
                        # pi_z estimated from the proxies with a known Pi
                        pi_em = pi_em,
                        # per-row probabilities of K > 2 formula models,
                        # which bca/bcm/cs used (Pi and pi_z are averages)
                        Pi_rows = if (length(dim(Pi_fit)) == 3L) Pi_fit,
                        pi_rows = if (length(dim(Pi_fit)) == 3L) pi_fit)
  )
  if (!is_multinomial) out$xi_hat <- xi_hat
  if (length(convergence)) out$convergence <- convergence
  if (length(nuisance)) out$nuisance <- nuisance
  if (length(bound_info)) out$bound <- bound_info
  if (!is.null(transport_test)) out$transport_test <- transport_test
  out$validation_design <- if (is.null(vd)) "known" else vd$type
  if (!is.null(vd) && !is.null(covariate_tests))
    out$covariate_tests <- covariate_tests$table
  if (!is.null(est)) out$mc_estimate <- est
  if (!is.null(validation)) out$validation <- validation
  if (is_multinomial)  out$J     <- J

  if ("onestep" %in% method) out$fix_omega <- isTRUE(fix_omega)
  if (!is.null(onestep_vcov)) {
    out$vcov_onestep   <- onestep_vcov  # kept for backwards compatibility
    out$loglik_onestep <- onestep_loglik
    out$npar_onestep   <- onestep_npar
    # the optimised parameter vector (coefficients, free mixture weights,
    # log residual scale), for estfun() and bread()
    if (!is_multinomial)
      out$onestep_par <- list(theta = onestep_theta,
                              homoskedastic = isTRUE(homoskedastic))
  }

  structure(out, class = "mcglm")
}


#' Default method for an \code{mcglm} object
#' @keywords internal
.mcglm_default_method <- function(object) {
  if (!is.null(object$method) && length(object$method))
    return(object$method[length(object$method)])
  names(object$coefficients)[1]
}

.mcglm_n_label <- function(n, weights) {
  if (is.null(weights)) return(format(n))
  paste0(n, " rows (frequency weights sum to ",
         format(sum(weights), big.mark = ""), ")")
}

.mcglm_family_string <- function(object) {
  if (is.character(object$family)) return(object$family)
  if (inherits(object$family, "family")) return(object$family$family)
  as.character(object$family)
}


#' Print method for \code{mcglm} fits
#'
#' Mirrors the layout of \code{print.glm}: shows the call, the family,
#' a coefficient table (one column per estimation method), the residual
#' degrees of freedom and (when available) the deviance and AIC of the
#' naive GLM fit.
#' @param x An object of class \code{"mcglm"}.
#' @param digits Number of digits to display.
#' @param ... Unused.
#' @export
print.mcglm <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n")
  if (!is.null(x$call)) print(x$call) else cat("mcglm(...)\n")
  cat("\nFamily: ", .mcglm_family_string(x),
      "  |  n = ", .mcglm_n_label(x$n, x$weights), ", K = ", x$K,
      ", p = ", x$p, "\n", sep = "")
  cat("Methods: ", paste(x$method, collapse = ", "), "\n\n", sep = "")

  cat("Coefficients:\n")
  coefs <- do.call(cbind, x$coefficients)
  colnames(coefs) <- toupper(names(x$coefficients))
  print.default(format(coefs, digits = digits), print.gap = 2L,
                quote = FALSE)

  if (!is.null(x$naive_fit)) {
    shift <- nobs(x) - x$n   # frequency weights: rows of the expanded data
    rdf <- x$naive_fit$df.residual + shift
    cat("\nDegrees of Freedom:", x$naive_fit$df.null + shift,
        "Total (i.e. Null); ", rdf, "Residual\n")
    cat("Null Deviance:    ",
        format(signif(x$naive_fit$null.deviance, digits)), "\n")
    cat("Residual Deviance:",
        format(signif(x$naive_fit$deviance, digits)),
        " | AIC (naive):", format(signif(AIC(x, method = "naive"), digits)),
        "\n")
  }
  if (!is.null(x$loglik_onestep)) {
    cat("logLik (onestep): ", format(signif(x$loglik_onestep, digits)), "\n")
  }
  if (!is.null(x$trials))
    cat("(grouped binomial response: ", x$trials$n, " rows fitted as ",
        x$n, " 0/1 rows with frequency weights)\n", sep = "")
  if (length(x$na.action))
    cat("(", .mcglm_dropped_note(x$na.action), ")\n", sep = "")
  invisible(x)
}


#' Extract coefficients from an \code{mcglm} fit
#'
#' @param object An \code{mcglm} object.
#' @param method Optional character: which estimator to extract
#'   (\code{"naive"}, \code{"bca"}, \code{"bcm"}, \code{"cs"},
#'   \code{"cs_akn"}, \code{"sub"}, \code{"ec"}, \code{"il"},
#'   \code{"onestep"}). If \code{NULL}, returns the coefficients of the
#'   default method (the last one fit), consistently with
#'   \code{\link{vcov.mcglm}} and \code{\link{predict.mcglm}} -- and as
#'   required by downstream tools such as \code{lmtest::coeftest} and
#'   \pkg{marginaleffects}. Use \code{method = "all"} for the named list
#'   of all fitted coefficient vectors (the pre-0.6.0 default).
#' @param ... Unused.
#' @export
coef.mcglm <- function(object, method = NULL, ...) {
  if (identical(method, "all")) return(object$coefficients)
  if (is.null(method)) method <- .mcglm_default_method(object)
  if (!method %in% names(object$coefficients))
    stop("Method '", method, "' was not fit. Available: ",
         paste(names(object$coefficients), collapse = ", "))
  object$coefficients[[method]]
}


#' Variance-covariance matrix of an \code{mcglm} fit
#'
#' @param object An \code{mcglm} object.
#' @param method Optional character: which estimator to use. Defaults to the
#'   last method fit (e.g. \code{"onestep"} when present, else the most
#'   refined correction available).
#' @param ... Unused.
#' @return A \eqn{p \times p} sandwich variance-covariance matrix.
#' @export
vcov.mcglm <- function(object, method = NULL, ...) {
  vcov_list <- object[["vcov", exact = TRUE]]
  if (is.null(vcov_list)) {
    # backwards-compat (older fits stored only vcov_onestep)
    return(object[["vcov_onestep", exact = TRUE]])
  }
  if (is.null(method)) method <- .mcglm_default_method(object)
  if (!method %in% names(vcov_list))
    stop("No variance available for method '", method, "'.")
  vcov_list[[method]]
}


#' Summary of an \code{mcglm} fit
#'
#' Returns a Wald-style coefficient table (estimate, standard error,
#' z-value, p-value) for each fitted method, using the asymptotic
#' sandwich variance derived in Battaglia et al. (2025).
#' @param object An \code{mcglm} object.
#' @param ... Unused.
#' @export
summary.mcglm <- function(object, ...) {
  fam_str <- .mcglm_family_string(object)
  ans <- list(
    call    = object$call,
    family  = fam_str,
    n       = object$n,
    weights_sum = if (!is.null(object$weights)) sum(object$weights),
    p       = object$p,
    K       = object$K,
    method  = object$method,
    z_levels = object$z_levels,
    coefficients = list(),
    deviance     = if (!is.null(object$naive_fit)) object$naive_fit$deviance,
    df.residual  = if (!is.null(object$naive_fit))
      object$naive_fit$df.residual + nobs(object) - object$n,
    aic_naive    = if (!is.null(object$naive_fit))
      AIC(object, method = "naive"),
    loglik_onestep = object$loglik_onestep,
    na.action = object$na.action,
    covariate_tests = object$covariate_tests,
    convergence = object$convergence,
    transport_test = object$transport_test,
    validation_n = if (!is.null(object$mc_estimate))
      object$mc_estimate$validation$n
  )
  for (nm in names(object$coefficients)) {
    est <- object$coefficients[[nm]]
    V   <- if (!is.null(object$vcov)) object$vcov[[nm]] else NULL
    if (!is.null(V)) {
      se <- sqrt(pmax(diag(V), 0))
      z  <- est / se
      pv <- 2 * stats::pnorm(-abs(z))
      tab <- cbind(Estimate = est,
                   `Std. Error` = se,
                   `z value` = z,
                   `Pr(>|z|)` = pv)
    } else {
      tab <- cbind(Estimate = est)
    }
    ans$coefficients[[nm]] <- tab
  }
  class(ans) <- "summary.mcglm"
  ans
}


#' @export
print.summary.mcglm <- function(x,
                                digits = max(3L, getOption("digits") - 3L),
                                signif.stars = getOption("show.signif.stars"),
                                ...) {
  cat("\nCall:\n")
  if (!is.null(x$call)) print(x$call) else cat("mcglm(...)\n")
  cat("\nFamily: ", x$family,
      "  |  n = ", .mcglm_n_label(x$n, x$weights_sum), ", K = ", x$K,
      ", p = ", x$p, "\n", sep = "")
  cat("Methods: ", paste(x$method, collapse = ", "), "\n", sep = "")
  if (!is.null(x$z_levels))
    cat("z categories (Pi assumed in this order): ",
        paste0(x$z_levels, c(" (baseline)", rep("", length(x$z_levels) - 1L)),
               collapse = ", "), "\n", sep = "")

  for (nm in x$method) {
    cat("\n--- ", toupper(nm), " ---\n", sep = "")
    tab <- x$coefficients[[nm]]
    if (is.null(tab)) next
    has_p <- ncol(tab) >= 4L
    stats::printCoefmat(tab, digits = digits,
                        has.Pvalue = has_p, P.values = has_p,
                        signif.stars = signif.stars && has_p,
                        cs.ind = if (has_p) 1:2 else 1L,
                        tst.ind = if (has_p) 3L else integer(0),
                        na.print = "NA")
    at <- x$convergence[[nm]]$at_bound
    if (length(at))
      cat("Class mean", if (length(at) > 1L) "s", " held at a bound ",
          "(on_no_root = \"bound\"): ",
          paste0("'", names(at), "' at ", at, collapse = ", "),
          "; standard errors condition on ",
          if (length(at) > 1L) "them" else "it",
          " (confint() inverts a test of the unconstrained class means ",
          "instead).\n", sep = "")
  }

  if (!is.null(x$transport_test)) {
    tt <- x$transport_test
    cat(sprintf(paste0("\nil with Pi from the audit (il_feedback = 0): score ",
                       "test of Pi in the main study %.4g on %d df, p = %s\n"),
                tt$statistic, as.integer(tt$df),
                format.pval(tt$p_value, digits = 3L)))
  }

  if (!is.null(x$deviance)) {
    cat("\nResidual deviance (naive): ",
        format(signif(x$deviance, digits)),
        "  on ", x$df.residual, " degrees of freedom\n", sep = "")
    cat("AIC (naive): ", format(signif(x$aic_naive, digits)), "\n", sep = "")
  }
  if (!is.null(x$loglik_onestep)) {
    cat("logLik (onestep): ", format(signif(x$loglik_onestep, digits)), "\n",
        sep = "")
  }
  if (length(x$na.action))
    cat("(", .mcglm_dropped_note(x$na.action), ")\n", sep = "")
  if (!is.null(x$covariate_tests))
    .mcglm_print_covariate_tests(x$covariate_tests, x$validation_n, digits)
  if (length(x$coefficients) > 1L) {
    cat("\nBias correction (difference from naive):\n")
    naive <- x$coefficients[["naive"]][, "Estimate"]
    others <- setdiff(names(x$coefficients), "naive")
    diffs <- sapply(others, function(o)
      x$coefficients[[o]][, "Estimate"] - naive)
    if (!is.matrix(diffs)) diffs <- matrix(diffs, nrow = 1L,
                                           dimnames = list(names(naive), others))
    print.default(format(diffs, digits = digits), print.gap = 2L,
                  quote = FALSE)
  }
  invisible(x)
}


#' Print the covariate checks of an mcglm fit
#' @keywords internal
.mcglm_print_covariate_tests <- function(tab, n_v, digits = 4L) {
  cat("\nValidation checks (internal audit",
      if (!is.null(n_v)) sprintf(", %d rows", n_v), "; * p < 0.01):\n",
      sep = "")
  label <- ifelse(tab$check == "prevalence", "Prevalence: Z ~ x",
                  paste0("Misclassification: ",
                         ifelse(tab$part == "all", "all classes",
                                paste0(tab$part, ", z_hat ~ x"))))
  out <- data.frame(
    LR = ifelse(is.na(tab$statistic), "",
                format(round(tab$statistic, 2), nsmall = 2)),
    df = ifelse(is.na(tab$df), "", as.character(tab$df)),
    `p-value` = ifelse(is.na(tab$p.value), "",
                       paste0(format.pval(tab$p.value, digits = 2),
                              ifelse(tab$p.value < 0.01, " *", ""))),
    n = tab$n, note = tab$note, check.names = FALSE,
    stringsAsFactors = FALSE)
  if (all(out$note == "")) out$note <- NULL
  rownames(out) <- label
  print(out, right = FALSE)
  invisible(NULL)
}


#' Standard errors of coefficient estimates
#'
#' @param object An \code{mcglm} object.
#' @param method Optional method name.
#' @return Named numeric vector of standard errors.
#' @export
se.mcglm <- function(object, method = NULL) {
  if (is.null(object$se)) return(sqrt(diag(vcov(object, method = method))))
  if (is.null(method)) method <- .mcglm_default_method(object)
  object$se[[method]]
}


#' Confidence intervals for an \code{mcglm} fit
#'
#' @details \code{type = "wald"} gives \eqn{\hat\theta \pm z\,SE}.
#'   \code{type = "inversion"} inverts the Wald test of the unconstrained
#'   class means \eqn{\tilde\mu} (the root of the linear system that
#'   \code{sub}, \code{cs} and \code{cs_akn} solve when the \code{mc()}
#'   term is the only covariate) and keeps the class means in the range of
#'   the outcome: the interval of a coefficient is the set of its values
#'   over the class means that this test does not reject. Its coverage
#'   stays at the nominal level when a class mean is at or near a bound,
#'   where Wald intervals on the link scale undercover; a coefficient of a
#'   class whose mean can be 0 gets an infinite end. It also covers
#'   methods refitted with \code{control_mc(on_no_root = "bound")}, whose
#'   coefficients at a bound have no standard error. An interval is
#'   \code{NA} when no class means in the range are compatible with the
#'   data (\eqn{\Pi} does not fit the study; see \code{\link{diagnose_mc}}).
#'   \code{type = "percentile"} takes quantiles of the bootstrap replicates
#'   (\code{control_mc(variance = "bootstrap")}; posterior draws are
#'   refused, as they carry only the uncertainty of the misclassification
#'   probabilities). All replicates are used: one without a root is
#'   refitted with the class means held in the range of the outcome, and a
#'   coefficient of a class held where its link is infinite is
#'   \eqn{\pm\infty} there, so the interval gets an infinite end when more
#'   than \eqn{(1 - level)/2} of the replicates are on that side; a
#'   replicate whose coefficient is unknown counts as lying beyond either
#'   limit. The limits need about 1000 replicates (\code{control_mc(B =
#'   1000)}) for a small Monte Carlo error; fewer give a warning. \code{type = "auto"}
#'   uses \code{"inversion"} whenever it is available (\code{sub},
#'   \code{cs} or \code{cs_akn}, the \code{mc()} term as the only
#'   covariate, a family whose mean has a bound) and \code{"wald"}
#'   otherwise. Far from a bound the two agree closely; choosing between
#'   them by the distance of the estimate from the bound would undercover.
#' @param object An \code{mcglm} object.
#' @param parm Optional names or indices of parameters to return.
#' @param level Coverage level.
#' @param method Optional estimation method (defaults to the last one fit,
#'   e.g. \code{"onestep"} if present).
#' @param type \code{"auto"}, \code{"wald"}, \code{"inversion"} or
#'   \code{"percentile"} (see Details).
#' @param ... Unused.
#' @return Matrix with the lower and upper limits. Other than Wald
#'   intervals carry the attribute \code{type} and, for
#'   \code{"inversion"}, \code{class_means} (intervals of the class
#'   means).
#' @export
confint.mcglm <- function(object, parm, level = 0.95, method = NULL,
                          type = c("auto", "wald", "inversion",
                                   "percentile"), ...) {
  type <- match.arg(type)
  if (is.null(method)) method <- .mcglm_default_method(object)
  est <- coef(object, method = method)
  alpha <- (1 - level) / 2
  pct  <- paste0(format(c(alpha, 1 - alpha) * 100,
                        trim = TRUE, scientific = FALSE,
                        digits = 3), " %")
  inv <- if (type %in% c("auto", "inversion"))
    .mcglm_inversion_input(object, method)
  if (type == "inversion" && !inv$ok)
    stop("confint(type = \"inversion\") is not available for this fit: ",
         inv$reason, ".", call. = FALSE)
  # one rule for every data set: choosing by the distance of the estimate
  # from the bound would undercover near it
  if (type == "auto") type <- if (inv$ok) "inversion" else "wald"
  cm <- NULL
  if (type == "inversion") {
    r <- .mc_inversion_ci(inv$mu, inv$V, object$family, level)
    ci <- r$coef
    cm <- r$means
    lv <- .mcglm_model_levels(object$z_levels, object$K)
    dimnames(cm) <- list(lv, pct)
    empty <- is.na(cm[, 1L])
    if (any(empty))
      warning("No mean of class", if (sum(empty) > 1L) "es " else " ",
              paste0("'", lv[empty], "'", collapse = ", "),
              " in the range of the outcome is compatible with the data ",
              "at level ", level, ", so the intervals that involve ",
              if (sum(empty) > 1L) "them" else "it", " are NA: the ",
              "misclassification model does not fit this study (see ",
              "diagnose_mc()).", call. = FALSE)
  } else if (type == "percentile") {
    if (identical(object$replicates$type, "posterior"))
      stop("confint(type = \"percentile\") needs bootstrap replicates: ",
           "posterior draws (variance = \"posterior\") carry only the ",
           "uncertainty of the misclassification probabilities. Use type = ",
           "\"wald\" (Rubin's rule) or \"inversion\".", call. = FALSE)
    R <- object$replicates$coefficients[[method]]
    if (is.null(R))
      stop("confint(type = \"percentile\") needs bootstrap replicates ",
           "of method '", method, "' (control_mc(variance = ",
           "\"bootstrap\")).", call. = FALSE)
    if (sum(stats::complete.cases(R)) < 2L)
      stop("Fewer than 2 bootstrap replicates of method '", method,
           "' have estimates.", call. = FALSE)
    if (nrow(R) < 1000L)
      warning("confint(type = \"percentile\"): the limits come from ",
              nrow(R), " bootstrap replicates; their Monte Carlo error is ",
              "several percent of the interval width below about 1000 ",
              "(set control_mc(B = 1000)).", call. = FALSE)
    # a replicate with an unknown coefficient (NA) counts as lying beyond
    # either limit; a coefficient held at a bound is +-Inf
    lim <- function(v, p, beyond) {
      v[is.na(v)] <- beyond
      q <- stats::quantile(v, p, names = FALSE)
      if (is.nan(q)) beyond else q
    }
    ci <- cbind(apply(R, 2L, lim, alpha, -Inf),
                apply(R, 2L, lim, 1 - alpha, Inf))
  } else {
    V <- vcov(object, method = method)
    if (is.null(V))
      stop("No variance available for method '", method, "'.")
    se <- sqrt(pmax(diag(V), 0))
    q  <- stats::qnorm(1 - alpha)
    ci <- cbind(est - q * se, est + q * se)
  }
  colnames(ci) <- pct
  rownames(ci) <- names(est)
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  if (type != "wald") attr(ci, "type") <- type
  if (!is.null(cm)) attr(ci, "class_means") <- cm
  ci
}


#' Fitted values for an \code{mcglm} fit
#'
#' Returns \eqn{\mu(\hat\psi^\top \hat\xi_i)}: the mean function at the
#' chosen method's coefficients and the \emph{observed proxy} design
#' \eqn{\hat\xi_i = (\hat Z_i, x_i)}. For \code{"naive"} these are the
#' fitted values of the proxy regression. For the corrected methods
#' \eqn{\hat\psi} estimates the model for the true category, so the values
#' are predictions of \eqn{E[Y \mid Z = \hat Z_i, x_i]}, "as if the proxy
#' were the truth"; they are not \eqn{E[Y_i \mid \hat Z_i, x_i]} (which
#' averages the class means over \eqn{\Pr(Z \mid \hat Z_i)}) and they do
#' not average to the mean of the response. Use
#' \code{\link{predict.mcglm}} with \code{newdata} to predict at a known
#' true category.
#' @param object An \code{mcglm} object.
#' @param method Estimation method.
#' @param ... Unused.
#' @export
fitted.mcglm <- function(object, method = NULL, ...) {
  if (isTRUE(object$is_multinomial))
    stop("fitted() not yet implemented for multinomial mcglm fits.")
  if (is.null(method)) method <- .mcglm_default_method(object)
  psi <- coef(object, method = method)
  fam <- .normalize_family(object$family)
  eta <- as.numeric(object$xi_hat %*% unname(psi))
  mu  <- fam$linkinv(eta)
  # grouped binomial response: one value per row of the data
  if (!is.null(object$trials))
    mu <- mu[match(seq_len(object$trials$n), object$trials$row)]
  setNames(mu, seq_along(mu))
}


#' Linear-predictor or response predictions
#'
#' Predictions \eqn{\psi^\top \xi} (\code{type = "link"}) or
#' \eqn{\mu(\psi^\top \xi)} (\code{type = "response"}) at the coefficients
#' of the chosen method, in sample or for \code{newdata}. The value of the
#' \code{mc()} variable is used as the category at which to predict:
#' without \code{newdata} that is the observed proxy \eqn{\hat Z_i} (see
#' \code{\link{fitted.mcglm}} for what this means for the corrected
#' methods); in \code{newdata} supply the true category when it is known.
#' Not available for multinomial fits.
#' @param object An \code{mcglm} object.
#' @param newdata Optional new data. For formula fits, a data frame
#'   containing the \code{mc()} variable (interpreted as the covariate at
#'   which to predict -- pass the \emph{true} category when available,
#'   e.g. when predicting onto a validation or probability sample) and
#'   the other covariates. For matrix-interface fits, a list with
#'   components \code{z_hat} (integer, coded \code{0, ..., K-1}) and
#'   \code{x} (covariate matrix as in the fit). \code{NULL} (default)
#'   predicts at the in-sample proxy design \eqn{\hat\xi_i}.
#' @param type One of \code{"link"}, \code{"response"}.
#' @param method Estimation method.
#' @param ... Unused.
#' @export
predict.mcglm <- function(object, newdata = NULL,
                          type = c("link", "response"),
                          method = NULL, ...) {
  type <- match.arg(type)
  if (isTRUE(object$is_multinomial))
    stop("predict() not yet implemented for multinomial mcglm fits.")
  if (is.null(method)) method <- .mcglm_default_method(object)
  psi <- unname(coef(object, method = method))

  if (is.null(newdata)) {
    xi <- object$xi_hat
  } else if (is.data.frame(newdata)) {
    if (is.null(object$formula))
      stop("predict() with a data-frame 'newdata' requires a fit from the ",
           "formula interface; for matrix-interface fits pass ",
           "newdata = list(z_hat = , x = ).")
    parts <- .mcglm_parse_formula(object$formula, newdata,
                                  environment(object$formula),
                                  require_y = FALSE,
                                  z_levels = object$z_levels,
                                  x_levels = object$x_levels)
    if (any(parts$z_hat < 0L) || any(parts$z_hat >= object$K))
      stop("newdata contains categories outside the fitted model ",
           "(K = ", object$K, ").")
    xi <- .mcglm_build_xi_hat(parts$z_hat, parts$x, object$K)
  } else if (is.list(newdata) &&
             all(c("z_hat", "x") %in% names(newdata))) {
    .mcglm_check_z_hat(newdata$z_hat)
    z_new <- as.integer(newdata$z_hat)
    x_new <- as.matrix(newdata$x)
    if (any(z_new < 0L) || any(z_new >= object$K))
      stop("newdata$z_hat must be coded 0, ..., K-1 (K = ", object$K, ").")
    xi <- .mcglm_build_xi_hat(z_new, x_new, object$K)
  } else {
    stop("'newdata' must be NULL, a data frame (formula fits), or a list ",
         "with components 'z_hat' and 'x' (matrix fits).")
  }

  if (ncol(xi) != object$p)
    stop("newdata produces ", ncol(xi), " columns; the model has ",
         object$p, " coefficients.")
  eta <- as.numeric(xi %*% psi)
  if (type == "link") return(eta)
  fam <- .normalize_family(object$family)
  fam$linkinv(eta)
}


#' Residuals for an \code{mcglm} fit
#'
#' Residuals \eqn{Y_i - \mu(\hat\psi^\top\hat\xi_i)} from
#' \code{\link{fitted.mcglm}}, i.e. at the observed proxy design. For
#' \code{"naive"} they are the residuals of the proxy regression. For the
#' corrected methods they are not residuals of a fitted model for the
#' observed data: they contain the misclassification of \eqn{\hat Z_i},
#' need not average to zero, and their
#' Pearson and deviance versions are not calibrated for goodness-of-fit
#' checks. Deviance residuals use the frequency weights as prior weights.
#' @param object An \code{mcglm} object.
#' @param method Estimation method.
#' @param type One of \code{"response"}, \code{"pearson"}, \code{"deviance"}.
#' @param ... Unused.
#' @export
residuals.mcglm <- function(object, method = NULL,
                            type = c("response", "pearson", "deviance"),
                            ...) {
  type <- match.arg(type)
  if (isTRUE(object$is_multinomial))
    stop("residuals() not yet implemented for multinomial mcglm fits.")
  if (is.null(method)) method <- .mcglm_default_method(object)
  fam      <- .normalize_family(object$family)
  mu_val   <- fitted(object, method = method)
  y  <- object$y
  wt <- object$weights
  if (!is.null(object$trials)) {
    # grouped binomial response: proportions and trials of the data rows
    g  <- factor(object$trials$row, levels = seq_len(object$trials$n))
    wt <- as.numeric(tapply(object$weights, g, sum))
    y  <- as.numeric(tapply(object$weights * object$y, g, sum)) / wt
  }
  r        <- y - mu_val
  if (type == "response") return(r)
  if (type == "pearson") return(r / sqrt(fam$variance(mu_val)))
  if (is.null(wt)) wt <- rep.int(1, length(r))
  d  <- fam$dev.resids(y, mu_val, wt = wt)
  sign(r) * sqrt(d)
}


#' Number of observations
#'
#' The number of rows or, with frequency weights, their sum (the size of
#' the expanded data set). \code{BIC()} uses it.
#' @param object An \code{mcglm} object.
#' @param ... Unused.
#' @export
nobs.mcglm <- function(object, ...) {
  if (is.null(object$weights)) object$n else sum(object$weights)
}


#' Family of an \code{mcglm} fit
#' @param object An \code{mcglm} object.
#' @param ... Unused.
#' @export
family.mcglm <- function(object, ...) {
  .normalize_family(object$family)
}


#' Formula of an \code{mcglm} fit (NULL for matrix interface)
#' @param x An \code{mcglm} object.
#' @param ... Unused.
#' @export
formula.mcglm <- function(x, ...) x$formula


#' Proxy design matrix used by \code{mcglm}
#'
#' Returns the assembled \eqn{\hat\xi_i = (\hat d_i, x_i)} design matrix
#' (proxy-encoded misclassified covariate plus other covariates).
#' @param object An \code{mcglm} object.
#' @param ... Unused.
#' @export
model.matrix.mcglm <- function(object, ...) object$xi_hat


#' Log-likelihood of an \code{mcglm} fit
#'
#' Returns the naive-GLM log-likelihood for \code{method = "naive"} (the
#' only estimator with a closed-form likelihood for proxy data) or the
#' integrated mixture log-likelihood for \code{method = "onestep"}. Other
#' methods do not correspond to a likelihood; an error is thrown.
#'
#' The two are on different scales and must not be compared with each
#' other, nor their \code{AIC()} or \code{BIC()}: the naive value is the
#' log-likelihood of \eqn{Y} given \eqn{(\hat Z, x)}, while the one-step
#' value is that of the pair \eqn{(Y, \hat Z)} given \eqn{x}, which
#' includes the terms \eqn{\log \omega_{\hat z \ell}} of the proxy
#' distribution. With fixed mixture weights (\code{fix_omega = TRUE})
#' these terms use the supplied probabilities and the weights are not
#' counted in \code{df}. Compare one-step fits only with one-step fits of
#' the same kind.
#' @param object An \code{mcglm} object.
#' @param method Estimation method.
#' @param ... Unused.
#' @export
logLik.mcglm <- function(object, method = NULL, ...) {
  if (is.null(method))
    method <- if ("onestep" %in% object$method) "onestep" else "naive"
  if (method == "onestep" && !is.null(object$loglik_onestep)) {
    val <- object$loglik_onestep
    df  <- if (!is.null(object$npar_onestep)) {
      object$npar_onestep
    } else {
      length(coef(object, method = "onestep"))
    }
    attr(val, "df")   <- df
    attr(val, "nobs") <- nobs(object)
    class(val) <- "logLik"
    return(val)
  }
  if (method == "naive" && !is.null(object$naive_fit)) {
    ll <- stats::logLik(object$naive_fit)
    val <- as.numeric(ll)
    # glm() reads gaussian weights as precisions; with frequency weights the
    # log-likelihood is that of the expanded data
    if (!is.null(object$weights) &&
        identical(object$naive_fit$family$family, "gaussian")) {
      N <- sum(object$weights)
      val <- -N / 2 * (log(2 * pi * object$naive_fit$deviance / N) + 1)
    }
    return(structure(val, df = attr(ll, "df"), nobs = nobs(object),
                     class = "logLik"))
  }
  stop("logLik not defined for method '", method, "'. ",
       "Available: ", paste(intersect(c("naive", "onestep"), object$method),
                            collapse = ", "))
}


#' AIC of an \code{mcglm} fit
#'
#' The naive and one-step values are on different scales and are not
#' comparable with each other (see \code{\link{logLik.mcglm}}).
#' @param object An \code{mcglm} object.
#' @param ... Additional arguments (ignored).
#' @param k Penalty per parameter (default 2).
#' @param method \code{"naive"} or \code{"onestep"}; defaults to
#'   \code{"onestep"} when it was fitted (see \code{\link{logLik.mcglm}}).
#' @export
AIC.mcglm <- function(object, ..., k = 2, method = NULL) {
  ll <- logLik(object, method = method)
  -2 * as.numeric(ll) + k * attr(ll, "df")
}


#' BIC of an \code{mcglm} fit
#'
#' Uses \code{nobs()}, the sum of the frequency weights when there are any.
#' @param object An \code{mcglm} object.
#' @param ... Additional arguments (ignored).
#' @param method \code{"naive"} or \code{"onestep"}; defaults to
#'   \code{"onestep"} when it was fitted (see \code{\link{logLik.mcglm}}).
#' @export
BIC.mcglm <- function(object, ..., method = NULL) {
  ll <- logLik(object, method = method)
  -2 * as.numeric(ll) + log(attr(ll, "nobs")) * attr(ll, "df")
}
