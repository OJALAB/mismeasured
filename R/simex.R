# =========================================================================
# Unified SIMEX / MC-SIMEX estimator
# =========================================================================

#' SIMEX estimator for GLMs with measurement error or misclassification
#'
#' Fits a generalized linear model corrected for measurement error or
#' misclassification using the Simulation-Extrapolation (SIMEX) method.
#' Error-prone variables are specified directly in the formula using
#' \code{\link{me}} (continuous measurement error) or \code{\link{mc}}
#' (discrete misclassification).
#'
#' @param formula a formula with \code{\link{me}} and/or \code{\link{mc}} terms.
#'   See Examples.
#' @param family a GLM family (default: \code{gaussian()}).
#' @param data a data frame.
#' @param method character: correction method for \code{mc()} terms.
#'   \code{NULL} (default) auto-selects \code{"improved"} for
#'   \code{gaussian()} models with a single misclassified covariate (where
#'   the correction is exact) and \code{"standard"} otherwise.
#'   Ignored for \code{me()} terms. See Details.
#' @param lambda numeric vector of SIMEX exponents: the amount of error
#'   \emph{added} to the observed data, so \code{0} is the observed data
#'   itself. Default: \code{c(0.5, 1, 1.5, 2)} for SIMEX and standard
#'   MC-SIMEX, and \code{0} for improved MC-SIMEX. For improved MC-SIMEX,
#'   \code{"optimal"} picks the exponent with the smallest correction (the
#'   factor \eqn{|c(\lambda)|} for two categories, the largest singular
#'   value of the correction matrix for more; always \code{0}, see
#'   Details), and the exponent of Sevilimedu and Yu (2026) is
#'   \code{1 + lambda}.
#' @param B integer number of simulation replicates. Default: 200, and 1
#'   for improved MC-SIMEX.
#' @param extrapolation extrapolation method: \code{"quadratic"} (default),
#'   \code{"linear"}, or \code{"loglinear"}. Ignored for improved MC-SIMEX.
#' @param jackknife logical: compute variance estimates? Default \code{TRUE}.
#'   A jackknife variance that comes out negative is reported with a
#'   warning and its standard error is \code{NA}.
#' @param weights optional frequency weights (one positive value per row):
#'   a row with weight \code{w} stands for \code{w} independent units.
#'   Whole-number weights give exactly the fit of the expanded data,
#'   estimates and standard errors (for \code{me()} terms and standard
#'   MC-SIMEX the rows are expanded internally, in the order
#'   \code{rep(seq_len(n), weights)}, so that every unit gets its own
#'   simulated error; the improved method needs no expansion).
#'   Fractional weights, and weights that sum to more than
#'   \code{getOption("mismeasured.simex_max_rows", 1e6)}, enter every fit
#'   as \code{\link[stats]{glm}} prior weights with one simulated error per
#'   row; their standard errors use the degrees of freedom of the expanded
#'   data and rescale the simulation variance by
#'   \eqn{\sum w / \sum w^2}, an approximation that is accurate when the
#'   weights are unrelated to the error-prone variable. \code{fitted()} and
#'   \code{residuals()} have one value per data row, and \code{nobs()} is
#'   the sum of the weights. With a \code{cbind(successes, failures)}
#'   response the trial counts are handled separately from \code{weights}.
#' @param seed seed of the simulation step (default: 42), so that a call
#'   is reproducible. The caller's random-number stream is not changed.
#' @param mc_variance For \code{mc(z, estimate)} terms whose matrix is an
#'   \code{\link{estimate_mc}} result, how the estimation uncertainty of
#'   \eqn{\Pi} enters the covariance. \code{"delta"}: the delta method,
#'   \eqn{V + J V_\eta J^\top} with \eqn{J} the Jacobian of the coefficients
#'   with respect to the parameters of the estimate and \eqn{V_\eta} their
#'   covariance (which carries the audit's sampling design), plus the
#'   covariance between the two parts when the audit is internal or the
#'   estimate used the main study's proxies; available for the improved
#'   method with \code{lambda = 0}, where the coefficients are a smooth
#'   function of \eqn{\Pi}. \code{"draws"}: the misclassification
#'   parameters are drawn from their estimated sampling distribution,
#'   \eqn{N(\hat\eta, \hat V_\eta)} (draws giving invalid matrices are
#'   rejected), SIMEX is rerun for each draw with the same simulation seed,
#'   and the results are combined by Rubin's rule,
#'   \eqn{\bar V + (1 + 1/M)\widehat{\mathrm{Var}}(\hat\theta^{(m)})}; it
#'   treats the audit as independent of the main study, which is
#'   conservative for an internal audit, and with the improved method a
#'   few draws near a singular correction can dominate the covariance when
#'   the audit is small. \code{"auto"} (default) uses \code{"delta"} where
#'   it is available and \code{"draws"} otherwise.
#'   \code{"conditional"} treats the estimate as known. Requires variance
#'   estimates (\code{jackknife = TRUE} or the improved method).
#' @param mc_draws Number of draws \eqn{M} for \code{mc_variance =
#'   "draws"}.
#'
#' @return An object of class \code{"simex"}.
#'
#' @details
#' The function auto-detects the error type from the formula:
#'
#' \itemize{
#'   \item \strong{Continuous measurement error} (\code{me()} terms): Uses the
#'     SIMEX algorithm of Cook and Stefanski (1994). Extra noise is added to
#'     the error-prone variable, the model is refitted B times per lambda level,
#'     and coefficients are extrapolated to lambda = -1. Only classical
#'     error is handled: \code{me(type = "berkson")} stops with an error,
#'     because adding noise to the observed variable does not reproduce
#'     Berkson error. A non-zero error mean, \code{me(x, sd, mean = m)}, is
#'     subtracted from the variable before fitting, so the naive
#'     coefficients, the fitted values and \code{predict()} all refer to the
#'     centred variable.
#'   \item \strong{Discrete misclassification} (\code{mc()} terms): Uses the
#'     MC-SIMEX algorithm. With \code{method = "improved"} (the default for
#'     \code{gaussian()}), the fixed-matrix correction of Sevilimedu and Yu
#'     (2026) and its K-level dummy-vector extension are applied for one
#'     misclassified covariate. It needs no extrapolation and, at the
#'     default \code{lambda = 0}, no simulation.
#'
#'     \emph{Exactness.} The corrected coefficients solve the moment
#'     equations of the linear model with the cross-moments of the
#'     unobserved category replaced by their values implied by \eqn{\Pi}
#'     and the observed data. For an identity-link linear model this is
#'     exact under nondifferential misclassification, whether or not the
#'     misclassified covariate is correlated with the other covariates.
#'     Without other covariates it equals the factor \eqn{c(\lambda)} of
#'     Sevilimedu and Yu (2026), who assume independence of the other
#'     covariates; under that assumption the two agree asymptotically, and
#'     \code{c.lambda} and \code{correction.matrix} report their factor
#'     (the transformation actually applied is in \code{transform}). With
#'     correlated covariates the factor alone is biased (versions up to
#'     0.7.1 applied it). Not assuming independence has a price: the
#'     coefficients of the other covariates are corrected with estimated
#'     cross-moments, so when the misclassified covariate has a large
#'     effect their variance is larger than under the factor alone (the
#'     standard errors account for it; the coefficient of the misclassified
#'     covariate is not affected). For other links the correction is a first-order
#'     approximation that can be visibly biased when the misclassified
#'     variable's effect is large \eqn{--} for logistic or Poisson models
#'     with strong effects, consider \code{\link{mcglm}} with
#'     \code{method = "sub"}, \code{"il"} or \code{"cs_akn"} as a consistent
#'     alternative.
#'
#'     \emph{Choice of lambda.} \code{lambda} counts the misclassification
#'     added to the observed proxy: the pseudo-proxy is misclassified
#'     through \eqn{\Pi^{1 + \lambda}}, which is the exponent called
#'     \eqn{\lambda} by Sevilimedu and Yu (2026). Their recommended
#'     \eqn{\lambda = 1} (the observed proxy, no simulation) is
#'     \code{lambda = 0} here and is the default; their \eqn{\lambda = 2} is
#'     \code{lambda = 1}, the default up to version 0.7.1, whose variance
#'     is several times larger. Exponents below 1 in their notation
#'     describe a proxy with less misclassification than the observed one,
#'     which cannot be simulated from the observed data. Over the available
#'     range the correction factor never decreases in \code{lambda} (added
#'     misclassification is a garbling of the proxy), so
#'     \code{lambda = "optimal"}, which minimises it (for more than two
#'     categories: the largest singular value of the correction matrix),
#'     returns \code{0}.
#'
#'     \emph{Variance.} The covariance of the improved method is the
#'     sandwich of the influence functions of the corrected coefficients.
#'     It includes the sampling error of the estimated latent prevalence
#'     and cross-moments and, for \code{lambda > 0}, the resampling noise
#'     left by the average over \code{B} and \code{lambda}. A matrix given
#'     as a number is treated as known; for an \code{\link{estimate_mc}}
#'     result the estimation of \eqn{\Pi} is added (\code{mc_variance}).
#'
#'     With \code{method = "standard"}, the original Kuechenhoff et al.
#'     (2006) extrapolation-based approach is used. A matrix given as a number
#'     is treated as known. When the matrix was estimated from an audit, pass
#'     the \code{\link{estimate_mc}} result, \code{mc(z, estimate)}: its
#'     categories must be the levels of \code{z}; an estimate that used the
#'     main study's proxies must come from the same rows; a matrix without
#'     valid fractional powers (\code{\link{check.mc.matrix}}) is replaced
#'     by the nearest valid one (\code{\link{build.mc.matrix}}) with a
#'     warning (so is a matrix given as a number when the simulation needs
#'     its powers, \code{lambda > 0}); the improved method takes the latent prevalence from the
#'     main study's proxies and the estimated matrix (not from the audit,
#'     whose prevalence may differ); and the estimation uncertainty of the
#'     matrix is added to the variance (\code{mc_variance}: the delta
#'     method for the improved method with \code{lambda = 0}, draws
#'     otherwise).
#'
#'     Formulas with \code{mc()} covariates need an intercept, and
#'     \code{mc()} on the response needs a two-level response with
#'     \code{family = binomial()}.
#' }
#'
#' @references
#' Cook, J.R. and Stefanski, L.A. (1994). Simulation-extrapolation estimation
#' in parametric measurement error models. \emph{Journal of the American
#' Statistical Association}, 89(428), 1314--1328.
#' \doi{10.1080/01621459.1994.10476871}
#'
#' Kuechenhoff, H., Mwalili, S.M. and Lesaffre, E. (2006). A general method for
#' dealing with misclassification in regression: The misclassification SIMEX.
#' \emph{Biometrics}, 62(1), 85--96. \doi{10.1111/j.1541-0420.2005.00396.x}
#'
#' Sevilimedu, V. and Yu, L. (2026). An improved misclassification simulation
#' extrapolation (MC-SIMEX) algorithm. \emph{Statistics in Medicine}, 45,
#' e70418. \doi{10.1002/sim.70418}
#'
#' @examples
#' # --- Continuous measurement error ---
#' set.seed(42)
#' n <- 500
#' x_true <- rnorm(n)
#' y <- 1 + 2 * x_true + rnorm(n, sd = 0.5)
#' x_obs <- x_true + rnorm(n, sd = 0.5)
#' df <- data.frame(y = y, x = x_obs)
#'
#' fit_me <- simex(y ~ me(x, 0.5), data = df, B = 50)
#' summary(fit_me)
#'
#' # --- Misclassification (standard MC-SIMEX by default for non-gaussian) ---
#' Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
#' z <- rbinom(n, 1, 0.4)
#' y2 <- rpois(n, exp(0.5 + 0.8 * z + 0.3 * x_true))
#' z_star <- z
#' z_star[z == 0] <- rbinom(sum(z == 0), 1, 0.1)
#' z_star[z == 1] <- 1 - rbinom(sum(z == 1), 1, 0.15)
#' df2 <- data.frame(y = y2, z = factor(z_star), x = x_true)
#'
#' fit_mc <- simex(y ~ mc(z, Pi) + x, family = poisson(), data = df2)
#' summary(fit_mc)
#'
#' @export
simex <- function(formula, family = gaussian(), data,
                  method = NULL,
                  lambda = NULL, B = NULL,
                  extrapolation = c("quadratic", "linear", "loglinear"),
                  jackknife = TRUE,
                  weights = NULL,
                  seed = 42L,
                  mc_variance = c("auto", "delta", "draws", "conditional"),
                  mc_draws = 50L) {

  cl <- match.call()
  extrapolation <- match.arg(extrapolation)
  mc_variance <- match.arg(mc_variance)
  if (!is.numeric(mc_draws) || length(mc_draws) != 1L || mc_draws < 2)
    stop("'mc_draws' must be at least 2.", call. = FALSE)

  if (!is.null(B) &&
      (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
       B < 1 || B != round(B)))
    stop("'B' must be one positive integer.", call. = FALSE)
  if (!is.null(lambda)) {
    optimal <- is.character(lambda) && length(lambda) == 1L &&
      identical(lambda, "optimal")
    if (!optimal &&
        (!is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)) ||
         any(lambda < 0)))
      stop("'lambda' must be a non-empty finite numeric vector with values ",
           ">= 0, or 'optimal' where supported.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != round(seed) || seed < 0 || seed > .Machine$integer.max)
    stop("'seed' must be one integer between 0 and .Machine$integer.max.",
         call. = FALSE)
  seed <- as.integer(seed)
  if (!is.logical(jackknife) && !is.character(jackknife))
    stop("'jackknife' must be logical or an extrapolation method.",
         call. = FALSE)
  if (is.logical(jackknife) &&
      (length(jackknife) != 1L || is.na(jackknife)))
    stop("Logical 'jackknife' must be TRUE or FALSE.", call. = FALSE)
  if (is.character(jackknife))
    jackknife <- match.arg(jackknife, c("quadratic", "linear", "loglinear"))
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != nrow(data) ||
        any(!is.finite(weights)) || any(weights <= 0))
      stop("'weights' must contain one finite positive value per row of 'data'.",
           call. = FALSE)
  }

  # --- resolve family ---
  family <- .normalize_family(family, parent.frame())

  # --- parse formula ---
  parsed <- parse_simex_formula(formula, data, parent.frame())

  # Offsets are honored by the naive fit but silently dropped by every
  # simulated refit, so results would be wrong; reject until supported.
  if (!is.null(attr(terms(parsed$clean_formula, data = data), "offset")))
    stop("offset() terms are not supported by simex(); the simulated ",
         "refits would ignore the offset and give biased estimates.",
         call. = FALSE)

  # me()/mc() variables must appear only as bare main effects: any other
  # term (interaction, I(), log(), poly(), ...) is built from the
  # unperturbed column, so the simulation would silently not apply there.
  err_vars <- vapply(c(parsed$me_terms, parsed$mc_terms), `[[`,
                     character(1), "variable")
  tls <- attr(terms(parsed$clean_formula, data = data), "term.labels")
  for (tl in tls) {
    tl_vars <- all.vars(str2lang(tl))
    bad <- intersect(tl_vars, err_vars)
    if (length(bad) && !identical(tl, bad))
      stop("me()/mc() variable(s) ", paste0("'", bad, "'", collapse = ", "),
           " may only enter the formula as a bare main effect; the term '",
           tl, "' would use the unperturbed values and silently bypass ",
           "the correction.", call. = FALSE)
  }

  # One NA policy for all code paths: drop incomplete rows up front.
  # The naive glm() na.omits internally while the design/z matrices were
  # built from the full data (na.pass), silently misaligning rows.
  model_vars <- intersect(all.vars(parsed$clean_formula), names(data))
  complete <- stats::complete.cases(data[model_vars])
  if (!all(complete)) {
    warning(sum(!complete), " row(s) with missing values in model ",
            "variables were dropped.", call. = FALSE)
    data <- data[complete, , drop = FALSE]
    # a per-row me() sd follows the rows that are kept
    parsed$me_terms <- lapply(parsed$me_terms, function(tm) {
      if (length(tm$sd) == length(complete)) tm$sd <- tm$sd[complete]
      tm
    })
    if (!is.null(weights)) {
      if (length(weights) == length(complete)) {
        weights <- weights[complete]
      } else {
        stop("'weights' must have one entry per row of 'data'.",
             call. = FALSE)
      }
    }
  }

  # --- estimate_mc() objects in mc() ---
  prepared <- .simex_prepare_estimates(parsed, data)
  parsed <- prepared$parsed
  data <- prepared$data

  # --- dispatch ---
  if (parsed$error_type == "me") {
    if (is.character(lambda))
      stop("lambda = 'optimal' is only supported for improved MC-SIMEX.",
           call. = FALSE)
    if (!is.null(method))
      warning("'method' is ignored for continuous measurement error (me() terms).",
              call. = FALSE)
    # defaults for me
    if (is.null(lambda)) lambda <- c(0.5, 1, 1.5, 2)
    if (is.null(B)) B <- 200L
    ex <- .simex_expand(parsed, data, weights)
    result <- .simex_continuous(ex$parsed, family, ex$data, lambda, B,
                                extrapolation, jackknife, ex$weights, seed,
                                cl)
  } else {
    # mc terms
    n_mc <- length(parsed$mc_terms)
    has_response_mc <- !is.null(parsed$response_mc)

    if (is.null(method)) {
      # The improved correction is exact only for identity-link gaussian
      # models; for other families it is a first-order approximation that
      # can be visibly biased, so it must be opted into explicitly.
      method <- if (n_mc == 1L && !has_response_mc &&
                    family$family == "gaussian") "improved" else "standard"
    }
    method <- match.arg(method, c("standard", "improved"))

    # The designs are built as [dummies of K - 1 categories | x]; without
    # an intercept the reference category would silently be forced to a
    # zero mean (glm() would instead add its dummy).
    if (n_mc >= 1L &&
        attr(terms(parsed$clean_formula, data = data), "intercept") == 0L)
      stop("simex() needs an intercept in formulas with mc() covariates: ",
           "without it the reference category of the misclassified ",
           "variable would be dropped from the model.", call. = FALSE)

    # Response misclassification resamples the 0/1 response; other
    # response types have no meaning for the refits.
    if (has_response_mc &&
        (family$family != "binomial" ||
         nrow(parsed$response_mc$mc_matrix) != 2L))
      stop("mc() on the response is supported for a two-level response ",
           "with family = binomial() only.", call. = FALSE)

    if (is.character(lambda) && method != "improved")
      stop("lambda = 'optimal' is only supported for improved MC-SIMEX.",
           call. = FALSE)

    if (method == "improved" && (n_mc > 1L || has_response_mc))
      stop("method = 'improved' is only supported for a single mc() covariate ",
           "term without response misclassification.", call. = FALSE)

    # defaults depend on method
    if (is.null(lambda)) {
      # Improved: lambda = 0 uses the observed proxy itself (lambda = 1 in
      # the notation of Sevilimedu & Yu 2026, their recommended choice);
      # it has the smallest correction factor and needs no simulation.
      lambda <- if (method == "improved") 0 else c(0.5, 1, 1.5, 2)
    }
    # The simulation adds misclassification through fractional powers of
    # the matrix (lambda > 0, or lambda = "optimal"): a matrix given as a
    # number without valid ones would stop in the C++ code.
    if (is.character(lambda) || any(lambda > 0)) {
      valid <- function(tm) {
        if (is.null(tm$estimate))
          tm$mc_matrix <- .simex_valid_power(tm$mc_matrix, tm$variable,
                                             given = TRUE)
        tm
      }
      parsed$mc_terms <- lapply(parsed$mc_terms, valid)
      if (has_response_mc) parsed$response_mc <- valid(parsed$response_mc)
    }
    if (is.null(B)) {
      B <- if (method == "improved") 1L else 200L
    }
    # The improved method has per-row influence functions that handle
    # frequency weights; the simulated refits of the standard method share
    # one resampled category per row, so whole-number weights are expanded.
    ex <- if (method == "standard") .simex_expand(parsed, data, weights) else
      list(parsed = parsed, data = data, weights = weights, expanded = NULL)
    result <- .simex_discrete(ex$parsed, family, ex$data, method, lambda, B,
                              extrapolation, jackknife, ex$weights, seed, cl)
    influence <- result$influence
    result$influence <- NULL
    estimates <- .simex_estimates(parsed)
    if (length(estimates)) {
      # "delta" needs a coefficient that is a smooth function of Pi: the
      # improved method without simulation (every lambda equal to 0)
      smooth <- identical(result$method, "improved") &&
        all(result$lambda == 0)
      if (mc_variance == "auto")
        mc_variance <- if (smooth) "delta" else "draws"
      if (mc_variance == "delta" && !smooth)
        stop("mc_variance = \"delta\" is available for the improved method ",
             "with lambda = 0 only (the simulated refits are not a smooth ",
             "function of the misclassification matrix); use ",
             "mc_variance = \"draws\".", call. = FALSE)
      result$mc.estimate <- estimates
      result$mc.variance <- mc_variance
      if (mc_variance == "draws" && !is.null(result[["vcov"]]))
        result <- .simex_mc_draws(result, ex$parsed, family, ex$data, method,
                                  lambda, B, extrapolation, jackknife,
                                  ex$weights, seed, cl, as.integer(mc_draws))
      if (mc_variance == "delta" && !is.null(result[["vcov"]]))
        result <- .simex_mc_delta(result, parsed, family, data, lambda, B,
                                  extrapolation, weights, seed, cl,
                                  influence)
    }
  }

  # --- frequency weights: one value per data row, n = sum of the weights ---
  if (!is.null(weights)) {
    if (!is.null(ex$expanded)) {
      first <- ex$expanded$first
      result$fitted.values <- result$fitted.values[first]
      result$residuals <- result$residuals[first]
      result$data <- result$data[first, , drop = FALSE]
      rownames(result$data) <- rownames(data)
      result$expanded <- ex$expanded
    }
    result$weights <- as.numeric(weights)
    result$n <- sum(weights)
  }

  # --- attach common fields ---
  result$formula <- formula
  result$clean.formula <- parsed$clean_formula
  result$call <- cl
  result$error.type <- parsed$error_type
  result$me.terms <- parsed$me_terms
  result$mc.terms <- parsed$mc_terms
  result$response.mc <- parsed$response_mc

  structure(result, class = "simex")
}


# =========================================================================
# Internal: continuous measurement error fitting
# =========================================================================

.simex_continuous <- function(parsed, family, data, lambda, B,
                              extrapolation, jackknife, weights, seed, cl) {
  dist_code <- family_to_dist_code(family)
  me_terms <- parsed$me_terms
  clean_formula <- parsed$clean_formula

  SIMEXvariable <- vapply(me_terms, `[[`, character(1), "variable")

  # Berkson error (X = W + U) is not corrected by remeasurement: adding
  # noise to W, with either sign, simulates classical error in W, so the
  # extrapolation answers a different question. Earlier versions returned
  # that classical-error correction under the Berkson label.
  is_berkson <- vapply(me_terms, function(tm)
    identical(tm$error_type, "berkson"), logical(1))
  if (any(is_berkson))
    stop("me(", paste(SIMEXvariable[is_berkson], collapse = ", "),
         ", type = \"berkson\") is not supported: SIMEX adds classical ",
         "error to the observed variable and cannot correct Berkson error ",
         "(X = W + U). Earlier versions returned the classical-error ",
         "correction here, which is biased for Berkson data (in a linear ",
         "model it inflates a slope that the naive fit already estimates ",
         "consistently). For an identity-link model use the naive glm() fit; ",
         "its slopes are consistent under Berkson error.", call. = FALSE)

  # A systematic error, W = X + U with E(U) = mean, is removed first:
  # W - mean has classical zero-mean error, so everything below (naive fit,
  # simulation, extrapolation, fitted values) uses the centred variable.
  me_shift <- vapply(me_terms, function(tm)
    if (!is.null(tm$mean)) as.numeric(tm$mean) else 0, numeric(1))
  names(me_shift) <- SIMEXvariable
  for (sv in SIMEXvariable[me_shift != 0])
    data[[sv]] <- data[[sv]] - me_shift[[sv]]

  # Fit naive model — use .wt in data to avoid glm() NSE issues with weights
  if (!is.null(weights)) {
    data$.wt <- as.numeric(weights)
    naive_fit <- glm(clean_formula, family = family, data = data,
                     weights = .wt, x = TRUE, y = TRUE,
                     method = .glm_fit_wt)
  } else {
    naive_fit <- glm(clean_formula, family = family, data = data,
                     x = TRUE, y = TRUE)
  }

  y <- naive_fit$y
  X <- naive_fit$x
  n <- length(y)
  p <- ncol(X)
  p_names <- colnames(X)
  psi_naive <- unname(coef(naive_fit))
  names(psi_naive) <- p_names
  # prior.weights covers both user weights and grouped-binomial
  # cbind(succ, fail) responses, where glm() folds the trial counts into
  # the weights and naive_fit$y is the success proportion.
  wt <- as.numeric(naive_fit$prior.weights)

  lambda <- sort(as.numeric(lambda))
  B <- as.integer(B)
  n_lambda <- length(lambda)
  n_simex <- length(SIMEXvariable)

  # Build measurement error matrix from me_terms
  measurement_error <- matrix(NA_real_, nrow = n, ncol = n_simex)
  simex_cols <- integer(n_simex)
  for (j in seq_len(n_simex)) {
    sv <- SIMEXvariable[j]
    sd_val <- me_terms[[j]]$sd
    if (length(sd_val) == 1) sd_val <- rep(sd_val, n)
    if (length(sd_val) != n)
      stop("me() sd for '", sv, "' must be scalar or length n.", call. = FALSE)
    measurement_error[, j] <- sd_val

    idx <- which(p_names == sv)
    if (length(idx) != 1)
      stop("me() variable '", sv,
           "' must appear as exactly one untransformed main effect.",
           call. = FALSE)
    simex_cols[j] <- idx - 1L
  }

  # C++ simulation (returns list with theta matrix and per-lambda avg vcov)
  sim_result <- simex_sim_cpp(y, X, simex_cols, measurement_error,
                              dist_code, lambda, B, wt, as.integer(seed))
  sim_theta <- sim_result$theta
  sim_vcov_model <- sim_result$vcov_model

  # Reshape
  theta_list <- vector("list", n_lambda)
  avg_estimates <- matrix(0, n_lambda, p)
  for (l in seq_len(n_lambda)) {
    rows <- ((l - 1) * B + 1):(l * B)
    theta_mat <- sim_theta[rows, , drop = FALSE]
    colnames(theta_mat) <- p_names
    theta_list[[l]] <- theta_mat
    avg_estimates[l, ] <- colMeans(theta_mat)
  }
  names(theta_list) <- paste0("lambda_", lambda)

  # Reshape per-lambda model vcov averages
  vcov_model_list <- vector("list", n_lambda)
  for (l in seq_len(n_lambda)) {
    vcov_model_list[[l]] <- matrix(sim_vcov_model[l, ], p, p)
  }

  all_lambda <- c(0, lambda)
  all_estimates <- rbind(psi_naive, avg_estimates)
  rownames(all_estimates) <- paste0("lambda_", all_lambda)
  colnames(all_estimates) <- p_names

  # Extrapolation
  extrap_result <- extrapolate_simex(all_lambda, all_estimates, extrapolation)

  # Naive covariance. With (fractional) frequency weights the gaussian
  # dispersion of glm() divides by rows - p; the expanded data divide by
  # sum(weights) - p, as the C++ refits do.
  vcov_naive <- vcov(naive_fit)
  if (!is.null(weights) && family$family == "gaussian" &&
      sum(wt) > p && n > p)
    vcov_naive <- vcov_naive * (n - p) / (sum(wt) - p)

  # Jackknife variance
  vcov_jk <- NULL
  if (!isFALSE(jackknife)) {
    jk_method <- if (is.character(jackknife)) jackknife else extrapolation
    vcov_jk <- jackknife_variance_simex(theta_list, naive_fit, lambda,
                                        jk_method, vcov_model_list,
                                        Var_naive = vcov_naive,
                                        sim_scale = .simex_sim_scale(weights))
    rownames(vcov_jk) <- colnames(vcov_jk) <- p_names
    .warn_negative_variance(vcov_jk)
  }

  corrected_coefs <- extrap_result$coefficients
  eta <- as.numeric(X %*% corrected_coefs)
  fitted_vals <- family$linkinv(eta)

  list(
    coefficients        = corrected_coefs,
    naive.coefficients  = psi_naive,
    residuals           = y - fitted_vals,
    fitted.values       = fitted_vals,
    family              = family,
    data                = data,
    vcov                = vcov_jk,
    SIMEX.estimates     = all_estimates,
    theta               = theta_list,
    vcov.model          = vcov_model_list,
    vcov.naive          = vcov_naive,
    freq.weights        = weights,
    extrapolation       = extrap_result$model,
    lambda              = all_lambda,
    B                   = B,
    n                   = n,
    p                   = p,
    naive.model         = naive_fit,
    extrapolation.method = extrapolation,
    method              = NULL,
    me.shift            = me_shift
  )
}


# =========================================================================
# Internal: discrete misclassification fitting
# =========================================================================

.simex_discrete <- function(parsed, family, data, method, lambda, B,
                            extrapolation, jackknife, weights, seed, cl) {
  dist_code <- family_to_dist_code(family)
  mc_terms <- parsed$mc_terms
  n_mc <- length(mc_terms)
  clean_formula <- parsed$clean_formula
  response_mc <- parsed$response_mc
  has_response_mc <- !is.null(response_mc)

  SIMEXvariables <- vapply(mc_terms, `[[`, character(1), "variable")

  # Build named list of misclassification matrices
  mc_list <- setNames(
    lapply(mc_terms, `[[`, "mc_matrix"),
    SIMEXvariables
  )

  # Ensure all mc variables are factors

  for (sv in SIMEXvariables) {
    if (!is.factor(data[[sv]]))
      data[[sv]] <- factor(data[[sv]])
    lv <- levels(data[[sv]])
    M <- mc_list[[sv]]
    if (nrow(M) != length(lv))
      stop("mc(", sv, "): Pi is ", nrow(M), "x", ncol(M), " but '", sv,
           "' has ", length(lv), " level(s).", call. = FALSE)
    cn <- colnames(M)
    if (!is.null(cn) && !identical(cn, lv))
      stop("mc(", sv, "): column names of Pi (", paste(cn, collapse = ", "),
           ") do not match the factor levels of '", sv, "' (",
           paste(lv, collapse = ", "), "). Order columns as the levels.",
           call. = FALSE)
  }

  # Single-mc: extract for C++ fast path
  if (n_mc == 1L) {
    Pi <- mc_list[[1]]
    K <- nrow(Pi)
    SIMEXvariable <- SIMEXvariables[1]
  }

  # Improved method currently handles one mc covariate. The correction itself
  # supports K-level factors; response and multi-covariate extensions still use
  # standard MC-SIMEX.
  if (method == "improved") {
    if (n_mc > 1L)
      stop("method = 'improved' is only supported for a single mc() term.",
           call. = FALSE)
  }

  # Handle lambda = "optimal"
  optimal_lambda <- FALSE
  if (is.character(lambda) && lambda == "optimal") {
    optimal_lambda <- TRUE
    lambda <- 1  # placeholder
  }

  # Fit naive model — use .wt in data to avoid glm() NSE issues with weights
  if (!is.null(weights)) {
    data$.wt <- as.numeric(weights)
    naive_fit <- glm(clean_formula, family = family, data = data,
                     weights = .wt, x = TRUE, y = TRUE,
                     method = .glm_fit_wt)
  } else {
    naive_fit <- glm(clean_formula, family = family, data = data,
                     x = TRUE, y = TRUE)
  }

  y <- naive_fit$y
  n <- length(y)
  # prior.weights covers both user weights and grouped-binomial
  # cbind(succ, fail) responses (glm() folds trial counts into weights
  # and y becomes the success proportion).
  wt <- as.numeric(naive_fit$prior.weights)
  # User weights are frequency weights; with a cbind() response wt also
  # carries the trial counts, wt = freq * trials.
  freq <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  B <- as.integer(B)
  fam <- .normalize_family(family)

  # --- Build design matrix and naive refit ---
  if (has_response_mc && n_mc == 0L) {
    # Response-only mc: use naive GLM's design matrix
    psi_naive <- unname(coef(naive_fit))
    nms <- names(coef(naive_fit))
    names(psi_naive) <- nms
    p <- length(psi_naive)
    xi_hat <- naive_fit$x
    naive_refit <- naive_fit
  } else if (has_response_mc && n_mc >= 1L) {
    # Response mc + covariate mc(s): build covariate design matrix for C++
    z_hats <- list()
    z_levels_list <- list()
    K_vec <- integer(n_mc)
    for (j in seq_len(n_mc)) {
      sv <- SIMEXvariables[j]
      z_factor_j <- data[[sv]]
      z_levels_list[[sv]] <- levels(z_factor_j)
      z_hats[[j]] <- as.integer(z_factor_j) - 1L
      K_vec[j] <- length(levels(z_factor_j))
    }

    xm <- .build_x_mat(clean_formula, SIMEXvariables, data)
    x_mat <- xm$x_mat

    xi_hat <- .build_multi_xi_hat(z_hats, K_vec, x_mat)
    p <- ncol(xi_hat)
    nms <- .make_multi_param_names(z_levels_list, K_vec, x_mat)

    dat_naive <- data.frame(y = y, .wt = wt, xi_hat)
    naive_refit <- glm(y ~ . - .wt - 1, data = dat_naive, family = family,
                       weights = .wt, method = .glm_fit_wt)
    psi_naive <- unname(coef(naive_refit))
    names(psi_naive) <- nms
  } else if (n_mc == 1L) {
    # Single-mc covariate: manual design matrix (compatible with C++ path)
    z_factor <- data[[SIMEXvariable]]
    z_levels <- levels(z_factor)
    z_levels_list <- setNames(list(z_levels), SIMEXvariable)
    z_hat <- as.integer(z_factor) - 1L

    xm <- .build_x_mat(clean_formula, SIMEXvariable, data)
    x_mat <- xm$x_mat

    xi_hat <- .build_xi_hat(z_hat, x_mat, K)
    p <- ncol(xi_hat)
    nms <- .make_param_names(z_levels, x_mat, K, SIMEXvariable)

    dat_naive <- data.frame(y = y, .wt = wt, xi_hat)
    naive_refit <- glm(y ~ . - .wt - 1, data = dat_naive, family = family,
                       weights = .wt, method = .glm_fit_wt)
    psi_naive <- unname(coef(naive_refit))
    names(psi_naive) <- nms
  } else {
    # Multi-mc: build design matrix manually [dummies_z1 | dummies_z2 | ... | x]
    z_hats <- list()
    z_levels_list <- list()
    K_vec <- integer(n_mc)
    for (j in seq_len(n_mc)) {
      sv <- SIMEXvariables[j]
      z_factor_j <- data[[sv]]
      z_levels_list[[sv]] <- levels(z_factor_j)
      z_hats[[j]] <- as.integer(z_factor_j) - 1L
      K_vec[j] <- length(levels(z_factor_j))
    }

    xm <- .build_x_mat(clean_formula, SIMEXvariables, data)
    x_mat <- xm$x_mat

    xi_hat <- .build_multi_xi_hat(z_hats, K_vec, x_mat)
    p <- ncol(xi_hat)
    nms <- .make_multi_param_names(z_levels_list, K_vec, x_mat)

    dat_naive <- data.frame(y = y, .wt = wt, xi_hat)
    naive_refit <- glm(y ~ . - .wt - 1, data = dat_naive, family = family,
                       weights = .wt, method = .glm_fit_wt)
    psi_naive <- unname(coef(naive_refit))
    names(psi_naive) <- nms
  }

  # --- IMPROVED MC-SIMEX (single mc only) ---
  if (method == "improved") {
    # The latent prevalence always comes from the main-study proxies,
    # Pi^{-1} p_hat (EM at the boundary). An audit's own prevalence differs
    # from it under label shift and would bias the correction.
    pi_vec <- .estimate_pi_vec(z_hat, Pi, wt)
    pi_x <- if (K == 2L) pi_vec[2] else NULL

    if (optimal_lambda) lambda <- .find_optimal_lambda(Pi, pi_vec)
    lambda <- sort(as.numeric(lambda))
    n_lambda <- length(lambda)

    # Reported factors: c(lambda) of Sevilimedu & Yu (binary) and the
    # K-level matrix, i.e. the correction when the misclassified covariate
    # is independent of the other covariates.
    correction_components <- .compute_k_correction(Pi, pi_vec, lambda)
    c_lam_vec <- if (K == 2L) {
      vapply(correction_components, function(cc) cc$C[1, 1], numeric(1))
    } else {
      NULL
    }

    imp <- .improved_mcsimex(y, z_hat, x_mat, Pi, K, family, wt,
                             freq = freq, lambda = lambda, B = B,
                             seed = seed, pi_vec = pi_vec,
                             vcov = !isFALSE(jackknife))
    if (imp$n_failed > 0L)
      warning("The GLM fit did not converge in ", imp$n_failed, " of ",
              n_lambda * B, " improved MC-SIMEX refits; the estimates may ",
              "be unreliable.", call. = FALSE)
    theta_list <- lapply(imp$theta, function(m) {
      colnames(m) <- nms
      m
    })
    names(theta_list) <- paste0("lambda_", lambda)

    corrected_coefs <- imp$coefficients
    names(corrected_coefs) <- nms

    avg_estimates <- matrix(0, n_lambda, p)
    for (l in seq_len(n_lambda)) {
      avg_estimates[l, ] <- colMeans(theta_list[[l]])
    }
    all_lambda <- c(0, lambda)
    all_estimates <- rbind(psi_naive, avg_estimates)
    rownames(all_estimates) <- c("naive", paste0("lambda_", lambda))
    colnames(all_estimates) <- nms

    vcov_imp <- imp$vcov
    if (!is.null(vcov_imp))
      rownames(vcov_imp) <- colnames(vcov_imp) <- nms

    eta <- as.numeric(xi_hat %*% corrected_coefs)
    fitted_vals <- family$linkinv(eta)

    return(list(
      coefficients        = corrected_coefs,
      naive.coefficients  = psi_naive,
      residuals           = y - fitted_vals,
      fitted.values       = fitted_vals,
      family              = family,
      data                = data,
      vcov                = vcov_imp,
      SIMEX.estimates     = all_estimates,
      theta               = theta_list,
      extrapolation       = NULL,
      lambda              = all_lambda,
      B                   = B,
      n                   = n,
      p                   = p,
      naive.model         = naive_fit,
      extrapolation.method = "closed-form (improved)",
      method              = "improved",
      c.lambda            = if (!is.null(c_lam_vec))
        setNames(c_lam_vec, paste0("lambda_", lambda)) else NULL,
      vcov.assumption     = paste0(
        "fixed Pi; conditional on the supplied misclassification matrix, ",
        "with the latent prevalence estimated from the main-study proxies"),
      pi.x                = pi_x,
      pi.vec              = pi_vec,
      correction.matrix   = setNames(lapply(correction_components, `[[`, "C"),
                                     paste0("lambda_", lambda)),
      transform           = setNames(lapply(imp$transform, function(m) {
        dimnames(m) <- list(nms, nms)
        m
      }), paste0("lambda_", lambda)),
      SIMEXvariable       = SIMEXvariables,
      mc.matrix           = mc_list,
      xi.hat              = xi_hat,
      x.mat               = x_mat,
      z.levels            = z_levels_list,
      freq.weights        = weights,
      influence           = imp$influence
    ))
  }

  # --- STANDARD MC-SIMEX ---
  lambda <- sort(as.numeric(lambda))
  n_lambda <- length(lambda)

  if (has_response_mc) {
    # Response misclassification: C++ path via mcsimex_multi_sim_cpp
    resp_var <- response_mc$variable
    if (!is.factor(data[[resp_var]]))
      data[[resp_var]] <- factor(data[[resp_var]])
    y_z_hat <- as.integer(data[[resp_var]]) - 1L
    Pi_y <- response_mc$mc_matrix
    K_y <- nrow(Pi_y)

    if (n_mc == 0L) {
      # Response-only mc: no covariate mc terms
      sim_result <- mcsimex_multi_sim_cpp(
        y, list(), list(), integer(0), xi_hat,
        dist_code, lambda, B, wt, as.integer(seed),
        y_z_hat, Pi_y, K_y
      )
    } else {
      # Response mc + covariate mc(s)
      Pi_list_cov <- lapply(mc_list, unname)
      sim_result <- mcsimex_multi_sim_cpp(
        y, z_hats, Pi_list_cov, K_vec, x_mat,
        dist_code, lambda, B, wt, as.integer(seed),
        y_z_hat, Pi_y, K_y
      )
    }

    theta_list <- vector("list", n_lambda)
    avg_estimates <- matrix(0, n_lambda, p)
    for (l in seq_len(n_lambda)) {
      rows <- ((l - 1) * B + 1):(l * B)
      theta_mat <- sim_result[rows, , drop = FALSE]
      colnames(theta_mat) <- nms
      theta_list[[l]] <- theta_mat
      avg_estimates[l, ] <- colMeans(theta_mat)
    }
  } else if (n_mc == 1L) {
    # Single mc covariate: C++ fast path
    sim_result <- mcsimex_sim_cpp(y, z_hat, x_mat, Pi, K, dist_code,
                                  lambda, B, wt, as.integer(seed))

    theta_list <- vector("list", n_lambda)
    avg_estimates <- matrix(0, n_lambda, p)
    for (l in seq_len(n_lambda)) {
      rows <- ((l - 1) * B + 1):(l * B)
      theta_mat <- sim_result[rows, , drop = FALSE]
      colnames(theta_mat) <- nms
      theta_list[[l]] <- theta_mat
      avg_estimates[l, ] <- colMeans(theta_mat)
    }
  } else {
    # Multi-mc covariates: C++ fast path
    Pi_list <- lapply(mc_list, unname)
    sim_result <- mcsimex_multi_sim_cpp(y, z_hats, Pi_list, K_vec, x_mat,
                                        dist_code, lambda, B, wt,
                                        as.integer(seed),
                                        integer(0),
                                        matrix(0, nrow = 0, ncol = 0),
                                        0L)

    theta_list <- vector("list", n_lambda)
    avg_estimates <- matrix(0, n_lambda, p)
    for (l in seq_len(n_lambda)) {
      rows <- ((l - 1) * B + 1):(l * B)
      theta_mat <- sim_result[rows, , drop = FALSE]
      colnames(theta_mat) <- nms
      theta_list[[l]] <- theta_mat
      avg_estimates[l, ] <- colMeans(theta_mat)
    }
  }
  names(theta_list) <- paste0("lambda_", lambda)

  all_lambda <- c(0, lambda)
  all_estimates <- rbind(psi_naive, avg_estimates)
  rownames(all_estimates) <- paste0("lambda_", all_lambda)
  colnames(all_estimates) <- nms

  extrap_result <- extrapolate_simex(all_lambda, all_estimates, extrapolation)

  vcov_jk <- NULL
  if (!isFALSE(jackknife)) {
    jk_method <- if (is.character(jackknife)) jackknife else extrapolation
    vcov_jk <- jackknife_variance_mcsimex(theta_list, psi_naive, naive_refit,
                                          lambda, jk_method, fam, xi_hat, y, wt,
                                          freq = freq)
    rownames(vcov_jk) <- colnames(vcov_jk) <- nms
    .warn_negative_variance(vcov_jk)
  }

  corrected_coefs <- extrap_result$coefficients
  eta <- as.numeric(xi_hat %*% corrected_coefs)
  fitted_vals <- family$linkinv(eta)

  list(
    coefficients        = corrected_coefs,
    naive.coefficients  = psi_naive,
    residuals           = y - fitted_vals,
    fitted.values       = fitted_vals,
    family              = family,
    data                = data,
    vcov                = vcov_jk,
    SIMEX.estimates     = all_estimates,
    theta               = theta_list,
    extrapolation       = extrap_result$model,
    lambda              = all_lambda,
    B                   = B,
    n                   = n,
    p                   = p,
    naive.model         = naive_fit,
    extrapolation.method = extrapolation,
    method              = "standard",
    SIMEXvariable       = SIMEXvariables,
    mc.matrix           = mc_list,
    xi.hat              = xi_hat,
    x.mat               = if (exists("x_mat")) x_mat else NULL,
    z.levels            = if (exists("z_levels_list")) z_levels_list else NULL,
    freq.weights        = weights
  )
}


#' Warn about negative jackknife variance estimates
#'
#' The SIMEX jackknife extrapolates a difference of two variances and can
#' fall below zero. Such an estimate carries no information on the
#' standard error; it is reported as \code{NA}, not as 0.
#' @keywords internal
.warn_negative_variance <- function(V) {
  d <- diag(V)
  bad <- !is.na(d) & d < 0
  if (any(bad))
    warning("The jackknife variance estimate is negative for ",
            paste(rownames(V)[bad], collapse = ", "),
            "; its standard error is reported as NA. Try more replicates ",
            "(B) or another extrapolation for the variance (e.g. jackknife = ",
            "\"linear\").", call. = FALSE)
  invisible(bad)
}

#' Standard errors from a covariance matrix (NA for negative variances)
#' @keywords internal
.simex_se <- function(V) {
  d <- diag(V)
  se <- rep(NA_real_, length(d))
  ok <- !is.na(d) & d >= 0
  se[ok] <- sqrt(d[ok])
  names(se) <- rownames(V)
  se
}


# =========================================================================
# S3 methods for class "simex"
# =========================================================================

#' @export
print.simex <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("\nCall:\n")
  print(x$call)
  label <- if (x$error.type == "mc") "MC-SIMEX" else "SIMEX"
  cat(sprintf("\n%s corrected coefficients:\n", label))
  print.default(format(coef(x), digits = digits), print.gap = 2,
                quote = FALSE)
  cat("\n")
  invisible(x)
}

#' @export
summary.simex <- function(object, ...) {
  est <- coef(object)
  p.names <- names(est)
  n <- object$n
  p <- length(est)
  rdf <- n - p

  ans <- list()
  ans$call <- object$call
  ans$family <- object$family
  ans$formula <- object$formula
  ans$error.type <- object$error.type
  ans$me.terms <- object$me.terms
  ans$mc.terms <- object$mc.terms
  ans$lambda <- object$lambda
  ans$B <- object$B
  ans$extrapolation.method <- object$extrapolation.method
  ans$method <- object$method
  ans$SIMEX.estimates <- object$SIMEX.estimates
  ans$naive.coefficients <- object$naive.coefficients
  ans$residuals <- object$residuals
  ans$n <- n
  ans$df.residual <- rdf
  ans$c.lambda <- object$c.lambda
  ans$pi.x <- object$pi.x
  ans$pi.vec <- object$pi.vec

  if (!is.null(object[["vcov"]])) {
    se <- .simex_se(object[["vcov"]])
    tval <- est / se
    pval <- 2 * pt(abs(tval), rdf, lower.tail = FALSE)
    ans$coefficients <- cbind(
      Estimate = est, `Std. Error` = se,
      `t value` = tval, `Pr(>|t|)` = pval
    )
    rownames(ans$coefficients) <- p.names
  } else {
    ans$coefficients <- cbind(Estimate = est)
    rownames(ans$coefficients) <- p.names
  }

  class(ans) <- "summary.simex"
  ans
}

#' @export
print.summary.simex <- function(x,
                                digits = max(3, getOption("digits") - 3),
                                ...) {
  cat("\nCall:\n")
  print(x$call)
  cat("\nFamily:", x$family$family, "\n")

  if (x$error.type == "me") {
    me_vars <- vapply(x$me.terms, `[[`, character(1), "variable")
    cat("SIMEX variable(s):", paste(me_vars, collapse = ", "), "\n")
  } else {
    mc_vars <- vapply(x$mc.terms, `[[`, character(1), "variable")
    label_mc <- if (length(mc_vars) > 1) "MC-SIMEX variables:" else "MC-SIMEX variable:"
    cat(label_mc, paste(mc_vars, collapse = ", "), "\n")
    if (!is.null(x$method))
      cat("Method:", x$method, "\n")
  }

  cat("Extrapolation:", x$extrapolation.method, "\n")
  if (identical(x$method, "improved")) {
    # the first entry of x$lambda is the naive fit, not a simulated level
    cat("Lambda (added misclassification):",
        paste(x$lambda[-1], collapse = ", "), "\n")
  } else {
    cat("Lambda grid:", paste(x$lambda, collapse = ", "), "\n")
  }
  cat("B =", x$B, ", n =", x$n, "\n")

  if (!is.null(x$pi.x))
    cat("Estimated P(X=1):", round(x$pi.x, 4), "\n")
  else if (!is.null(x$pi.vec))
    cat("Estimated latent probabilities:",
        paste(round(x$pi.vec, 4), collapse = ", "), "\n")
  if (!is.null(x$c.lambda))
    cat("Correction factor(s):", paste(round(x$c.lambda, 4), collapse = ", "), "\n")

  if (!is.null(x$residuals)) {
    cat("\nResiduals:\n")
    rq <- quantile(x$residuals, na.rm = TRUE)
    names(rq) <- c("Min", "1Q", "Median", "3Q", "Max")
    print(rq, digits = digits)
  }

  cat("\nNaive coefficients:\n")
  print(round(x$naive.coefficients, digits))

  label <- if (x$error.type == "mc") "MC-SIMEX" else "SIMEX"
  cat(sprintf("\n%s corrected coefficients:\n", label))
  if (ncol(x$coefficients) > 1) {
    printCoefmat(x$coefficients, digits = digits)
  } else {
    print(round(x$coefficients, digits))
  }
  cat("\n")
  invisible(x)
}

#' @export
plot.simex <- function(x, xlab = expression(1 + lambda),
                       ylab = NULL, ask = FALSE, show = NULL, ...) {
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par))
  if (ask) par(ask = TRUE)

  b <- x$SIMEX.estimates
  p <- ncol(b)
  p.names <- colnames(b)
  lam <- x$lambda

  if (is.null(ylab)) ylab <- p.names
  if (is.null(show)) show <- rep(TRUE, p)

  a <- seq(-1, max(lam), by = 0.01)

  for (j in seq_len(p)) {
    if (!show[j]) next

    if (!is.null(x$extrapolation) && !is.null(x$extrapolation[[j]])) {
      fit_j <- x$extrapolation[[j]]
      nd <- data.frame(lambda = a)
      if (x$extrapolation.method == "loglinear") {
        offset <- attr(fit_j, "loglinear_offset")
        if (is.null(offset)) offset <- 0
        d <- exp(predict(fit_j, newdata = nd)) - offset
      } else {
        d <- predict(fit_j, newdata = nd)
      }
      plot(lam + 1, b[, j], xlab = xlab, ylab = ylab[j], type = "n",
           main = p.names[j], ...)
      points(lam[-1] + 1, b[-1, j], pch = 19)
      points(lam[1] + 1, b[1, j], pch = 1)
      lines(a[a >= 0] + 1, d[a >= 0])
      lines(a[a < 0] + 1, d[a < 0], lty = 2)
      points(0, x$coefficients[j], pch = 4, cex = 1.5, col = "red")
    } else {
      plot(lam + 1, b[, j], xlab = xlab, ylab = ylab[j], type = "n",
           main = p.names[j], ...)
      points(lam[-1] + 1, b[-1, j], pch = 19)
      points(lam[1] + 1, b[1, j], pch = 1)
      abline(h = x$coefficients[j], lty = 2, col = "red")
      points(0, x$coefficients[j], pch = 4, cex = 1.5, col = "red")
    }
  }
}

#' @export
predict.simex <- function(object, newdata = NULL, type = "response", ...) {
  if (is.null(newdata)) {
    if (type == "link") return(object$family$linkfun(object$fitted.values))
    return(object$fitted.values)
  }

  mc_vars <- object$SIMEXvariable
  if (object$error.type == "mc" && length(mc_vars) >= 1L) {
    z_levels <- object$z.levels

    # Enforce training factor levels for all mc variables
    for (sv in mc_vars) {
      if (!is.null(z_levels) && sv %in% names(z_levels)) {
        orig <- as.character(newdata[[sv]])
        newdata[[sv]] <- factor(orig, levels = z_levels[[sv]])
        if (anyNA(newdata[[sv]]) && !anyNA(orig))
          stop("newdata has level(s) of '", sv, "' not seen in training: ",
               paste(setdiff(unique(orig), z_levels[[sv]]), collapse = ", "),
               call. = FALSE)
      } else if (!is.factor(newdata[[sv]])) {
        newdata[[sv]] <- factor(newdata[[sv]])
      }
    }

    if (length(mc_vars) == 1L) {
      sv <- mc_vars[1]
      z_new <- as.integer(newdata[[sv]]) - 1L
      K <- nrow(object$mc.matrix[[sv]])
      xm <- .build_x_mat(object$clean.formula, sv, newdata,
                         xlev = object$naive.model$xlevels)
      X_new <- .build_xi_hat(z_new, xm$x_mat, K)
    } else {
      # Multi-mc: use same manual design matrix construction as fitting
      z_hats_new <- list()
      K_vec <- integer(length(mc_vars))
      for (j in seq_along(mc_vars)) {
        sv <- mc_vars[j]
        z_hats_new[[j]] <- as.integer(newdata[[sv]]) - 1L
        K_vec[j] <- nrow(object$mc.matrix[[sv]])
      }
      xm <- .build_x_mat(object$clean.formula, mc_vars, newdata,
                         xlev = object$naive.model$xlevels)
      X_new <- .build_multi_xi_hat(z_hats_new, K_vec, xm$x_mat)
    }
  } else {
    # ME predict: use model.matrix from clean formula, enforcing the
    # training factor levels so unseen/reordered/character levels cannot
    # silently shift the contrasts.
    # A non-zero error mean was removed from the variable before fitting.
    for (sv in names(object$me.shift)[object$me.shift != 0])
      newdata[[sv]] <- newdata[[sv]] - object$me.shift[[sv]]
    tt <- delete.response(terms(object$clean.formula))
    mf <- model.frame(tt, data = newdata,
                      xlev = object$naive.model$xlevels)
    X_new <- model.matrix(tt, mf)
  }

  eta <- as.numeric(X_new %*% object$coefficients)
  if (type == "link") return(eta)
  object$family$linkinv(eta)
}

#' @export
coef.simex <- function(object, ...) object$coefficients

#' @export
vcov.simex <- function(object, ...) object[["vcov"]]

#' @export
residuals.simex <- function(object, ...) object$residuals

#' @export
fitted.simex <- function(object, ...) object$fitted.values

#' @export
nobs.simex <- function(object, ...) object$n

#' @export
family.simex <- function(object, ...) object$family

#' @export
formula.simex <- function(x, ...) x$formula

#' @export
confint.simex <- function(object, parm, level = 0.95, ...) {
  cf <- coef(object)
  if (is.null(object[["vcov"]]))
    stop("No variance estimates available. Rerun with jackknife = TRUE.")

  ses <- .simex_se(object[["vcov"]])
  names(ses) <- names(cf)
  a <- (1 - level) / 2
  # t quantiles on n - p df, matching the p-values in summary.simex
  fac <- qt(c(a, 1 - a), df = object$n - object$p)

  pnames <- names(cf)
  if (missing(parm)) parm <- pnames
  else if (is.numeric(parm)) parm <- pnames[parm]

  ci <- cbind(cf[parm] + fac[1] * ses[parm],
              cf[parm] + fac[2] * ses[parm])
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
  ci
}


# =========================================================================
# Internal: estimated misclassification matrices in mc()
# =========================================================================

#' Estimates attached to mc() terms
#' @keywords internal
.simex_estimates <- function(parsed) {
  terms <- c(parsed$mc_terms, if (!is.null(parsed$response_mc))
    list(parsed$response_mc))
  out <- list()
  for (tm in terms) if (!is.null(tm$estimate)) out[[tm$variable]] <- tm$estimate
  out
}

#' Make a misclassification matrix valid for fractional powers
#' @keywords internal
.simex_valid_power <- function(Pi, label, warn = TRUE, given = FALSE) {
  if (isTRUE(tryCatch(check.mc.matrix(list(Pi)), error = function(e) FALSE)))
    return(Pi)
  what <- if (given) "matrix" else "estimate"
  fixed <- tryCatch(build.mc.matrix(Pi), error = function(e)
    tryCatch(build.mc.matrix(Pi, method = "jlt"), error = function(e2)
      stop("mc(", label, "): the misclassification ", what, " has no valid ",
           "fractional powers (check.mc.matrix()), which the simulation ",
           "needs, and no valid matrix close to it could be built ",
           "(build.mc.matrix()).", call. = FALSE)))
  if (warn) {
    if (given)
      warning("mc(", label, "): the misclassification matrix has no valid ",
              "fractional powers (check.mc.matrix()), which the simulation ",
              "needs for lambda > 0; using the nearest valid matrix from ",
              "build.mc.matrix() (largest change ",
              signif(max(abs(fixed - Pi)), 2), "). Give build.mc.matrix(Pi) ",
              "to use it without this warning, or the estimate_mc() result ",
              "if Pi was estimated.", call. = FALSE)
    else
      warning("mc(", label, "): the estimated misclassification matrix has ",
              "no valid fractional powers (check.mc.matrix()); using the ",
              "nearest valid matrix from build.mc.matrix().", call. = FALSE)
  }
  dimnames(fixed) <- dimnames(Pi)
  fixed
}

#' Check estimates against the data and prepare their matrices
#' @keywords internal
.simex_prepare_estimates <- function(parsed, data) {
  prep <- function(tm) {
    est <- tm$estimate
    if (is.null(est)) return(tm)
    if (!is.null(est$misclass$model))
      stop("mc(", tm$variable, "): simex() needs one misclassification ",
           "matrix; the estimate_mc() object has a misclassification model ",
           "(misclass_formula).", call. = FALSE)
    x <- data[[tm$variable]]
    codes <- match(as.character(x), est$levels) - 1L
    if (anyNA(codes))
      stop("mc(", tm$variable, "): values ",
           paste0("'", unique(as.character(x)[is.na(codes)]), "'",
                  collapse = ", "),
           " are not categories of the estimate (",
           paste(est$levels, collapse = ", "), ").", call. = FALSE)
    if (isTRUE(est$main_dependent) &&
        !identical(as.integer(codes), as.integer(est$z_hat)))
      stop("mc(", tm$variable, "): the estimate_mc() object was computed ",
           "with other main-study proxies (internal validation or ",
           "prevalence = 'em'); rows must match the data.", call. = FALSE)
    tm$mc_matrix <- .simex_valid_power(tm$mc_matrix, tm$variable)
    tm
  }
  parsed$mc_terms <- lapply(parsed$mc_terms, prep)
  if (!is.null(parsed$response_mc)) parsed$response_mc <- prep(parsed$response_mc)
  # Labels are checked; code the mc() variables in the estimate's order.
  for (tm in c(parsed$mc_terms, list(parsed$response_mc))) {
    if (is.null(tm$estimate)) next
    x <- data[[tm$variable]]
    if (!is.factor(x) || !identical(levels(x), tm$estimate$levels))
      data[[tm$variable]] <- factor(as.character(x),
                                    levels = tm$estimate$levels)
  }
  list(parsed = parsed, data = data)
}

#' One draw of an estimated misclassification matrix
#' @keywords internal
.simex_draw_estimate <- function(est, label) {
  V <- est$vcov
  if (any(!is.finite(V)))
    stop("mc(", label, "): the estimate has no finite covariance; use ",
         "mc_variance = 'conditional'.", call. = FALSE)
  for (try in seq_len(200L)) {
    e <- MASS::mvrnorm(1L, unname(est$eta), V)
    par <- est$map(e)
    if (all(par$Pi >= 0 & par$Pi <= 1)) {
      Pi <- par$Pi
      dimnames(Pi) <- list(est$levels, est$levels)
      return(list(Pi = .simex_valid_power(Pi, label, warn = FALSE)))
    }
  }
  stop("mc(", label, "): could not draw a valid misclassification matrix; ",
       "use mc_variance = 'conditional'.", call. = FALSE)
}

#' Propagate estimated matrices by draws and Rubin's rule
#' @keywords internal
.simex_mc_draws <- function(result, parsed, family, data, method, lambda, B,
                            extrapolation, jackknife, weights, seed, cl, M) {
  draw_terms <- function(p) {
    p$mc_terms <- lapply(p$mc_terms, function(tm) {
      if (is.null(tm$estimate)) return(tm)
      d <- .simex_draw_estimate(tm$estimate, tm$variable)
      tm$mc_matrix <- d$Pi
      tm
    })
    if (!is.null(p$response_mc$estimate)) {
      d <- .simex_draw_estimate(p$response_mc$estimate, p$response_mc$variable)
      p$response_mc$mc_matrix <- d$Pi
    }
    p
  }
  # Draw all matrices first: each SIMEX fit resets the random-number
  # stream with its own seed (common random numbers across draws).
  drawn <- .mc_with_seed(seed + 1L, lapply(seq_len(M), function(m)
    draw_terms(parsed)))
  draws <- lapply(drawn, function(pm) {
    fit <- tryCatch(suppressWarnings(
      .simex_discrete(pm, family, data, method, lambda, B, extrapolation,
                      jackknife, weights, seed, cl)),
      error = function(e) NULL)
    if (is.null(fit) || is.null(fit[["vcov"]])) NULL else
      list(coef = fit$coefficients, vcov = fit[["vcov"]],
           # kept so that refit() can redo the extrapolation of every draw
           theta = if (identical(method, "standard")) fit$theta,
           estimates = if (identical(method, "standard")) fit$SIMEX.estimates)
  })
  ok <- !vapply(draws, is.null, logical(1))
  if (sum(ok) < 2L) {
    warning("Fewer than two draws of the misclassification matrix could be ",
            "fitted; the covariance treats the estimate as known.",
            call. = FALSE)
    result$mc.variance <- "conditional"
    return(result)
  }
  draws <- draws[ok]
  coefs <- do.call(rbind, lapply(draws, `[[`, "coef"))
  within <- Reduce(`+`, lapply(draws, `[[`, "vcov")) / length(draws)
  V <- within + (1 + 1 / length(draws)) * stats::cov(coefs)
  dimnames(V) <- dimnames(result$vcov)
  result$vcov.conditional <- result$vcov
  result$vcov <- V
  result$mc.draws <- list(M = M, failed = sum(!ok), coefficients = coefs,
                          theta = lapply(draws, `[[`, "theta"),
                          estimates = lapply(draws, `[[`, "estimates"))
  result$vcov.assumption <- paste0(
    "estimated Pi: Rubin's rule over ", length(draws),
    " draws from the estimate's sampling distribution")
  result
}


# =========================================================================
# Internal: frequency weights in the simulated refits
# =========================================================================

#' Expand whole-number frequency weights for the simulation step
#'
#' A row with frequency weight \code{w} stands for \code{w} units. In the
#' simulation step each of them gets its own simulated error (or resampled
#' category), which a single weighted row cannot represent: it shares one
#' draw among its copies, and the between-replicate variance that the
#' jackknife subtracts is then too large by about
#' \eqn{\sum w^2 / \sum w}. Whole-number weights are therefore expanded
#' into rows before fitting, which gives exactly the fit of the expanded
#' data (same seed, rows in the order \code{rep(seq_len(n), weights)}).
#' Fractional weights, and weights whose sum exceeds
#' \code{getOption("mismeasured.simex_max_rows", 1e6)}, are left to the
#' weighted algorithm.
#' @param parsed parsed formula (a per-row \code{me()} sd is expanded too).
#' @param data,weights data and frequency weights (or \code{NULL}).
#' @return A list with \code{parsed}, \code{data}, \code{weights}
#'   (\code{NULL} after expansion) and \code{expanded}: \code{NULL} or the
#'   row \code{index} of the expanded data and the position of the
#'   \code{first} copy of every data row.
#' @keywords internal
.simex_expand <- function(parsed, data, weights) {
  out <- list(parsed = parsed, data = data, weights = weights,
              expanded = NULL)
  if (is.null(weights)) return(out)
  w <- as.numeric(weights)
  if (any(abs(w - round(w)) > 1e-8) || all(round(w) == 1)) return(out)
  w <- round(w)
  max_rows <- getOption("mismeasured.simex_max_rows", 1e6)
  if (sum(w) > max_rows) {
    warning("The frequency weights sum to ", format(sum(w)), ", more than ",
            "getOption(\"mismeasured.simex_max_rows\") = ", format(max_rows),
            " rows; the weighted algorithm is used, whose standard errors ",
            "are an approximation to those of the expanded data.",
            call. = FALSE)
    return(out)
  }
  n <- nrow(data)
  idx <- rep.int(seq_len(n), w)
  out$parsed$me_terms <- lapply(parsed$me_terms, function(tm) {
    if (length(tm$sd) == n && n > 1L) tm$sd <- tm$sd[idx]
    tm
  })
  out$data <- data[idx, , drop = FALSE]
  rownames(out$data) <- NULL
  out["weights"] <- list(NULL)
  out$expanded <- list(index = idx, first = match(seq_len(n), idx))
  out
}

#' Delta-method covariance for an estimated misclassification matrix
#'
#' For the improved method without simulation the corrected coefficients
#' are a smooth function \eqn{\hat\theta(\hat\eta)} of the parameters
#' \eqn{\hat\eta} of the \code{\link{estimate_mc}} object. With \eqn{J} the
#' (numerical) Jacobian, the covariance is
#' \deqn{V_\theta + J V_\eta J^\top + C J^\top + J C^\top,}
#' where \eqn{V_\theta} treats the matrix as known, \eqn{V_\eta} is the
#' covariance of the estimate (with its sampling design) and \eqn{C} is the
#' covariance of the two, from the per-unit influence functions. \eqn{C} is
#' zero for an external audit and matters for an internal one, whose units
#' are rows of the main study.
#' @keywords internal
.simex_mc_delta <- function(result, parsed, family, data, lambda, B,
                            extrapolation, weights, seed, cl, influence) {
  tm <- parsed$mc_terms[[1L]]
  est <- tm$estimate
  cond <- result[["vcov"]]
  fallback <- function(why) {
    warning("mc(", tm$variable, "): ", why, "; the covariance treats the ",
            "estimated misclassification matrix as known.", call. = FALSE)
    result$mc.variance <- "conditional"
    result
  }
  V_eta <- est$vcov
  if (is.null(V_eta) || any(!is.finite(V_eta)))
    return(fallback("the estimate has no finite covariance"))
  coef_at <- function(eta) {
    Pi <- est$map(eta)$Pi
    dimnames(Pi) <- list(est$levels, est$levels)
    pm <- parsed
    pm$mc_terms[[1L]]$mc_matrix <- Pi
    suppressWarnings(
      .simex_discrete(pm, family, data, "improved", lambda, B, extrapolation,
                      FALSE, weights, seed, cl))$coefficients
  }
  J <- tryCatch(.mc_num_jacobian(coef_at, unname(est$eta), h = 1e-5),
                error = function(e) NULL)
  if (is.null(J) || any(!is.finite(J)))
    return(fallback("the coefficients could not be differentiated with respect to the estimate"))
  V <- cond + J %*% V_eta %*% t(J)

  # Covariance between the main-study part and the estimate: the units of
  # an internal audit (and the main rows of an estimate that uses the
  # main-study proxies) contribute to both.
  n <- if (is.null(influence)) 0L else nrow(influence)
  r <- if (n && is.function(est$rows))
    tryCatch(est$rows(est$eta), error = function(e) NULL)
  vb <- est$validation
  internal <- identical(vb$type, "internal")
  if (!is.null(r) && (internal || !is.null(r$m))) {
    G <- if (is.null(r$m)) matrix(0, n, length(est$eta)) else r$m
    A_inv <- tryCatch(solve(est$A), error = function(e) NULL)
    if (nrow(G) == n && !is.null(A_inv)) {
      if (internal) G[vb$index, ] <- G[vb$index, , drop = FALSE] + r$v
      freq <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
      cross <- crossprod(influence * freq, -G %*% t(A_inv)) %*% t(J)
      if (all(is.finite(cross))) {
        V_joint <- V + cross + t(cross)
        # keep the joint covariance when it is a valid one
        if (all(diag(V_joint) > 0)) V <- V_joint
      }
    }
  }
  dimnames(V) <- dimnames(cond)
  dimnames(J) <- list(rownames(cond), names(est$eta))
  result$vcov.conditional <- cond
  result$vcov <- V
  result$mc.jacobian <- J
  result$vcov.assumption <- paste0(
    "estimated Pi: delta method through the covariance of the ",
    "estimate_mc() object")
  result
}
