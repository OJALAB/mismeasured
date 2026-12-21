# ---------------------------------------------------------------------------
# sandwich-package integration: estfun() and bread() methods for mcglm
# Registered lazily on the sandwich generics (sandwich in Suggests).
# ---------------------------------------------------------------------------

#' Extract empirical estimating functions from an \code{mcglm} fit
#'
#' Returns the \eqn{n \times p} matrix of per-observation estimating
#' functions evaluated at the coefficients of the chosen \code{method}.
#' For \code{method = "cs"} these are the corrected-score contributions
#' \eqn{\phi_i(\hat\psi) = \hat\xi_i\{y_i - \mu(\tilde\eta_i)\} - m_i(\hat\psi)};
#' for \code{method = "sub"} these are the subtraction-correction contributions
#' \eqn{\hat\xi_i\{y_i - E[Y_i \mid \hat Z_i, x_i]\}};
#' for \code{"naive"}, \code{"bca"} and \code{"bcm"} they are the proxy-score
#' contributions \eqn{\hat\xi_i\{y_i - \mu(\tilde\eta_i)\}} at the naive
#' estimate, whose sandwich is the asymptotic variance of all three
#' estimators in the drifting regime, i.e. \code{vcov()} of a fit with
#' \code{vcov_corrected = FALSE}. The default variance of \code{"bca"} and
#' \code{"bcm"} at fixed misclassification probabilities
#' (\code{vcov_corrected = TRUE}) is the sandwich of a stacked system and
#' is not reproduced by these \eqn{p} estimating functions; use
#' \code{vcov()} for it.
#'
#' With known misclassification probabilities (no \code{validation}) the
#' other corrected methods have estimating functions too:
#' for \code{"cs_akn"} the corrected-score contributions built from the
#' unbiased surrogate of the true category; for \code{"ec"} and
#' \code{"il"} the scores of the induced (mixture) likelihood,
#' \eqn{\sum_\ell \omega_{i\ell} S_{i\ell}} with posterior class weights
#' \eqn{\omega_{i\ell}}; and for \code{"onestep"} with fixed mixture
#' weights the same likelihood scores at the one-step estimate. For the
#' gaussian family the scale parameter is profiled out: the columns are
#' the scores of the regression coefficients minus their projection on
#' the score of \eqn{\log\sigma}, and \code{bread()} is the inverse of the
#' matching Schur complement, so that the sandwich is the block of the
#' regression coefficients of the full sandwich. The sandwich of these
#' functions equals \code{vcov()} for \code{"cs_akn"}, \code{"ec"} and
#' \code{"il"}. For \code{"onestep"} it is the robust (sandwich)
#' covariance of the maximum likelihood estimate, whereas \code{vcov()}
#' is the inverse Hessian; the two agree asymptotically when the model is
#' correct.
#'
#' With a known misclassification matrix and no \code{pi_z},
#' \code{mcglm()} estimates the prevalence from the proxies, and the rows
#' of \code{"sub"}, \code{"cs"}, \code{"ec"}, \code{"il"} and
#' \code{"onestep"} include its effect: \eqn{U_i + D h_i}, with \eqn{D}
#' the derivative of the mean estimating function in the prevalence and
#' \eqn{h_i = \Pi^{-1}(e_{\hat Z_i} - \hat p)} the influence of unit
#' \eqn{i} on \eqn{\hat\pi = \Pi^{-1}\hat p}. Their sandwich then
#' includes the variance of \eqn{\hat\pi}, as \code{vcov()} does, and
#' clustered sandwiches (\code{sandwich::vcovCL()}) cluster it too.
#'
#' Together with \code{\link{bread.mcglm}} this makes \code{mcglm} fits work
#' with the \pkg{sandwich} ecosystem (\code{meat()},
#' \code{lmtest::coeftest(vcov. = )}, bootstrap tools, ...).
#'
#' @section Assembling the sandwich:
#' Prefer \code{vcov(fit, method = )}: it already \emph{is} the correct
#' sandwich \eqn{J^{-1} S J^{-\top}/n}. Do not pass \code{method} to
#' \code{sandwich::sandwich()} -- it forwards extra arguments to the meat
#' but \emph{not} to the bread, silently mixing estimators -- and note
#' that \code{sandwich::sandwich()} assembles \code{bread \%*\% meat \%*\%
#' bread} without a transpose, which is only valid for a symmetric
#' bread: that of \code{"naive"}, \code{"bca"}, \code{"bcm"},
#' \code{"cs_akn"}, \code{"ec"}, \code{"il"} and \code{"onestep"}; the
#' corrected-score bread \eqn{(\hat I + \hat M)^{-1}} of \code{"cs"} and
#' the bread of \code{"sub"} are not symmetric. To assemble by
#' hand: \code{B \%*\% meat(fit, method = m) \%*\% t(B) / n} with
#' \code{B = bread(fit, method = m)}, which reproduces
#' \code{vcov(fit, method = m)} exactly for unweighted fits without
#' \code{validation} (for \code{"bca"} and \code{"bcm"}: of a fit with
#' \code{vcov_corrected = FALSE}; for \code{"onestep"}: the robust
#' sandwich, not the inverse Hessian of \code{vcov()}). With probabilities
#' estimated from \code{validation},
#' \code{estfun()} returns the \code{"naive"}, \code{"bca"}, \code{"bcm"}
#' and \code{"cs"} scores conditional on the estimates, and is an error for
#' \code{"sub"}, \code{"cs_akn"}, \code{"ec"}, \code{"il"} and
#' \code{"onestep"}, whose estimating equations then involve the estimated
#' probabilities (and differ on internal validation rows); use
#' \code{vcov(fit, method = )} for the stacked sandwich
#' that includes the uncertainty of the estimated probabilities.
#'
#' @param x An \code{mcglm} object.
#' @param method One of \code{"naive"}, \code{"bca"}, \code{"bcm"},
#'   \code{"cs"}, \code{"sub"} and, for fits with known misclassification
#'   probabilities, \code{"cs_akn"}, \code{"ec"}, \code{"il"} and
#'   \code{"onestep"} (fixed mixture weights; not the gaussian family with
#'   \code{homoskedastic = FALSE}). Defaults to the method that
#'   \code{\link{coef.mcglm}} and \code{\link{vcov.mcglm}} use (the last
#'   one fitted), so that \code{sandwich::sandwich(fit)} and
#'   \code{coef(fit)} describe the same estimator. When that method has no
#'   estimating functions in this fit -- \code{"cs_akn"}, \code{"ec"},
#'   \code{"il"} or \code{"onestep"} with a \code{validation} sample,
#'   whose equations involve the estimated probabilities, and
#'   \code{"onestep"} with free mixture weights -- the last fitted method
#'   that has them is used instead and a message names it (an error only
#'   when none was fitted); the result then describes that method, not the
#'   one of \code{coef(fit)}.
#' @param ... Unused.
#' @return An \eqn{n \times p} numeric matrix. With frequency weights the
#'   rows are multiplied by the weights (the \pkg{sandwich} convention for
#'   \code{glm}), in which case \code{sandwich::sandwich()} treats them as
#'   probability weights and differs from \code{vcov()}, which treats them
#'   as frequencies. For a grouped binomial response (\code{weights} =
#'   trials) \code{vcov()} also takes a row as one unit, and the two
#'   agree.
#' @seealso \code{\link{bread.mcglm}}, \code{\link{vcov.mcglm}}
#' @exportS3Method sandwich::estfun
estfun.mcglm <- function(x, method = NULL, ...) {
  if (isTRUE(x$is_multinomial))
    stop("estfun() is not available for multinomial mcglm fits.")
  method <- .mcglm_sandwich_method(x, method)
  psi <- .mcglm_sandwich_coef(x, method)
  fam <- .normalize_family(x$family)

  if (method %in% c("cs_akn", "ec", "il", "onestep")) {
    ef <- if (method == "cs_akn")
      .akn_phi(psi, x$y, .mcglm_akn_known_surrogate(x), x$x, x$K, fam) else
      .mcglm_sandwich_lik(x, method, psi)$U
    if (!is.null(x$weights)) ef <- x$weights * ef
    colnames(ef) <- names(stats::coef(x, method = method))
    return(ef)
  }

  eta   <- .mcglm_linear_predictor(x, psi)
  resid <- x$y - fam$linkinv(eta)
  ef    <- x$xi_hat * resid

  if (method == "cs") {
    mc <- x$misclass
    if (x$K == 2L) {
      ef <- ef - .mcglm_compute_m_bin(psi, x$x, fam$linkinv, mc$c1, mc$c2)
    } else {
      pr <- .mcglm_cs_probs(mc)
      ef <- ef - .mcglm_compute_m_multi(psi, x$x, x$K, fam$linkinv, pr$Pi,
                                        pr$pi_z)
    }
  }

  if (method == "sub")
    ef <- .mcglm_sub_parts(psi, x$y, x$xi_hat, x$x, x$K, fam,
                           .mcglm_sub_known_Wi(x))$U
  if (method %in% c("sub", "cs")) {
    Dh <- .mcglm_pi_em_rows_fit(x, method, psi)
    if (!is.null(Dh)) ef <- ef + Dh
  }
  if (!is.null(x$weights)) ef <- x$weights * ef
  colnames(ef) <- names(stats::coef(x, method = method))
  ef
}

#' Bread matrix for an \code{mcglm} fit
#'
#' Returns the inverse of the (negated, averaged) Jacobian of the estimating
#' functions in \code{\link{estfun.mcglm}}: \eqn{(\hat I + \hat M)^{-1}} for
#' \code{method = "cs"}, \eqn{\{N^{-1}\sum_i \hat\xi_i\,
#' \partial\nu_i/\partial\psi^\top\}^{-1}} for \code{"sub"} (known
#' probabilities only), each evaluated at that method's coefficients, and
#' \eqn{\hat I^{-1}} at the naive estimate for \code{"naive"},
#' \code{"bca"} and \code{"bcm"} (the drifting-regime variance; see
#' \code{\link{estfun.mcglm}}). For \code{"cs_akn"} it is the inverse of
#' the corrected information, and for \code{"ec"}, \code{"il"} and
#' \code{"onestep"} the inverse of the observed information of the induced
#' likelihood (Louis' identity), with the gaussian scale profiled out.
#'
#' @param x An \code{mcglm} object.
#' @param method As in \code{\link{estfun.mcglm}}.
#' @param ... Unused.
#' @return A \eqn{p \times p} matrix, such that
#'   \code{sandwich::sandwich(fit)} assembles
#'   \eqn{n^{-1} B \,\hat S\, B^\top} with \eqn{\hat S} from
#'   \code{estfun.mcglm}.
#' @seealso \code{\link{estfun.mcglm}}, \code{\link{vcov.mcglm}}
#' @exportS3Method sandwich::bread
bread.mcglm <- function(x, method = NULL, ...) {
  if (isTRUE(x$is_multinomial))
    stop("bread() is not available for multinomial mcglm fits.")
  method <- .mcglm_sandwich_method(x, method)
  psi <- .mcglm_sandwich_coef(x, method)
  fam <- .normalize_family(x$family)
  wt  <- x$weights

  if (method %in% c("cs_akn", "ec", "il", "onestep")) {
    J <- if (method == "cs_akn") {
      # mean over the weight sum, as the helpers below
      Jm <- .akn_information(psi, x$y, .mcglm_akn_known_surrogate(x), x$x,
                             x$K, fam, wt = wt)
      if (is.null(wt)) Jm else Jm * (sum(wt) / x$n)
    } else {
      -.mcglm_sandwich_lik(x, method, psi)$J / x$n
    }
    B <- solve(J)
    nms <- names(stats::coef(x, method = method))
    dimnames(B) <- list(nms, nms)
    return(B)
  }

  if (x$K == 2L) {
    J <- .mcglm_compute_Ihat(psi, x$xi_hat, fam$mu.eta, wt = wt)
    if (method == "cs") {
      mc <- x$misclass
      J <- J + .mcglm_compute_Mhat_bin(psi, x$x, fam$linkinv, fam$mu.eta,
                                       mc$c1, mc$c2, wt = wt)
    }
  } else {
    J <- .mcglm_compute_Ihat_multi(psi, x$xi_hat, x$z_hat, x$K, fam$mu.eta,
                                   wt = wt)
    if (method == "cs") {
      mc <- x$misclass
      pr <- .mcglm_cs_probs(mc)
      J <- J + .mcglm_compute_Mhat_multi(psi, x$x, x$K, fam$linkinv, pr$Pi,
                                         pr$pi_z, wt = wt,
                                         mu_dot_fun = fam$mu.eta)
    }
  }
  if (method == "sub") {
    w <- if (is.null(wt)) rep(1, x$n) else wt
    D <- .mcglm_sub_parts(psi, x$y, x$xi_hat, x$x, x$K, fam,
                          .mcglm_sub_known_Wi(x))$D
    J <- crossprod(x$xi_hat * w, D) / sum(w)
  }
  # the internal helpers average with weight-sum N; rescale to the
  # per-observation (1/n) convention that sandwich::sandwich() assumes
  if (!is.null(wt)) J <- J * (sum(wt) / x$n)

  B <- solve(J)
  nms <- names(stats::coef(x, method = method))
  dimnames(B) <- list(nms, nms)
  B
}

#' Probabilities that a K > 2 cs fit used: per row with formula models,
#' else the constant ones
#' @keywords internal
.mcglm_cs_probs <- function(mc) {
  if (is.null(mc$Pi_rows)) list(Pi = mc$Pi, pi_z = mc$pi_z) else
    list(Pi = mc$Pi_rows, pi_z = mc$pi_rows)
}

#' Methods of a fit that have estimating functions
#'
#' \code{"naive"}, \code{"bca"}, \code{"bcm"}, \code{"cs"} and
#' \code{"sub"} always (\code{"sub"} stops later with a validation
#' sample); \code{"cs_akn"}, \code{"ec"}, \code{"il"} and fixed-weight
#' \code{"onestep"} when the misclassification probabilities are known,
#' so that the method is an M-estimator in the regression parameters (and
#' the gaussian scale).
#' @return Named character vector: the supported methods, and as attribute
#'   \code{"why"} the reason for each unsupported one.
#' @keywords internal
.mcglm_sandwich_supported <- function(x) {
  supported <- c("naive", "bca", "bcm", "cs", "sub")
  why <- character()
  known <- identical(x$validation_design, "known")
  for (m in c("cs_akn", "ec", "il"))
    if (known) supported <- c(supported, m) else
      why[[m]] <- paste0("with a validation sample its estimating equation ",
                         "involves the estimated probabilities")
  why[["onestep"]] <- if (!known)
    "with a validation sample its covariance is a stacked sandwich" else
    if (!isTRUE(x$fix_omega))
      "with free mixture weights it has no per-row scores here" else
    if (is.null(x$onestep_par))
      "the fit does not store its nuisance parameters" else
    if (!isTRUE(x$onestep_par$homoskedastic) &&
        identical(.normalize_family(x$family)$family, "gaussian"))
      "with homoskedastic = FALSE it has no per-row scores here" else ""
  if (!nzchar(why[["onestep"]])) {
    supported <- c(supported, "onestep")
    why <- why[names(why) != "onestep"]
  }
  structure(supported, why = why)
}

#' Method for estfun() and bread(): the one given, or the default method
#' of coef() and vcov()
#'
#' The default must be the estimator that \code{coef()} returns: falling
#' back on another fitted method would pair one estimator's coefficients
#' with another's sandwich in \code{sandwich::sandwich(fit)} or
#' \code{lmtest::coeftest(fit, vcov. = sandwich::sandwich)}. When the
#' default method has no estimating functions in this fit, the fallback is
#' named in a message.
#' @keywords internal
.mcglm_sandwich_method <- function(x, method = NULL) {
  supported <- .mcglm_sandwich_supported(x)
  why <- attr(supported, "why")
  supported <- as.character(supported)
  if (is.null(method)) {
    method <- .mcglm_default_method(x)
    if (!method %in% supported) {
      fitted <- intersect(x$method, supported)
      if (!length(fitted))
        stop("estfun() and bread() are available for methods ",
             paste0("'", supported, "'", collapse = ", "),
             " in this fit; none was fitted (use vcov(fit) for the ",
             "covariance of '", method, "').", call. = FALSE)
      used <- fitted[length(fitted)]
      message("estfun()/bread(): method '", method, "' (the one coef() and ",
              "vcov() use) has no estimating functions here; those of '",
              used, "' are returned. Give method = to choose.")
      method <- used
    }
    return(method)
  }
  method <- match.arg(method, c(supported, names(why)))
  if (!method %in% supported)
    stop("estfun() and bread() are not available for method '", method,
         "' in this fit: ", why[[method]], ". Use vcov(fit, method = '",
         method, "').", call. = FALSE)
  if (!method %in% names(x$coefficients))
    stop("Method '", method, "' was not fit. Available: ",
         paste(names(x$coefficients), collapse = ", "), call. = FALSE)
  method
}

#' The unbiased surrogate of a cs_akn fit with known probabilities
#' @keywords internal
.mcglm_akn_known_surrogate <- function(x) {
  mc <- x$misclass
  if (is.null(mc$Pi))     # per-observation p01, p10 (K = 2)
    return(matrix((x$z_hat - mc$p01) / (1 - mc$p01 - mc$p10), ncol = 1L))
  Q <- .akn_build_Q(mc$Pi, x$K)
  .akn_unbiased_surrogate(x$z_hat, Q$Q_inv, Q$p0, x$K)
}

#' Scores and observed information of the induced likelihood
#'
#' The estimating functions of \code{"ec"} and \code{"il"} with known
#' misclassification probabilities, and of \code{"onestep"} with fixed
#' mixture weights (the same likelihood): the posterior mean of the
#' complete-data score, with the Jacobian of Louis' identity. For the
#' gaussian family \eqn{\tau = \log\sigma} is profiled out, which leaves
#' the regression block of the sandwich unchanged: with \eqn{a =
#' J_{\psi\tau} / J_{\tau\tau}}, the rows are \eqn{U_\psi - a U_\tau} and
#' the Jacobian is the Schur complement \eqn{J_{\psi\psi} - a
#' J_{\tau\psi}}.
#' @param x An \code{mcglm} object.
#' @param method \code{"ec"}, \code{"il"} or \code{"onestep"}.
#' @param psi Its regression coefficients.
#' @return List with \code{U} (n x p rows, unweighted) and \code{J} (p x p
#'   Jacobian of the weighted sum of the rows).
#' @keywords internal
.mcglm_sandwich_lik <- function(x, method, psi) {
  mc <- x$misclass
  model <- .mcglm_ec_model(x$y, x$x, x$K, x$family)
  p <- x$p
  theta <- psi
  if (model$has_sigma) {
    tau <- if (method == "onestep") x$onestep_par$theta[p + 1L] else
      log(x$nuisance[[method]]$sigma)
    if (length(tau) != 1L || !is.finite(tau))
      stop("The fit does not hold the residual scale of method '", method,
           "'; refit to use estfun() and bread().", call. = FALSE)
    theta <- c(psi, tau)
  }
  Wi <- .mcglm_known_Wi(x$z_hat, x$K, Pi = mc$Pi, p01 = mc$p01, p10 = mc$p10,
                        pi_z = mc$pi_z)
  w <- if (is.null(x$weights)) rep(1, x$n) else x$weights
  parts <- .mcglm_ec_parts(theta, model, prior = Wi, w = w, jac = TRUE)
  U <- parts$U
  J <- parts$J
  Dh <- .mcglm_pi_em_rows_fit(x, method, theta)
  if (!is.null(Dh)) U <- U + Dh
  if (model$has_sigma) {
    i <- seq_len(p)
    a <- J[i, p + 1L] / J[p + 1L, p + 1L]
    U <- U[, i, drop = FALSE] - outer(U[, p + 1L], a)
    J <- J[i, i, drop = FALSE] - outer(a, J[p + 1L, i])
  }
  list(U = U, J = J)
}

#' Coefficients at which estfun() and bread() are evaluated: the naive
#' estimate for bca/bcm (the drifting-regime sandwich), else the method's
#' @keywords internal
.mcglm_sandwich_coef <- function(x, method) {
  at <- if (method %in% c("bca", "bcm")) "naive" else method
  psi <- unname(stats::coef(x, method = at))
  if (anyNA(psi))
    stop("Method '", method, "' has no estimates (NA) in this fit.",
         call. = FALSE)
  psi
}

#' Rows of the predictive matrix for a SUB fit with known probabilities
#'
#' \code{estfun()} and \code{bread()} return the SUB estimating functions
#' conditional on known \eqn{(\Pi, \pi_z)}. With a validation sample the
#' solved equation differs on validated rows and the probabilities are
#' estimated, so the stacked covariance from \code{vcov()} must be used.
#' @keywords internal
.mcglm_sub_known_Wi <- function(x) {
  if (!identical(x$validation_design, "known"))
    stop("estfun() and bread() for method = 'sub' are available only for ",
         "known misclassification probabilities; with a validation sample ",
         "use vcov(fit, method = 'sub'), the stacked sandwich.",
         call. = FALSE)
  mc <- x$misclass
  .mcglm_known_Wi(x$z_hat, x$K, Pi = mc$Pi, p01 = mc$p01, p10 = mc$p10,
                  pi_z = mc$pi_z)
}

#' Linear predictor at arbitrary coefficients (binary or multicategory:
#' the dummy encoding in xi_hat picks out the z-specific gamma, so a
#' single matrix product covers both cases)
#' @keywords internal
.mcglm_linear_predictor <- function(object, psi) {
  as.numeric(object$xi_hat %*% psi)
}

#' Parse an \code{mc()} model formula
#'
#' Public interface to the formula parsing used by \code{\link{mcglm}}:
#' splits \code{y ~ mc(z, Pi) + x1 + ...} into the response, the 0-based
#' proxy covariate, the model matrix of the remaining terms, and the
#' misclassification matrix. Intended for packages building on
#' \pkg{mismeasured} (e.g. survey-integration wrappers) that must
#' intercept the \code{mc()} term before standard formula machinery
#' (such as \code{\link[stats]{model.matrix}}) sees it.
#'
#' @param formula A formula with exactly one \code{\link{mc}} term on the
#'   right-hand side, e.g. \code{y ~ mc(z, Pi) + x1}.
#' @param data A data frame containing the variables.
#' @param env Environment in which to evaluate the \code{mc()} matrix
#'   argument (default: the caller's environment).
#' @param require_y Logical. If \code{FALSE}, a missing response column in
#'   \code{data} is allowed and \code{y} is returned as \code{NULL} --
#'   useful when parsing prediction data (e.g. a probability sample that
#'   carries no outcome).
#' @param z_levels Optional character vector of reference levels for the
#'   \code{mc()} variable (e.g. \code{fit$z_levels} from a fitted
#'   \code{mcglm}). When supplied, a factor/character \code{mc()} variable
#'   is recoded \emph{against these levels} -- the safe way to parse new
#'   data, whose own factor level set or order may differ -- and unseen
#'   levels raise an error. Ignored for integer-coded variables.
#' @param x_levels Optional named list of reference factor levels for the
#'   remaining covariates (e.g. \code{fit$x_levels}), applied via
#'   \code{model.frame(xlev = )} exactly like \code{predict.lm}.
#' @return A list with components \code{y} (numeric response, or
#'   \code{NULL} when absent and \code{require_y = FALSE}),
#'   \code{z_hat} (integer proxy, coded \code{0, ..., K-1}),
#'   \code{z_levels}/\code{x_levels} (factor bookkeeping for later
#'   prediction; \code{NULL}/empty for integer inputs),
#'   \code{x} (model matrix of the remaining terms, including an
#'   intercept), \code{Pi} (the \eqn{K \times K} misclassification
#'   matrix, or \code{NULL} if not supplied inside \code{mc()}), and
#'   \code{K} (number of categories).
#'
#' @examples
#' Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
#' df <- data.frame(y = rpois(50, 1), z = rbinom(50, 1, 0.4),
#'                  x1 = rnorm(50))
#' parts <- mc_parse_formula(y ~ mc(z, Pi) + x1, df)
#' str(parts)
#'
#' @seealso \code{\link{mc}}, \code{\link{mcglm}}
#' @export
mc_parse_formula <- function(formula, data, env = parent.frame(),
                             require_y = TRUE,
                             z_levels = NULL, x_levels = NULL) {
  .mcglm_parse_formula(formula, data, env, require_y = require_y,
                       z_levels = z_levels, x_levels = x_levels)
}
