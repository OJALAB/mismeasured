# =========================================================================
# refit generic and method
# =========================================================================

#' Refit a SIMEX model with a different extrapolation function
#'
#' Re-extrapolates the stored simulation results using a different fitting
#' method, without re-running the simulation step.
#'
#' @param object a \code{simex} object.
#' @param ... additional arguments, including \code{extrapolation}
#'   (\code{"quadratic"}, \code{"linear"}, or \code{"loglinear"}) and
#'   \code{jackknife} (logical or character).
#'
#' @return An updated \code{simex} object with new extrapolation results.
#'
#' @details
#' With \code{jackknife = FALSE} the covariance is dropped (the stored one
#' belongs to the previous extrapolation). For a fit that propagated an
#' estimated misclassification matrix (\code{mc_variance = "draws"}), the
#' stored draws are re-extrapolated too and combined by Rubin's rule, so the
#' covariance keeps the uncertainty of the estimate.
#'
#' @export
refit <- function(object, ...) UseMethod("refit")

#' @export
refit.simex <- function(object, extrapolation = "quadratic",
                        jackknife = TRUE, ...) {
  extrapolation <- match.arg(extrapolation,
                             c("quadratic", "linear", "loglinear"))

  # Improved MC-SIMEX uses exact correction — nothing to re-extrapolate

  if (!is.null(object$method) && object$method == "improved")
    stop("refit() is not applicable for improved MC-SIMEX ",
         "(exact correction, no extrapolation to change).", call. = FALSE)

  lambda <- object$lambda
  estimates <- object$SIMEX.estimates

  # Re-extrapolate
  extrap_result <- extrapolate_simex(lambda, estimates, extrapolation)
  object$coefficients <- extrap_result$coefficients
  object$extrapolation <- extrap_result$model
  object$extrapolation.method <- extrapolation

  # Re-estimate variance
  if (!isFALSE(jackknife) && !is.null(object$theta)) {
    jk_method <- if (is.character(jackknife)) jackknife else extrapolation

    if (object$error.type == "me") {
      vcov_jk <- jackknife_variance_simex(
        object$theta, object$naive.model, lambda[-1], jk_method,
        object$vcov.model, Var_naive = object$vcov.naive,
        sim_scale = .simex_sim_scale(object$freq.weights)
      )
    } else {
      # Standard MC-SIMEX — build xi_hat for variance estimation
      fam <- .normalize_family(object$family)
      y <- object$naive.model$y
      wt <- if (!is.null(object$naive.model$prior.weights))
        object$naive.model$prior.weights else rep(1.0, object$n)
      xi_hat <- .refit_build_xi_hat(object)

      vcov_jk <- jackknife_variance_mcsimex(
        object$theta, object$naive.coefficients, object$naive.model,
        lambda[-1], jk_method, fam, xi_hat, y, wt,
        freq = object$freq.weights
      )
    }
    p_names <- names(object$coefficients)
    rownames(vcov_jk) <- colnames(vcov_jk) <- p_names
    object$vcov <- vcov_jk
    .warn_negative_variance(vcov_jk)

    # Estimated misclassification matrix: redo Rubin's rule over the stored
    # draws; the jackknife above is only the within-draw part.
    if (!is.null(object$mc.draws)) {
      dr <- object$mc.draws
      usable <- object$error.type == "mc" && length(dr$theta) >= 2L &&
        !any(vapply(dr$theta, is.null, logical(1)))
      if (usable) {
        coefs <- do.call(rbind, lapply(dr$estimates, function(est)
          extrapolate_simex(lambda, est, extrapolation)$coefficients))
        within <- Reduce(`+`, lapply(dr$theta, function(th)
          jackknife_variance_mcsimex(
            th, object$naive.coefficients, object$naive.model, lambda[-1],
            jk_method, fam, xi_hat, y, wt, freq = object$freq.weights
          ))) / length(dr$theta)
        V <- within + (1 + 1 / length(dr$theta)) * stats::cov(coefs)
        dimnames(V) <- dimnames(vcov_jk)
        object$vcov.conditional <- vcov_jk
        object$vcov <- V
        object$mc.draws$coefficients <- coefs
      } else {
        warning("The stored fit has no per-draw simulation results, so the ",
                "refitted covariance treats the misclassification matrix as ",
                "known. Rerun simex() to propagate its uncertainty.",
                call. = FALSE)
        object$mc.variance <- "conditional"
        object$vcov.conditional <- NULL
        object$vcov.assumption <-
          "fixed Pi; conditional on the supplied misclassification matrix"
      }
    }
  } else {
    # The stored covariance belongs to the previous extrapolation. Keep the
    # element (as NULL): removing it would let `$vcov` partially match
    # `vcov.assumption`.
    object["vcov"] <- list(NULL)
    object$vcov.conditional <- NULL
  }

  # Update fitted values and residuals
  if (object$error.type == "me") {
    X <- object$naive.model$x
    eta <- as.numeric(X %*% object$coefficients)
  } else {
    xi_hat <- .refit_build_xi_hat(object)
    eta <- as.numeric(xi_hat %*% object$coefficients)
  }
  object$fitted.values <- object$family$linkinv(eta)
  object$residuals <- object$naive.model$y - object$fitted.values
  # a fit on expanded frequency-weighted data reports one value per data row
  if (!is.null(object$expanded)) {
    object$fitted.values <- object$fitted.values[object$expanded$first]
    object$residuals <- object$residuals[object$expanded$first]
  }

  object$call$extrapolation <- extrapolation
  object
}


#' Build xi_hat for MC-SIMEX refit, handling single-mc, multi-mc, and response-mc
#' @keywords internal
.refit_build_xi_hat <- function(object) {
  # Use stored xi.hat if available (always set since v0.3.0)
  if (!is.null(object$xi.hat))
    return(object$xi.hat)

  # Fallback for response-only mc (xi_hat = naive model's X)
  object$naive.model$x
}
