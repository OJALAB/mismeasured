# ---------------------------------------------------------------------------
# Estimators: naive, BCA, BCM, CS -- binary and multicategory
# Used by mcglm()
# ---------------------------------------------------------------------------

# ========================== BINARY CASE ==================================

#' Fit the naive GLM estimator (binary misclassification)
#' @keywords internal
.mcglm_fit_naive_bin <- function(y, xi_hat, family, wt = NULL) {
  fam <- .normalize_family(family)
  dat <- data.frame(y = y, xi_hat)
  if (is.null(wt)) {
    fit <- stats::glm(y ~ . - 1, data = dat, family = fam)
  } else {
    fit <- stats::glm(y ~ . - 1, data = dat, family = fam, weights = wt,
                      method = .glm_fit_wt)
  }
  list(
    coefficients = unname(stats::coef(fit)),
    fitted       = stats::fitted(fit),
    glm_fit      = fit
  )
}

#' Fixed-point iteration of the additive bias correction
#'
#' Iterates \eqn{\psi \leftarrow \hat\psi - \hat I(\hat\psi)^{-1}
#' \hat m(\psi)} from the one-step BCA estimate.
#' @param step \code{function(psi)}: the next iterate.
#' @param psi One-step estimate (first iterate).
#' @return List with \code{coefficients}, \code{converged} (successive
#'   iterates within \code{tol} and finite) and \code{iterations}.
#' @keywords internal
.mcglm_iterate_bca <- function(step, psi, max_iter, tol) {
  psi <- as.numeric(psi)
  converged <- FALSE
  iter <- 0L
  while (iter < max_iter && all(is.finite(psi))) {
    iter <- iter + 1L
    psi_new <- as.numeric(step(psi))
    done <- all(is.finite(psi_new)) && max(abs(psi_new - psi)) < tol
    psi <- psi_new
    if (done) {
      converged <- TRUE
      break
    }
  }
  list(coefficients = psi, converged = converged, iterations = iter)
}

#' Value of a BCA/BCM fit: the coefficients, or the list with convergence
#' @keywords internal
.mcglm_bc_value <- function(fit, details) {
  if (details) fit else as.numeric(fit$coefficients)
}

#' Additive bias correction (BCA) for binary misclassification
#'
#' @param details If \code{TRUE}, return a list with \code{coefficients},
#'   \code{converged} and \code{iterations} instead of the coefficients.
#' @keywords internal
.mcglm_fit_bca_bin <- function(psi_naive, y, xi_hat, x, family, c1, c2,
                               iterate = FALSE, max_iter = 500, tol = 1e-8,
                               wt = NULL, details = FALSE) {
  fam <- .normalize_family(family)
  I_hat_inv <- solve(.mcglm_compute_Ihat(psi_naive, xi_hat, fam$mu.eta,
                                          wt = wt))
  step <- function(psi)
    psi_naive - I_hat_inv %*%
      .mcglm_compute_mhat_bin(psi, x, fam$linkinv, c1, c2, wt = wt)
  psi <- as.numeric(step(psi_naive))
  fit <- if (!iterate)
    list(coefficients = psi, converged = all(is.finite(psi)),
         iterations = 1L) else
    .mcglm_iterate_bca(step, psi, max_iter, tol)
  .mcglm_bc_value(fit, details)
}

#' Newton iteration of the multiplicative bias correction
#'
#' One Newton step on the drift-corrected score from the naive estimate is
#' BCM; iterated to convergence it solves the corrected-score equation.
#' @param newton \code{function(psi)}: the Newton step at \code{psi}.
#' @return List with \code{coefficients}, \code{converged} and
#'   \code{iterations}.
#' @keywords internal
.mcglm_iterate_bcm <- function(newton, psi, iterate, max_iter, tol) {
  psi <- as.numeric(psi)
  converged <- FALSE
  iter <- 0L
  while (iter < (if (iterate) max_iter else 1L)) {
    iter <- iter + 1L
    step <- tryCatch(as.numeric(newton(psi)), error = function(e) NA_real_)
    psi <- psi + step
    if (!all(is.finite(psi))) break
    if (!iterate || max(abs(step)) < tol) {
      converged <- TRUE
      break
    }
  }
  list(coefficients = psi, converged = converged, iterations = iter)
}

#' Newton step of BCM, refused when the Jacobian is numerically singular
#'
#' \code{solve()} stops only for an exactly singular matrix; a Jacobian
#' \eqn{\hat I + \hat M} that is singular up to rounding returns a step of
#' the order of 1e14, which would be reported as the estimate. The
#' reciprocal condition number is taken after scaling by the diagonal of
#' the information, so that the scale of the covariates does not matter.
#' @param J The Jacobian \eqn{\hat I + \hat M}.
#' @param Phi The drift-corrected mean score.
#' @param I_hat The naive information (for the scaling).
#' @return The step \eqn{J^{-1}\Phi}; an error when \code{J} is singular.
#' @keywords internal
.mcglm_solve_jacobian <- function(J, Phi, I_hat) {
  d <- sqrt(pmax(diag(I_hat), .Machine$double.xmin))
  if (!all(is.finite(J)) || !all(is.finite(d)) ||
      rcond(J / tcrossprod(d)) < 1e-10)
    stop("the Jacobian of the drift-corrected score is singular")
  solve(J, Phi)
}

#' Multiplicative bias correction (BCM) for binary misclassification
#'
#' With \code{iterate = TRUE}, a Newton iteration that does not converge
#' falls back on the globalised solver of \code{"cs"} (the same equation).
#' @inheritParams .mcglm_fit_bca_bin
#' @keywords internal
.mcglm_fit_bcm_bin <- function(psi_naive, y, xi_hat, x, family, c1, c2,
                               iterate = FALSE, max_iter = 100, tol = 1e-8,
                               wt = NULL, details = FALSE) {
  fam <- .normalize_family(family)
  n <- length(y)
  N <- if (is.null(wt)) n else sum(wt)

  newton <- function(psi) {
    eta_tilde <- as.numeric(xi_hat %*% psi)
    resid <- y - fam$linkinv(eta_tilde)
    if (is.null(wt)) {
      U_hat <- colMeans(xi_hat * resid)
    } else {
      U_hat <- colSums(wt * xi_hat * resid) / N
    }
    m_hat <- .mcglm_compute_mhat_bin(psi, x, fam$linkinv, c1, c2, wt = wt)
    Phi   <- U_hat - m_hat

    I_hat <- .mcglm_compute_Ihat(psi, xi_hat, fam$mu.eta, wt = wt)
    M_hat <- .mcglm_compute_Mhat_bin(psi, x, fam$linkinv, fam$mu.eta, c1, c2,
                                      wt = wt)
    .mcglm_solve_jacobian(I_hat + M_hat, Phi, I_hat)
  }
  fit <- .mcglm_iterate_bcm(newton, psi_naive, iterate, max_iter, tol)
  if (iterate && !fit$converged) {
    cs <- tryCatch(.mcglm_fit_cs_bin(psi_naive, y, xi_hat, x, family, c1, c2,
                                     wt = wt), error = function(e) NULL)
    if (!is.null(cs) && isTRUE(cs$converged))
      fit <- list(coefficients = cs$coefficients, converged = TRUE,
                  iterations = fit$iterations + cs$iterations)
  }
  .mcglm_bc_value(fit, details)
}

#' Drift-corrected score estimator for binary misclassification
#'
#' Solves \eqn{N^{-1}\sum_i w_i\{\hat\xi_i(Y_i - \mu(\psi^\top\hat\xi_i)) -
#' m_i(\psi)\} = 0}; \code{c1} and \code{c2} are scalars or, for
#' covariate-dependent misclassification, one value per observation.
#' @return List with \code{coefficients}, \code{converged}, \code{termcd},
#'   \code{iterations} and \code{rows} (\code{function(psi)}: the
#'   estimating-function rows).
#' @keywords internal
.mcglm_fit_cs_bin <- function(psi_init, y, xi_hat, x, family, c1, c2,
                              wt = NULL) {
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)

  phi_mean <- function(psi) {
    eta_tilde <- as.numeric(xi_hat %*% psi)
    resid     <- y - fam$linkinv(eta_tilde)
    if (is.null(wt)) {
      score <- colMeans(xi_hat * resid)
    } else {
      score <- colSums(wt * xi_hat * resid) / N
    }
    m_hat <- .mcglm_compute_mhat_bin(psi, x, fam$linkinv, c1, c2, wt = wt)
    score - m_hat
  }

  phi_jac <- function(psi) {
    I_hat <- .mcglm_compute_Ihat(psi, xi_hat, fam$mu.eta, wt = wt)
    M_hat <- .mcglm_compute_Mhat_bin(psi, x, fam$linkinv, fam$mu.eta, c1, c2,
                                      wt = wt)
    -(I_hat + M_hat)
  }

  sol <- nleqslv::nleqslv(psi_init, phi_mean, jac = phi_jac,
                           control = list(maxit = 500, ftol = 1e-12))
  # no warning here: mcglm() reports a failure with a range test
  list(coefficients = sol$x, converged = sol$termcd <= 2,
       termcd = sol$termcd, iterations = sol$iter,
       rows = function(psi)
         xi_hat * (y - fam$linkinv(drop(xi_hat %*% psi))) -
           .mcglm_compute_m_bin(psi, x, fam$linkinv, c1, c2))
}


# ========================= MULTICATEGORY CASE ============================

#' Fit the naive GLM estimator (multicategory misclassification)
#' @keywords internal
.mcglm_fit_naive_multi <- function(y, xi_hat, family, wt = NULL) {
  fam <- .normalize_family(family)
  dat <- data.frame(y = y, xi_hat)
  if (is.null(wt)) {
    fit <- stats::glm(y ~ . - 1, data = dat, family = fam)
  } else {
    fit <- stats::glm(y ~ . - 1, data = dat, family = fam, weights = wt,
                      method = .glm_fit_wt)
  }
  list(
    coefficients = unname(stats::coef(fit)),
    fitted       = stats::fitted(fit),
    glm_fit      = fit
  )
}

#' BCA for multicategory misclassification
#' @inheritParams .mcglm_fit_bca_bin
#' @keywords internal
.mcglm_fit_bca_multi <- function(psi_naive, y, xi_hat, z_hat, x, K, family,
                                 Pi, pi_z, iterate = FALSE, max_iter = 500,
                                 tol = 1e-8, wt = NULL, details = FALSE) {
  fam <- .normalize_family(family)
  I_hat_inv <- solve(.mcglm_compute_Ihat_multi(psi_naive, xi_hat, z_hat, K,
                                                fam$mu.eta, wt = wt))
  step <- function(psi)
    psi_naive - I_hat_inv %*%
      .mcglm_compute_mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt)
  psi <- as.numeric(step(psi_naive))
  fit <- if (!iterate)
    list(coefficients = psi, converged = all(is.finite(psi)),
         iterations = 1L) else
    .mcglm_iterate_bca(step, psi, max_iter, tol)
  .mcglm_bc_value(fit, details)
}

#' BCM for multicategory misclassification
#' @inheritParams .mcglm_fit_bcm_bin
#' @keywords internal
.mcglm_fit_bcm_multi <- function(psi_naive, y, xi_hat, z_hat, x, K, family,
                                 Pi, pi_z, iterate = FALSE, max_iter = 100,
                                 tol = 1e-8, wt = NULL,
                                 jacobian = c("analytical", "numerical"),
                                 details = FALSE) {
  jacobian <- match.arg(jacobian)
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)
  s   <- K - 1
  r   <- ncol(x)

  newton <- function(psi) {
    gamma <- c(0, psi[seq_len(s)])
    alpha <- psi[(s + 1):(s + r)]
    eta_base  <- as.numeric(x %*% alpha)
    eta_tilde <- eta_base + gamma[z_hat + 1]
    resid <- y - fam$linkinv(eta_tilde)
    if (is.null(wt)) {
      U_hat <- colMeans(xi_hat * resid)
    } else {
      U_hat <- colSums(wt * xi_hat * resid) / N
    }
    m_hat <- .mcglm_compute_mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt)
    Phi   <- U_hat - m_hat

    I_hat <- .mcglm_compute_Ihat_multi(psi, xi_hat, z_hat, K, fam$mu.eta,
                                        wt = wt)
    M_hat <- .mcglm_compute_Mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt,
                                        jacobian = jacobian,
                                        mu_dot_fun = fam$mu.eta)
    .mcglm_solve_jacobian(I_hat + M_hat, Phi, I_hat)
  }
  fit <- .mcglm_iterate_bcm(newton, psi_naive, iterate, max_iter, tol)
  if (iterate && !fit$converged) {
    cs <- tryCatch(.mcglm_fit_cs_multi(psi_naive, y, xi_hat, z_hat, x, K,
                                       family, Pi, pi_z, wt = wt,
                                       jacobian = jacobian),
                   error = function(e) NULL)
    if (!is.null(cs) && isTRUE(cs$converged))
      fit <- list(coefficients = cs$coefficients, converged = TRUE,
                  iterations = fit$iterations + cs$iterations)
  }
  .mcglm_bc_value(fit, details)
}

#' Corrected-score estimator for multicategory misclassification
#' @keywords internal
.mcglm_fit_cs_multi <- function(psi_init, y, xi_hat, z_hat, x, K, family,
                                Pi, pi_z, wt = NULL,
                                jacobian = c("analytical", "numerical")) {
  jacobian <- match.arg(jacobian)
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)
  s   <- K - 1
  r   <- ncol(x)

  phi_mean <- function(psi) {
    gamma <- c(0, psi[seq_len(s)])
    alpha <- psi[(s + 1):(s + r)]
    eta_base <- as.numeric(x %*% alpha)
    eta_tilde <- eta_base + gamma[z_hat + 1]
    resid <- y - fam$linkinv(eta_tilde)
    if (is.null(wt)) {
      score <- colMeans(xi_hat * resid)
    } else {
      score <- colSums(wt * xi_hat * resid) / N
    }
    m_hat <- .mcglm_compute_mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt)
    score - m_hat
  }

  phi_jac <- function(psi) {
    I_hat <- .mcglm_compute_Ihat_multi(psi, xi_hat, z_hat, K, fam$mu.eta,
                                        wt = wt)
    M_hat <- .mcglm_compute_Mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt,
                                        jacobian = jacobian,
                                        mu_dot_fun = fam$mu.eta)
    -(I_hat + M_hat)
  }

  sol <- nleqslv::nleqslv(psi_init, phi_mean, jac = phi_jac,
                           control = list(maxit = 500, ftol = 1e-12))
  # no warning here: mcglm() reports a failure with a range test
  list(coefficients = sol$x, converged = sol$termcd <= 2,
       termcd = sol$termcd, iterations = sol$iter,
       rows = function(psi)
         xi_hat * (y - fam$linkinv(drop(xi_hat %*% psi))) -
           .mcglm_compute_m_multi(psi, x, K, fam$linkinv, Pi, pi_z))
}
