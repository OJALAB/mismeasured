# ---------------------------------------------------------------------------
# Sandwich variance estimators for mcglm methods
# ---------------------------------------------------------------------------

#' Sandwich variance for the naive estimator
#' @keywords internal
.mcglm_vcov_naive <- function(psi, y, xi_hat, family, wt = NULL) {
  fam    <- .normalize_family(family)
  n      <- length(y)
  N      <- if (is.null(wt)) n else sum(wt)
  eta    <- as.numeric(xi_hat %*% psi)
  mu_val <- fam$linkinv(eta)
  w      <- fam$mu.eta(eta)
  eps    <- y - mu_val

  if (is.null(wt)) {
    A <- crossprod(xi_hat * w, xi_hat) / N
    C <- crossprod(xi_hat * eps, xi_hat * eps) / N
  } else {
    A <- crossprod(xi_hat * (wt * w), xi_hat) / N
    C <- crossprod(xi_hat * (wt * eps), xi_hat * eps) / N
  }
  A_inv <- solve(A)
  A_inv %*% C %*% A_inv / N
}

#' Stacked sandwich variance for BCA/BCM with known probabilities
#'
#' Both corrections are functions of the naive estimate \eqn{\hat\psi}, so
#' they are written as estimating equations in \eqn{(\psi_n, \psi)} and
#' stacked with the naive score \eqn{S_i(\psi_n)}:
#' \itemize{
#'   \item BCA: \eqn{\dot\mu_i\hat\xi_i\hat\xi_i^\top(\psi - \psi_n) +
#'     m_i(\psi_n)} (iterated: \eqn{m_i(\psi)});
#'   \item BCM: \eqn{(\dot\mu_i\hat\xi_i\hat\xi_i^\top + M_i)(\psi - \psi_n) -
#'     \{S_i(\psi_n) - m_i(\psi_n)\}} with \eqn{M_i = \partial m_i /
#'     \partial\psi^\top} at \eqn{\psi_n}.
#' }
#' The M-estimation sandwich of the stacked system carries every
#' first-order term at fixed misclassification probabilities: the
#' sampling variability of the naive score, of the estimated drift and of
#' the estimated information, and the dependence of the information (and
#' of \eqn{M}) on \eqn{\hat\psi}, which is absent only for the identity
#' link. Frequency weights multiply the rows.
#'
#' @param type \code{"bca"} or \code{"bcm"} (one-step BCM or BCA; iterated
#'   BCA with \code{iterate = TRUE}).
#' @param psi_naive,psi_bc Naive and bias-corrected estimates.
#' @param drift_rows \code{function(b)}: the n x p rows \eqn{m_i(b)}.
#' @param M_avg \code{function(b)}: the p x p weighted average of
#'   \eqn{\partial m_i / \partial\psi^\top} at \code{b}, or \code{NULL} to
#'   take its product with \eqn{\psi - \psi_n} as a central difference of
#'   the average drift (\code{jacobian = "numerical"}).
#' @return The p x p covariance of \code{psi_bc}.
#' @keywords internal
.mcglm_vcov_bc_stacked <- function(type, psi_naive, psi_bc, y, xi_hat, fam,
                                   drift_rows, M_avg, wt = NULL,
                                   iterate = FALSE) {
  n <- length(y)
  p <- length(psi_bc)
  w <- if (is.null(wt)) rep(1, n) else wt
  N <- sum(w)
  avg <- function(R) colSums(w * R) / N
  score_rows <- function(b) xi_hat * (y - fam$linkinv(drop(xi_hat %*% b)))
  info_avg <- function(b)
    crossprod(xi_hat * (w * fam$mu.eta(drop(xi_hat %*% b))), xi_hat) / N
  at_bc <- type == "bca" && iterate
  # average of M_i d: analytic, or a central difference along d (a wide
  # step, since this is differentiated once more below)
  Md_avg <- if (!is.null(M_avg)) function(bn, d) drop(M_avg(bn) %*% d) else
    function(bn, d) {
      e <- 1e-4
      (avg(drift_rows(bn + e * d)) - avg(drift_rows(bn - e * d))) / (2 * e)
    }

  total <- function(theta) {
    bn <- theta[seq_len(p)]
    b  <- theta[p + seq_len(p)]
    d  <- b - bn
    h <- if (type == "bca") {
      drop(info_avg(bn) %*% d) + avg(drift_rows(if (at_bc) b else bn))
    } else {
      drop(info_avg(bn) %*% d) + Md_avg(bn, d) - avg(score_rows(bn)) +
        avg(drift_rows(bn))
    }
    c(avg(score_rows(bn)), h)
  }
  A <- .mc_num_jacobian(total, c(psi_naive, psi_bc))

  d <- psi_bc - psi_naive
  h_rows <- xi_hat * (fam$mu.eta(drop(xi_hat %*% psi_naive)) *
                        drop(xi_hat %*% d))
  if (type == "bca") {
    h_rows <- h_rows + drift_rows(if (at_bc) psi_bc else psi_naive)
  } else {
    # M_i d: central difference of the per-row drift along d
    e <- 1e-6
    Md <- (drift_rows(psi_naive + e * d) - drift_rows(psi_naive - e * d)) /
      (2 * e)
    h_rows <- h_rows + Md - (score_rows(psi_naive) - drift_rows(psi_naive))
  }
  G <- cbind(score_rows(psi_naive), h_rows)
  B <- crossprod(G * w, G) / N
  A_inv <- solve(A)
  V <- A_inv %*% B %*% t(A_inv) / N
  V <- V[p + seq_len(p), p + seq_len(p), drop = FALSE]
  (V + t(V)) / 2
}

#' Sandwich variance for BCA/BCM estimators (binary)
#'
#' \code{corrected = TRUE}: the variance at fixed misclassification
#' probabilities (\code{.mcglm_vcov_bc_stacked}; for iterated BCM, which
#' solves the corrected-score equation, the CS sandwich).
#' \code{corrected = FALSE}: the drifting-regime variance of Battaglia et
#' al. (2025), the naive sandwich \eqn{A^{-1} C A^{-1}} at the naive
#' estimate.
#' @keywords internal
.mcglm_vcov_bc_bin <- function(psi_bc, y, xi_hat, x, family,
                               p01 = NULL, p10 = NULL, pi_z = NULL,
                               c1 = NULL, c2 = NULL,
                               psi_naive = NULL,
                               type = c("bca", "bcm"), corrected = FALSE,
                               wt = NULL, iterate = FALSE) {
  if (is.null(psi_naive)) psi_naive <- psi_bc
  if (!corrected)
    return(.mcglm_vcov_naive(psi_naive, y, xi_hat, family, wt = wt))

  type   <- match.arg(type)
  fam    <- .normalize_family(family)
  c1_loc <- if (!is.null(c1)) c1 else p01 * (1 - pi_z)
  c2_loc <- if (!is.null(c2)) c2 else p01 * (1 - pi_z) - p10 * pi_z
  if (is.null(c1_loc) || is.null(c2_loc) ||
      length(c1_loc) == 0L || length(c2_loc) == 0L)
    stop("Corrected variance for 'bca'/'bcm' requires either ",
         "(p01, p10, pi_z) or (c1, c2).")
  if (type == "bcm" && iterate)
    return(.mcglm_vcov_cs_bin(psi_bc, y, xi_hat, x, family, p01, p10, pi_z,
                              c1 = c1_loc, c2 = c2_loc, wt = wt))
  .mcglm_vcov_bc_stacked(
    type, psi_naive, psi_bc, y, xi_hat, fam,
    drift_rows = function(b)
      .mcglm_compute_m_bin(b, x, fam$linkinv, c1_loc, c2_loc),
    M_avg = function(b)
      .mcglm_compute_Mhat_bin(b, x, fam$linkinv, fam$mu.eta, c1_loc, c2_loc,
                              wt = wt),
    wt = wt, iterate = iterate)
}

#' Sandwich variance for corrected-score estimator (binary)
#' @keywords internal
.mcglm_vcov_cs_bin <- function(psi, y, xi_hat, x, family, p01, p10, pi_z,
                               c1 = NULL, c2 = NULL,
                               wt = NULL) {
  fam    <- .normalize_family(family)
  n      <- length(y)
  N      <- if (is.null(wt)) n else sum(wt)

  eta_tilde <- as.numeric(xi_hat %*% psi)
  resid     <- y - fam$linkinv(eta_tilde)
  c1_loc <- if (!is.null(c1)) c1 else p01 * (1 - pi_z)
  c2_loc <- if (!is.null(c2)) c2 else p01 * (1 - pi_z) - p10 * pi_z
  if (is.null(c1_loc) || is.null(c2_loc) ||
      length(c1_loc) == 0L || length(c2_loc) == 0L)
    stop("Variance for 'cs' requires either (p01, p10, pi_z) or (c1, c2).")
  m_mat     <- .mcglm_compute_m_bin(psi, x, fam$linkinv, c1_loc, c2_loc)

  phi_mat <- xi_hat * resid - m_mat

  if (is.null(wt)) {
    S <- crossprod(phi_mat) / N
  } else {
    S <- crossprod(phi_mat * wt, phi_mat) / N
  }


  I_hat <- .mcglm_compute_Ihat(psi, xi_hat, fam$mu.eta, wt = wt)
  M_hat <- .mcglm_compute_Mhat_bin(psi, x, fam$linkinv, fam$mu.eta, c1_loc, c2_loc,
                                    wt = wt)
  J     <- -(I_hat + M_hat)
  J_inv <- solve(J)

  J_inv %*% S %*% t(J_inv) / N
}


# ---- Multicategory variance estimators ----

#' Sandwich variance for naive estimator (multicategory)
#' @keywords internal
.mcglm_vcov_naive_multi <- function(psi, y, xi_hat, z_hat, x, K, family,
                                    wt = NULL) {
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)
  s   <- K - 1
  r   <- ncol(x)

  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[(s + 1):(s + r)]
  eta_base  <- as.numeric(x %*% alpha)
  eta_tilde <- eta_base + gamma[z_hat + 1]

  w   <- fam$mu.eta(eta_tilde)
  eps <- y - fam$linkinv(eta_tilde)

  if (is.null(wt)) {
    A <- crossprod(xi_hat * w, xi_hat) / N
    C <- crossprod(xi_hat * eps, xi_hat * eps) / N
  } else {
    A <- crossprod(xi_hat * (wt * w), xi_hat) / N
    C <- crossprod(xi_hat * (wt * eps), xi_hat * eps) / N
  }
  A_inv <- solve(A)
  A_inv %*% C %*% A_inv / N
}

#' Sandwich variance for BCA/BCM estimators (multicategory)
#'
#' See \code{.mcglm_vcov_bc_bin}; \code{Pi} and \code{pi_z} may be given
#' per row.
#' @keywords internal
.mcglm_vcov_bc_multi <- function(psi_bc, y, xi_hat, z_hat, x, K, family,
                                 Pi = NULL, pi_z = NULL,
                                 psi_naive = NULL,
                                 type = c("bca", "bcm"), corrected = FALSE,
                                 wt = NULL,
                                 jacobian = c("analytical", "numerical"),
                                 iterate = FALSE) {
  jacobian <- match.arg(jacobian)
  if (is.null(psi_naive)) psi_naive <- psi_bc
  if (!corrected)
    return(.mcglm_vcov_naive_multi(psi_naive, y, xi_hat, z_hat, x, K, family,
                                    wt = wt))

  type <- match.arg(type)
  fam  <- .normalize_family(family)
  if (type == "bcm" && iterate)
    return(.mcglm_vcov_cs_multi(psi_bc, y, xi_hat, z_hat, x, K, family, Pi,
                                pi_z, wt = wt, jacobian = jacobian))
  .mcglm_vcov_bc_stacked(
    type, psi_naive, psi_bc, y, xi_hat, fam,
    drift_rows = function(b)
      .mcglm_compute_m_multi(b, x, K, fam$linkinv, Pi, pi_z),
    M_avg = if (jacobian == "analytical") function(b)
      .mcglm_compute_Mhat_multi(b, x, K, fam$linkinv, Pi, pi_z, wt = wt,
                                jacobian = "analytical",
                                mu_dot_fun = fam$mu.eta),
    wt = wt, iterate = iterate)
}

#' Sandwich variance for corrected-score estimator (multicategory)
#' @keywords internal
.mcglm_vcov_cs_multi <- function(psi, y, xi_hat, z_hat, x, K, family, Pi, pi_z,
                                 wt = NULL,
                                 jacobian = c("analytical", "numerical")) {
  jacobian <- match.arg(jacobian)
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)
  s   <- K - 1
  r   <- ncol(x)

  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[(s + 1):(s + r)]
  eta_base  <- as.numeric(x %*% alpha)
  eta_tilde <- eta_base + gamma[z_hat + 1]

  resid <- y - fam$linkinv(eta_tilde)
  m_mat <- .mcglm_compute_m_multi(psi, x, K, fam$linkinv, Pi, pi_z)

  phi_mat <- xi_hat * resid - m_mat
  if (is.null(wt)) {
    S <- crossprod(phi_mat) / N
  } else {
    S <- crossprod(phi_mat * wt, phi_mat) / N
  }

  I_hat <- .mcglm_compute_Ihat_multi(psi, xi_hat, z_hat, K, fam$mu.eta,
                                      wt = wt)
  M_hat <- .mcglm_compute_Mhat_multi(psi, x, K, fam$linkinv, Pi, pi_z, wt = wt,
                                      jacobian = jacobian,
                                      mu_dot_fun = fam$mu.eta)
  J     <- -(I_hat + M_hat)
  J_inv <- solve(J)

  J_inv %*% S %*% t(J_inv) / N
}
