# ---------------------------------------------------------------------------
# Propagating estimated misclassification probabilities into the variance of
# the plug-in estimators: "cs", "bca", "bcm" and "onestep" (fix_omega).
#
# These estimators take the probabilities as plug-ins; their point
# estimates do not change when the probabilities come from a validation
# sample (no true-category rows). Their covariance adds the estimation
# uncertainty of the probabilities through the stacked estimating
# functions of estimate_mc() -- column-conditional Pi and the prevalence --
# so any validation design (weights, strata, Hajek/HT, prevalence = "em")
# is covered:
#   cs, onestep: Z-estimators, stacked with eta at the fitted psi;
#   bca, bcm:    written as estimating equations in (psi_naive, psi, eta)
#                and stacked with the naive score and eta, so that the
#                averages they use (information, drift, score) contribute.
# ---------------------------------------------------------------------------

#' Check supplied probabilities against a validation-sample estimate
#'
#' Plug-in methods accept probabilities together with a validation sample
#' only when they equal the sample's estimates (the variance assumes so).
#' @keywords internal
.mc_check_supplied <- function(est, K, Pi = NULL, pi_z = NULL, p01 = NULL,
                               p10 = NULL, c1 = NULL, c2 = NULL) {
  P <- unname(est$Pi)
  pr <- unname(est$pi)
  ok <- function(a, b) is.null(a) ||
    (length(a) == length(b) && max(abs(as.numeric(a) - b)) <= 1e-8)
  good <- ok(Pi, P) &&
    ok(pi_z, if (K == 2L && length(pi_z) == 1L) pr[2L] else pr) &&
    ok(p01, if (K == 2L) P[2L, 1L] else NA) &&
    ok(p10, if (K == 2L) P[1L, 2L] else NA) &&
    ok(c1, if (K == 2L) P[2L, 1L] * pr[1L] else NA) &&
    ok(c2, if (K == 2L) P[2L, 1L] * pr[1L] - P[1L, 2L] * pr[2L] else NA)
  if (!good)
    stop("Supplied misclassification probabilities differ from the ",
         "empirical estimates of the validation sample; omit them to use ",
         "the estimates.", call. = FALSE)
  invisible(TRUE)
}

#' Estimating-function rows of "cs"
#'
#' @return \code{function(b, par)}: the n x p rows
#'   \eqn{\hat\xi_i\{Y_i - \mu(b^\top\hat\xi_i)\} - m_i(b)} with the drift of
#'   \code{.mcglm_drift_par} at the probabilities \code{par}.
#' @keywords internal
.mcglm_cs_rows <- function(y, xi_hat, x, K, fam) {
  function(b, par)
    xi_hat * (y - fam$linkinv(drop(xi_hat %*% b))) -
      .mcglm_drift_par(b, x, K, fam$linkinv, par)
}

#' Stacked covariance of "cs" with estimated probabilities
#'
#' The drift-corrected score
#' \eqn{\hat\xi_i\{Y_i - \mu(\psi^\top\hat\xi_i)\} - m_i(\psi; \Pi, \pi)}
#' (the multicategory drift, which reduces to the \eqn{c_1, c_2} form for
#' \eqn{K = 2}; per-row \eqn{c_{1i}, c_{2i}} with a prevalence or
#' misclassification model, see \code{.mcglm_drift_par}) is stacked with
#' the estimating functions of the estimate object at the fitted
#' \eqn{\hat\psi}.
#' @keywords internal
.mcglm_cs_validated_vcov <- function(psi, y, xi_hat, z_hat, x, K, family,
                                     est, wt = NULL,
                                     control = control_mc()) {
  fam <- .normalize_family(family)
  U_fun <- .mcglm_cs_rows(y, xi_hat, x, K, fam)
  J_fun <- function(b, par, w)
    .mc_num_jacobian(function(bb) colSums(w * U_fun(bb, par)), b)
  .mcglm_fit_validated(psi, est, y, x, z_hat, K, fam, U_fun, J_fun,
                       wt = wt, control = control, label = "CS",
                       psi_fixed = psi, beta_equation = "none")$vcov
}

#' Stacked covariance of "bca" / "bcm" with estimated probabilities
#'
#' Both are written as estimating equations in \eqn{(\psi_n, \psi, \eta)},
#' with \eqn{\psi_n} the naive estimate (naive score rows
#' \eqn{S_i(\psi_n)}), so that the sampling variability of every average
#' they use (information, drift, score) enters the sandwich:
#' \itemize{
#'   \item BCA: \eqn{\dot\mu_i \hat\xi_i\hat\xi_i^\top(\psi - \psi_n) +
#'     m_i(\psi_n)} (iterated: \eqn{m_i(\psi)});
#'   \item BCM: \eqn{(\dot\mu_i \hat\xi_i\hat\xi_i^\top + M_i)(\psi - \psi_n)
#'     - \{S_i(\psi_n) - m_i(\psi_n)\}}, with \eqn{M_i = \partial m_i /
#'     \partial\psi^\top} at \eqn{\psi_n} (iterated: the corrected score
#'     \eqn{S_i(\psi) - m_i(\psi)});
#' }
#' each summing to zero at the fitted values. They are stacked with the
#' estimating functions of the estimate object.
#'
#' @param type \code{"bca"} or \code{"bcm"}.
#' @keywords internal
.mcglm_bc_validated_vcov <- function(type, psi_naive, psi, y, xi_hat, z_hat,
                                     x, K, family, est, wt = NULL,
                                     iterate = FALSE) {
  fam <- .normalize_family(family)
  vb <- est$validation
  n <- length(y)
  p <- length(psi)
  q <- length(est$eta)
  w <- if (is.null(wt)) rep(1, n) else wt

  drift <- function(b, par) .mcglm_drift_par(b, x, K, fam$linkinv, par)
  score <- function(b) xi_hat * (y - fam$linkinv(drop(xi_hat %*% b)))
  info_times <- function(b, d)
    xi_hat * (fam$mu.eta(drop(xi_hat %*% b)) * drop(xi_hat %*% d))
  rows <- function(theta) {
    bn <- theta[seq_len(p)]
    b  <- theta[p + seq_len(p)]
    par <- .mc_with_rows(est$map(theta[2L * p + seq_len(q)]), z_hat, est)
    d <- b - bn
    h <- if (type == "bca") {
      info_times(bn, d) + drift(if (iterate) b else bn, par)
    } else if (iterate) {
      score(b) - drift(b, par)
    } else {
      # M_i d by a central difference of the per-row drift along d
      e <- 1e-6
      Md <- (drift(bn + e * d, par) - drift(bn - e * d, par)) / (2 * e)
      info_times(bn, d) + Md - (score(bn) - drift(bn, par))
    }
    cbind(score(bn), h)
  }
  r <- est$rows(est$eta)
  total <- function(theta)
    c(colSums(w * rows(theta)), est$score(theta[2L * p + seq_len(q)]))
  theta <- c(psi_naive, psi, unname(est$eta))
  A <- .mc_num_jacobian(total, theta)
  G_m <- cbind(rows(theta), if (is.null(r$m)) matrix(0, n, q) else r$m)
  G_v <- cbind(matrix(0, vb$n, 2L * p), r$v)
  V <- .mc_sandwich_or_na(
    A, .mc_add_prior_meat(.mc_meat(G_m, G_v, vb, w, n, phase2 = TRUE), est,
                          2L * p),
    toupper(type))
  V[p + seq_len(p), p + seq_len(p), drop = FALSE]
}

#' Stacked covariance of "onestep" (fix_omega = TRUE) with estimated
#' probabilities
#'
#' The one-step estimate maximises the mixture likelihood with weights
#' \eqn{\Pi_{\hat z \ell}\pi_\ell} plugged in; its score is the
#' posterior-weighted score of \code{.mcglm_ec_parts}, stacked with the
#' estimate object at the fitted \eqn{\hat\psi} (and \eqn{\hat\sigma} for
#' gaussian, re-solved from its score equation).
#' @keywords internal
.mcglm_onestep_validated_vcov <- function(psi, y, xi_hat, z_hat, x, K,
                                          family, est, wt = NULL,
                                          control = control_mc()) {
  model <- .mcglm_ec_model(y, x, K, family)
  w <- if (is.null(wt)) rep(1, length(y)) else wt
  par0 <- .mc_with_rows(est$map(est$eta), z_hat, est)
  theta <- psi
  if (model$has_sigma) {
    tau_score <- function(tau)
      sum(w * .mcglm_ec_parts(c(psi, tau), model, prior = par0$Wi)$U[, model$p + 1L])
    res <- drop(y - xi_hat %*% psi)
    t0 <- 0.5 * log(sum(w * res^2) / sum(w))
    theta <- c(psi, stats::uniroot(tau_score, c(t0 - 3, t0 + 3),
                                   extendInt = "yes", tol = 1e-12)$root)
  }
  U_fun <- function(th, par) .mcglm_ec_parts(th, model, prior = par$Wi)$U
  J_fun <- function(th, par, ww)
    .mcglm_ec_parts(th, model, prior = par$Wi, w = ww, jac = TRUE)$J
  V <- .mcglm_fit_validated(theta, est, y, x, z_hat, K, model$family, U_fun,
                            J_fun, wt = wt, control = control,
                            label = "onestep", psi_fixed = theta,
                            beta_equation = "none")$vcov
  V[seq_len(model$p), seq_len(model$p), drop = FALSE]
}

# ---------------------------------------------------------------------------
# Known Pi without pi_z: the prevalence estimated from the main-study
# proxies (.mcglm_estimate_pi_z) enters the estimating functions of the
# methods that use it, and its sampling variance enters their sandwich.
# ---------------------------------------------------------------------------

#' Influence rows of the prevalence estimated from the proxies
#'
#' With a known misclassification matrix and no \code{pi_z},
#' \code{mcglm()} estimates the prevalence by EM from the main-study proxy
#' shares \eqn{\hat p}. Inside the simplex the EM solution is
#' \eqn{\hat\pi = \Pi^{-1}\hat p}, so that
#' \eqn{\hat\pi - \pi \approx N^{-1}\sum_i w_i h_i} with
#' \eqn{h_i = \Pi^{-1}(e_{\hat Z_i} - \hat p)}.
#' @param z_hat Proxy coded 0, ..., K-1.
#' @param Pi Known K x K misclassification matrix (columns: true class).
#' @param w Frequency weights.
#' @return n x K matrix of the rows \eqn{h_i}, or \code{NULL} when
#'   \eqn{\Pi^{-1}\hat p} is not inside the simplex: the estimate is then
#'   on its boundary and is treated as known.
#' @keywords internal
.mcglm_pi_em_if <- function(z_hat, Pi, w) {
  K <- nrow(Pi)
  E <- outer(z_hat, 0:(K - 1L), "==") * 1
  p <- colSums(w * E) / sum(w)
  Pi_inv <- tryCatch(solve(Pi), error = function(e) NULL)
  if (is.null(Pi_inv) || !all(drop(Pi_inv %*% p) > 0)) return(NULL)
  sweep(E, 2L, p) %*% t(Pi_inv)
}

#' Estimating-function rows as a function of the prevalence
#'
#' The rows that \code{mcglm()} solves with known probabilities, written as
#' \code{function(theta, pi)} of the coefficients and the prevalence
#' K-vector: \code{"sub"} (through the predictive matrix), \code{"cs"}
#' (through the drift) and the induced-likelihood scores of \code{"ec"},
#' \code{"il"} and \code{"onestep"} with fixed mixture weights, whose
#' \code{theta} includes \eqn{\log\sigma} for the gaussian family.
#' @return The function, or \code{NULL} for a method that does not use
#'   the prevalence.
#' @keywords internal
.mcglm_pi_em_rows <- function(method, y, xi_hat, z_hat, x, K, family, Pi,
                              p01 = NULL, p10 = NULL) {
  fam <- .normalize_family(family)
  pz <- function(pi) if (K == 2L) pi[2L] else pi
  Wi <- function(pi)
    .mcglm_known_Wi(z_hat, K, Pi = Pi, p01 = p01, p10 = p10, pi_z = pz(pi))
  score <- function(th) xi_hat * (y - fam$linkinv(drop(xi_hat %*% th)))
  switch(method,
    sub = function(th, pi)
      .mcglm_sub_parts(th, y, xi_hat, x, K, fam, Wi(pi))$U,
    cs = if (K == 2L) {
      a <- Pi[2L, 1L]
      b <- Pi[1L, 2L]
      function(th, pi) {
        c1 <- a * (1 - pi[2L])
        score(th) - .mcglm_compute_m_bin(th, x, fam$linkinv, c1,
                                         c1 - b * pi[2L])
      }
    } else {
      function(th, pi)
        score(th) - .mcglm_compute_m_multi(th, x, K, fam$linkinv, Pi, pi)
    },
    ec = , il = , onestep = {
      model <- .mcglm_ec_model(y, x, K, family)
      function(th, pi) .mcglm_ec_parts(th, model, prior = Wi(pi))$U
    },
    NULL)
}

#' Variance added by a prevalence estimated from the proxies
#'
#' The rows \eqn{U_i(\theta; \pi)} of a Z-estimator gain the first-order
#' effect of \eqn{\hat\pi}: \eqn{G_i = U_i + D h_i}, with
#' \eqn{D = \partial \bar U / \partial \pi^\top} (numerical) and \eqn{h_i}
#' from \code{.mcglm_pi_em_if}. The covariance gains
#' \eqn{J^{-1}(S_G - S_U)J^{-\top}/N}, \eqn{S_G - S_U = N^{-1}\sum_i w_i
#' (D h_i h_i^\top D^\top + D h_i U_i^\top + U_i h_i^\top D^\top)}, which
#' leaves the rest of the covariance as the method computes it (a
#' sandwich, or the inverse Hessian of \code{"onestep"}).
#' @param theta Estimate at which the rows vanish on average.
#' @param rows \code{function(theta, pi)} from \code{.mcglm_pi_em_rows}.
#' @param pi Estimated prevalence (K-vector).
#' @param h Influence rows from \code{.mcglm_pi_em_if}.
#' @param w Frequency weights.
#' @return List with \code{V} (the added covariance of \code{theta}) and
#'   \code{Dh} (the n x q rows \eqn{D h_i}).
#' @keywords internal
.mcglm_pi_em_extra <- function(theta, rows, pi, h, w) {
  N <- sum(w)
  mean_rows <- function(th, p) colSums(w * rows(th, p)) / N
  J <- .mc_num_jacobian(function(th) mean_rows(th, pi), theta)
  D <- .mc_num_jacobian(function(p) mean_rows(theta, p), pi)
  U <- rows(theta, pi)
  Dh <- h %*% t(D)
  S <- (crossprod(Dh * w, Dh) + crossprod(Dh * w, U) +
          crossprod(U * w, Dh)) / N
  J_inv <- solve(J)
  list(V = J_inv %*% S %*% t(J_inv) / N, Dh = Dh)
}

#' Rows D h_i of a fitted method whose prevalence came from the proxies
#'
#' For \code{estfun()}: \code{NULL} unless the fit estimated the
#' prevalence from the proxies with a known \eqn{\Pi} (inside the
#' simplex) and the method uses it.
#' @param x An \code{mcglm} object.
#' @param theta The method's coefficients (with \eqn{\log\sigma} for the
#'   induced likelihood of the gaussian family).
#' @keywords internal
.mcglm_pi_em_rows_fit <- function(x, method, theta) {
  mc <- x$misclass
  if (!isTRUE(mc$pi_em) || is.null(mc$Pi)) return(NULL)
  w <- if (is.null(x$weights)) rep(1, x$n) else x$weights
  h <- .mcglm_pi_em_if(x$z_hat, mc$Pi, w)
  rows <- .mcglm_pi_em_rows(method, x$y, x$xi_hat, x$z_hat, x$x, x$K,
                            x$family, mc$Pi, mc$p01, mc$p10)
  if (is.null(h) || is.null(rows)) return(NULL)
  pi <- if (x$K == 2L) c(1 - mc$pi_z, mc$pi_z) else mc$pi_z
  .mcglm_pi_em_extra(theta, rows, pi, h, w)$Dh
}
