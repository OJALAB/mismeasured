# Akazawa-Kinukawa-Nakamura (1998) corrected-score construction for
# misclassified categorical covariates.
#
# Reference: Akazawa, K., Kinukawa, N. and Nakamura, T. (1998).
# A note on the corrected score function adjusting for misclassification.
# J. Japan Statist. Soc., 28(1), 115-123.
#
# Setup matches the package's mcglm() conventions:
#   - Latent Z in {0, ..., K-1}, surrogate Z_hat in {0, ..., K-1}.
#   - Pi: K x K column-stochastic, Pi[j+1, l+1] = P(Z_hat = j | Z = l).
#   - psi = (gamma_1, ..., gamma_{K-1}, alpha_1, ..., alpha_r), gamma_0 := 0.
#   - x: n x r precisely-observed covariates (typically including intercept).
#
# AKN98 builds a (K-1)-vector unbiased surrogate x_akn such that
# E[x_akn | Z = l] = e_l for l = 1, ..., K-1 and = 0 for l = 0. It then
# replaces the dummy-encoded latent in the GLM log-likelihood by x_akn,
# using the identity f*(x_akn) = sum_{l=0}^{K-1} f(e_l) * x_akn_l with
# x_akn_0 := 1 - sum(x_akn). Differentiating gives an unbiased score.
#
# Unlike the package's drift-corrected "cs", the AKN construction does
# NOT require the latent prevalence vector pi_z -- only Pi is needed.

#' Build inverse Q matrix and baseline probability vector
#'
#' Q = [p_1 - p_0, ..., p_(K-1) - p_0] is (K-1) x (K-1) where
#' p_l = (Pi[2, l+1], ..., Pi[K, l+1])^T = E[u | Z = l] and u is the
#' (K-1)-dim dummy encoding of Z_hat with baseline 0.
#'
#' @keywords internal
.akn_build_Q <- function(Pi, K) {
  Pi <- as.matrix(Pi)
  if (nrow(Pi) != K || ncol(Pi) != K)
    stop(".akn_build_Q: Pi must be K x K (got ",
         nrow(Pi), " x ", ncol(Pi), ").")
  P_mat <- Pi[-1, , drop = FALSE]               # (K-1) x K
  p0    <- P_mat[, 1]                            # length K-1
  Q     <- P_mat[, -1, drop = FALSE] - p0        # (K-1) x (K-1)
  Q_inv <- tryCatch(solve(Q),
                    error = function(e)
                      stop("cs_akn: Q matrix [p_1 - p_0, ..., p_{K-1} - p_0] ",
                           "is singular; AKN98 surrogate is not identified."))
  list(Q_inv = Q_inv, p0 = p0)
}

#' Guard against an ill-conditioned AKN transform
#'
#' The corrected score inverts \eqn{Q = [p_1 - p_0, \dots, p_{K-1} - p_0]};
#' when it is close to singular the estimates are unstable. Flags
#' \eqn{|1 - p_{01} - p_{10}|} below \code{control$sigma_min} for
#' \eqn{K = 2} and the condition number of \eqn{Q} above
#' \code{control$kappa_max} for \eqn{K > 2}, then warns or errors as set by
#' \code{control$on_ill}.
#' @keywords internal
.akn_check_Q <- function(Pi, K, control = control_mc()) {
  Pi <- as.matrix(Pi)
  if (K == 2L) {
    v <- abs(1 - Pi[2L, 1L] - Pi[1L, 2L])
    if (v >= control$sigma_min) return(invisible(TRUE))
    msg <- sprintf("|1 - p01 - p10| = %.3g is below %g", v, control$sigma_min)
  } else {
    Q <- Pi[-1L, -1L, drop = FALSE] - Pi[-1L, 1L]
    v <- tryCatch(kappa(Q, exact = TRUE), error = function(e) Inf)
    if (is.finite(v) && v <= control$kappa_max) return(invisible(TRUE))
    msg <- sprintf("the condition number of Q is %.3g, above %g", v,
                   control$kappa_max)
  }
  .akn_flag(msg, control)
}

#' Guard against near-singular AKN transforms with binary rates (K = 2)
#'
#' The surrogate divides by \eqn{1 - p_{01}(x_i) - p_{10}(x_i)}. When its
#' smallest absolute value is below \code{control$sigma_min}, constant
#' rates are flagged per \code{control$on_ill}; rates that vary by row
#' (supplied per observation or estimated with \code{misclass_formula})
#' stop the fit unless \code{on_ill = "none"}: a few rows near zero
#' dominate the corrected score and its variance.
#' @param source \code{"supplied"} or \code{"estimated"} rates, for the
#'   message.
#' @keywords internal
.akn_check_rates <- function(p01, p10, control = control_mc(),
                             source = c("supplied", "estimated")) {
  source <- match.arg(source)
  den <- abs(1 - p01 - p10)
  v <- min(den)
  if (v >= control$sigma_min) return(invisible(TRUE))
  if (length(unique(den)) == 1L)
    return(.akn_flag(sprintf("|1 - p01 - p10| = %.3g is below %g", v,
                             control$sigma_min), control))
  if (control$on_ill == "none") return(invisible(FALSE))
  stop(sprintf(paste0(
    "cs_akn: |1 - p01(x) - p10(x)| is %.3g at its smallest and below ",
    "control_mc(sigma_min = %g) in %d of %d rows. The corrected score ",
    "divides by it, so its estimates and standard errors are unreliable. ",
    "Use method = 'sub', 'ec' or 'cs'%s, or control_mc(on_ill = \"none\") ",
    "to fit anyway."), v, control$sigma_min, sum(den < control$sigma_min),
    length(den), if (source == "estimated") ", or a simpler misclass_formula"
    else ""), call. = FALSE)
}

#' Guard against near-singular per-row AKN transforms (K > 2)
#'
#' With a misclassification model each row has its own
#' \eqn{Q_i = [p_{1}(x_i) - p_{0}(x_i), \dots]}. A smallest singular value
#' below \code{control$sigma_min} (for K = 2 this is
#' \eqn{|1 - p_{01}(x_i) - p_{10}(x_i)|}) or a condition number above
#' \code{control$kappa_max} in any row stops the fit unless
#' \code{on_ill = "none"}, as for \code{.akn_check_rates}.
#' @param Pi_i n x K x K array of per-row misclassification matrices.
#' @keywords internal
.akn_check_Q_rows <- function(Pi_i, K, control = control_mc()) {
  sv <- vapply(seq_len(dim(Pi_i)[1L]), function(i) {
    d <- svd(.akn_Q_row(Pi_i, i))$d
    c(d[length(d)], if (d[length(d)] <= 0) Inf else d[1L] / d[length(d)])
  }, numeric(2))
  bad <- sv[1L, ] < control$sigma_min | sv[2L, ] > control$kappa_max
  if (!any(bad) || control$on_ill == "none") return(invisible(TRUE))
  stop(sprintf(paste0(
    "cs_akn: Q(x) is near singular in %d of %d rows (smallest singular ",
    "value %.3g, control_mc(sigma_min = %g); largest condition number ",
    "%.3g, control_mc(kappa_max = %g)). The corrected score inverts it, ",
    "so its estimates and standard errors are unreliable. Use method = ",
    "'sub', 'ec' or 'cs', or a simpler misclass_formula, or ",
    "control_mc(on_ill = \"none\") to fit anyway."), sum(bad), length(bad),
    min(sv[1L, ]), control$sigma_min, max(sv[2L, ]), control$kappa_max),
    call. = FALSE)
}

#' Q of one row of a per-row misclassification array
#' @keywords internal
.akn_Q_row <- function(Pi_i, i) {
  P <- matrix(Pi_i[i, -1L, , drop = FALSE], dim(Pi_i)[2L] - 1L)
  P[, -1L, drop = FALSE] - P[, 1L]
}

#' AKN98 surrogate with per-row misclassification matrices (K > 2)
#'
#' Row \eqn{i}: \eqn{Q_i^{-1}(u_i - p_{0i})}, with \eqn{u_i} the dummy
#' coding of \eqn{\hat z_i} and \eqn{p_{0i}} the proxy distribution of
#' true class 0 at \eqn{x_i}.
#' @keywords internal
.akn_surrogate_rows <- function(z_hat, Pi_i, K) {
  s <- K - 1L
  P0 <- matrix(Pi_i[, -1L, 1L], ncol = s)
  u <- outer(z_hat, seq_len(s), "==") * 1
  t(vapply(seq_along(z_hat), function(i)
    solve(.akn_Q_row(Pi_i, i), u[i, ] - P0[i, ]), numeric(s)))
}

#' Warn or stop for an ill-conditioned AKN transform, per control$on_ill
#' @keywords internal
.akn_flag <- function(msg, control) {
  msg <- paste0("cs_akn: ", msg, "; the corrected score inverts Q and its ",
                "estimates are unstable (see control_mc()).")
  if (control$on_ill == "error") stop(msg, call. = FALSE)
  if (control$on_ill %in% c("warn", "regularize")) warning(msg, call. = FALSE)
  invisible(FALSE)
}

#' Build AKN98 unbiased surrogate
#'
#' @return n x (K-1) matrix x_akn with E[x_akn[i, ] | Z_i = l] = e_l for
#'   l = 1, ..., K-1 and = 0 for l = 0.
#' @keywords internal
.akn_unbiased_surrogate <- function(z_hat, Q_inv, p0, K) {
  n <- length(z_hat)
  s <- K - 1L
  u <- matrix(0, n, s)
  for (j in seq_len(s)) u[, j] <- as.numeric(z_hat == j)
  centered <- sweep(u, 2, p0, "-")
  centered %*% t(Q_inv)
}

#' Per-observation AKN98 corrected score
#'
#' @return n x p matrix where p = (K-1) + r.
#' @keywords internal
.akn_phi <- function(psi, y, x_akn, x, K, fam) {
  s <- K - 1L
  r <- ncol(x)
  n <- length(y)
  gamma <- psi[seq_len(s)]
  alpha <- psi[s + seq_len(r)]
  alpha_lin <- as.numeric(x %*% alpha)

  mu_mat <- matrix(0, n, s)
  for (i in seq_len(s)) mu_mat[, i] <- fam$linkinv(gamma[i] + alpha_lin)
  mu_0   <- fam$linkinv(alpha_lin)
  x_akn0 <- 1 - rowSums(x_akn)

  resid_gamma <- (y - mu_mat) * x_akn                     # n x (K-1)

  weighted_mu <- mu_0 * x_akn0 + rowSums(mu_mat * x_akn)  # length n
  resid_alpha <- y - weighted_mu
  alpha_score <- resid_alpha * x                          # n x r

  cbind(resid_gamma, alpha_score)
}

#' AKN98 corrected information
#'
#' Returned matrix is the *mean* per observation; the Jacobian of the
#' mean score colMeans(phi) wrt psi is -.akn_information() (negative
#' because the score is residual-based).
#'
#' @keywords internal
.akn_information <- function(psi, y, x_akn, x, K, fam, wt = NULL) {
  s <- K - 1L
  r <- ncol(x)
  n <- length(y)
  N <- if (is.null(wt)) n else sum(wt)
  gamma <- psi[seq_len(s)]
  alpha <- psi[s + seq_len(r)]
  alpha_lin <- as.numeric(x %*% alpha)

  mud_mat <- matrix(0, n, s)
  for (i in seq_len(s)) mud_mat[, i] <- fam$mu.eta(gamma[i] + alpha_lin)
  mud_0   <- fam$mu.eta(alpha_lin)
  x_akn0  <- 1 - rowSums(x_akn)

  p <- s + r
  I <- matrix(0, p, p)

  if (is.null(wt)) {
    diag_gg <- colSums(mud_mat * x_akn) / N
  } else {
    diag_gg <- colSums(mud_mat * x_akn * wt) / N
  }
  for (i in seq_len(s)) I[i, i] <- diag_gg[i]

  for (i in seq_len(s)) {
    if (is.null(wt)) {
      block <- crossprod(mud_mat[, i] * x_akn[, i], x) / N
    } else {
      block <- crossprod((mud_mat[, i] * x_akn[, i]) * wt, x) / N
    }
    I[i, s + seq_len(r)] <- as.numeric(block)
    I[s + seq_len(r), i] <- as.numeric(block)
  }

  W <- mud_0 * x_akn0 + rowSums(mud_mat * x_akn)
  if (is.null(wt)) {
    I[s + seq_len(r), s + seq_len(r)] <- crossprod(x, x * W) / N
  } else {
    I[s + seq_len(r), s + seq_len(r)] <- crossprod(x, x * W * wt) / N
  }

  I
}

#' Closed-form Gaussian AKN98 estimator
#' @keywords internal
.akn_fit_gaussian_closed <- function(y, x_akn, x, K, wt = NULL) {
  s <- K - 1L
  r <- ncol(x)
  if (is.null(wt)) {
    XaX <- crossprod(x, x_akn)
    XX  <- crossprod(x)
    Xay <- crossprod(x_akn, y)
    Xy  <- crossprod(x, y)
    diag_block <- colSums(x_akn)
  } else {
    XaX <- crossprod(x * wt, x_akn)
    XX  <- crossprod(x * wt, x)
    Xay <- crossprod(x_akn * wt, y)
    Xy  <- crossprod(x * wt, y)
    diag_block <- colSums(x_akn * wt)
  }

  A <- matrix(0, s + r, s + r)
  diag(A)[seq_len(s)] <- diag_block
  A[seq_len(s), s + seq_len(r)] <- t(XaX)
  A[s + seq_len(r), seq_len(s)] <- XaX
  A[s + seq_len(r), s + seq_len(r)] <- XX

  as.numeric(solve(A, c(Xay, Xy)))
}

#' Fit AKN98 corrected-score estimator
#'
#' Works for any K >= 2 and for Gaussian, Poisson, Binomial families.
#' Multinomial is unsupported (AKN98 does not cover multinomial responses).
#'
#' @keywords internal
.mcglm_fit_cs_akn <- function(psi_init, y, x_akn, x, K, family, wt = NULL) {
  fam <- .normalize_family(family)
  fam_str <- fam$family

  if (identical(fam_str, "gaussian"))
    return(list(coefficients = .akn_fit_gaussian_closed(y, x_akn, x, K,
                                                        wt = wt),
                converged = TRUE, termcd = 1L, iterations = 0L))

  score_mean <- function(psi) {
    Phi <- .akn_phi(psi, y, x_akn, x, K, fam)
    if (is.null(wt)) colMeans(Phi) else colSums(Phi * wt) / sum(wt)
  }
  score_jac <- function(psi) {
    -.akn_information(psi, y, x_akn, x, K, fam, wt = wt)
  }
  sol <- nleqslv::nleqslv(psi_init, score_mean, jac = score_jac,
                          control = list(maxit = 500, ftol = 1e-12))
  # no warning here: mcglm() reports a failure with a range test
  list(coefficients = sol$x, converged = sol$termcd <= 2,
       termcd = sol$termcd, iterations = sol$iter,
       rows = function(psi) .akn_phi(psi, y, x_akn, x, K, fam))
}

#' Sandwich variance for cs_akn
#' @keywords internal
.mcglm_vcov_cs_akn <- function(psi, y, x_akn, x, K, family, wt = NULL) {
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)

  Phi <- .akn_phi(psi, y, x_akn, x, K, fam)
  if (is.null(wt)) {
    S <- crossprod(Phi) / N
  } else {
    S <- crossprod(Phi * wt, Phi) / N
  }
  I_akn <- .akn_information(psi, y, x_akn, x, K, fam, wt = wt)
  J     <- -I_akn
  J_inv <- solve(J)
  J_inv %*% S %*% t(J_inv) / N
}

#' AKN98 corrected score with a validation sample
#'
#' Rebuilds the unbiased surrogate from the misclassification matrix of an
#' \code{\link{estimate_mc}} object (from the per-row probabilities of its
#' misclassification model: rates for K = 2, \eqn{Q(x_i)} for K > 2) and
#' solves the corrected score with
#' \code{.mcglm_fit_validated} (score at the true category on internal
#' validation rows; stacked sandwich). Only \eqn{\Pi} enters the
#' estimating function, so the prevalence part of the estimate does not
#' affect the regression estimates or their covariance.
#'
#' The corrected score is unbiased given \eqn{(Y, Z, x)} when
#' \eqn{\Pr(\hat Z \mid Z)} is \eqn{\Pi}. Among the rows left out of an
#' internal audit that was selected on the proxy it is not, so
#' \code{beta_equation = "auto"} uses the unweighted \code{"yi"} equation
#' only for a simple random audit and the design-weighted one otherwise; an
#' explicit \code{"yi"} with a proxy-stratified audit gives a warning.
#' @keywords internal
.mcglm_fit_cs_akn_validated <- function(psi_init, y, x, z_hat, K, family,
                                        est, wt = NULL,
                                        control = control_mc()) {
  fam <- .normalize_family(family)
  by_row <- !is.null(est$misclass$model)
  if (by_row) {
    par0 <- .mc_with_rows(est$map(est$eta), z_hat, est)
    if (K == 2L)
      .akn_check_rates(par0$p01_i, par0$p10_i, control, source = "estimated")
    else
      .akn_check_Q_rows(par0$Pi_i, K, control)
  } else {
    .akn_check_Q(unname(est$Pi), K, control)
  }
  # With a misclassification model the surrogate uses the per-row
  # probabilities: (z_hat_i - p01_i) / (1 - p01_i - p10_i) for K = 2,
  # Q_i^{-1}(u_i - p0_i) for K > 2. The last one is cached, since the
  # solver calls it repeatedly at the same probabilities.
  cache <- new.env()
  surrogate <- function(par) {
    if (!by_row) {
      Q_pack <- .akn_build_Q(par$Pi, K)
      return(.akn_unbiased_surrogate(z_hat, Q_pack$Q_inv, Q_pack$p0, K))
    }
    if (K == 2L)
      return(matrix((z_hat - par$p01_i) / (1 - par$p01_i - par$p10_i),
                    ncol = 1L))
    if (!identical(cache$key, par$beta)) {
      cache$key <- par$beta
      cache$value <- .akn_surrogate_rows(z_hat, par$Pi_i, K)
    }
    cache$value
  }
  U_fun <- function(psi, par) .akn_phi(psi, y, surrogate(par), x, K, fam)
  J_fun <- function(psi, par, w)
    -sum(w) * .akn_information(psi, y, surrogate(par), x, K, fam, wt = w)
  if (identical(control$beta_equation, "yi") &&
      .mcglm_proxy_selected(est$validation))
    warning("'cs_akn' with control_mc(beta_equation = \"yi\") is ",
            "inconsistent for an internal audit stratified by the proxy ",
            "with unequal sampling fractions: among the rows that were not ",
            "audited the proxy no longer follows Pi. Use beta_equation = ",
            "\"weighted\" (the default \"auto\" does), or 'sub', 'ec' or ",
            "'il'.", call. = FALSE)
  fit <- .mcglm_fit_validated(psi_init, est, y, x, z_hat, K, fam, U_fun,
                              J_fun, wt = wt, control = control,
                              label = "cs_akn", warn = FALSE,
                              yi_selection = "srs")
  keep <- est$blocks$Pi
  fit$nuisance <- list(eta = est$eta[keep],
                       vcov = est$vcov[keep, keep, drop = FALSE],
                       Pi = est$Pi, variance = control$variance,
                       beta_equation = fit$nuisance$beta_equation)
  fit
}
