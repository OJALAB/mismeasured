# Subtraction-correction (SUB) estimator for misclassified categorical
# covariates.
#
# Reference: Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019).
# Parametric regression analysis with covariate misclassification in main
# study/validation study designs. The International Journal of Biostatistics,
# 15(1), 20170002. doi:10.1515/ijb-2017-0002.
#
# Setup matches mcglm() conventions:
#   - Latent Z in {0, ..., K-1}, surrogate Z_hat in {0, ..., K-1}.
#   - psi = (gamma_1, ..., gamma_{K-1}, alpha_1, ..., alpha_r), gamma_0 := 0.
#   - xi_hat = (d_hat, x) where d_hat is dummy encoding of z_hat (baseline 0).
#
# For canonical GLMs, subtracting E[S(psi; Y, Z_hat, x) | Z_hat, x] from the
# naive proxy score S(psi; Y, Z_hat, x) = xi_hat * {Y - mu(psi' xi_hat)}
# cancels mu(psi' xi_hat) and yields the unbiased estimating function
#
#   phi_i(psi) = xi_hat_i * {Y_i - mu*_i(psi)},
#
# where mu*_i(psi) = E[Y_i | Z_hat_i, x_i]
#                  = sum_{l=0}^{K-1} P(Z_i = l | Z_hat_i, x_i) * mu(gamma_l + x_i' alpha).
#
# Compared with the package's drift corrected-score ("cs") which subtracts
# E[S | x_i] (marginalizing over Z_hat_i), "sub" conditions on both Z_hat_i
# and x_i, yielding strictly lower residual variance at the cost of requiring
# the conditional prevalence P(Z | x).

#' Compute binary posterior probabilities P(Z = 1 | Z_hat, x)
#'
#' @param z_hat Integer vector of length n coded as 0 or 1.
#' @param p01 Scalar or length-n false-positive probabilities P(Z_hat = 1 | Z = 0, x).
#' @param p10 Scalar or length-n false-negative probabilities P(Z_hat = 0 | Z = 1, x).
#' @param pi_z Scalar or length-n prevalence probabilities P(Z = 1 | x).
#' @return Length-n numeric vector pi_star = P(Z = 1 | Z_hat, x).
#' @keywords internal
.sub_posterior_bin <- function(z_hat, p01, p10, pi_z) {
  n <- length(z_hat)
  if (length(p01) == 1L) p01 <- rep(p01, n)
  if (length(p10) == 1L) p10 <- rep(p10, n)
  if (length(pi_z) == 1L) pi_z <- rep(pi_z, n)

  is1 <- (z_hat == 1L)
  num <- ifelse(is1, (1 - p10) * pi_z, p10 * pi_z)
  den <- ifelse(is1,
                p01 * (1 - pi_z) + (1 - p10) * pi_z,
                (1 - p01) * (1 - pi_z) + p10 * pi_z)
  if (any(!is.finite(den) | den <= 0)) {
    stop("sub: implied proxy probability P(Z_hat | x) is zero or non-finite; ",
         "check p01, p10, and pi_z.", call. = FALSE)
  }
  num / den
}

#' Compute multicategory posterior probability matrix P(Z = l | Z_hat = j)
#'
#' @param z_hat Integer vector of length n coded as 0, ..., K - 1.
#' @param Pi K x K column-stochastic misclassification matrix.
#' @param pi_z Length-K latent prevalence vector summing to 1.
#' @return List with P_post (n x K), R (K x K), B (K x K), and q (length K).
#' @keywords internal
.sub_posterior_multi <- function(z_hat, Pi, pi_z) {
  B <- sweep(Pi, 2L, pi_z, "*")
  q <- rowSums(B)
  obs_rows <- sort(unique(z_hat + 1L))
  if (any(!is.finite(q[obs_rows]) | q[obs_rows] <= 0)) {
    stop("sub: implied marginal proxy probability P(Z_hat = j) is zero for an ",
         "observed proxy category; check Pi and pi_z.", call. = FALSE)
  }
  R <- matrix(0, nrow(B), ncol(B))
  pos <- q > 0
  R[pos, ] <- sweep(B[pos, , drop = FALSE], 1L, q[pos], "/")
  P_post <- R[z_hat + 1L, , drop = FALSE]
  list(P_post = P_post, R = R, B = B, q = q)
}

#' Per-observation subtraction-correction estimating function (binary)
#'
#' @return n x p matrix of per-observation estimating functions.
#' @keywords internal
.sub_phi_bin <- function(psi, y, xi_hat, x, pi_star, fam) {
  gamma <- psi[1L]
  alpha <- psi[-1L]
  eta0  <- as.numeric(x %*% alpha)
  mu0   <- fam$linkinv(eta0)
  mu1   <- fam$linkinv(gamma + eta0)
  mu_star <- mu0 + pi_star * (mu1 - mu0)
  xi_hat * (y - mu_star)
}

#' Analytical Jacobian of mean subtraction-correction score (binary)
#'
#' Returns d/dpsi^T [ (1/N) sum_i wt_i phi_i(psi) ].
#' @keywords internal
.sub_jacobian_bin <- function(psi, xi_hat, x, pi_star, fam, wt = NULL) {
  n <- nrow(xi_hat)
  N <- if (is.null(wt)) n else sum(wt)
  gamma <- psi[1L]
  alpha <- psi[-1L]
  eta0  <- as.numeric(x %*% alpha)
  mud0  <- fam$mu.eta(eta0)
  mud1  <- fam$mu.eta(gamma + eta0)

  w_alpha <- (1 - pi_star) * mud0 + pi_star * mud1
  G <- cbind(pi_star * mud1, w_alpha * x)

  if (is.null(wt)) {
    -crossprod(xi_hat, G) / N
  } else {
    -crossprod(xi_hat * wt, G) / N
  }
}

#' Per-observation subtraction-correction estimating function (multicategory)
#'
#' @return n x p matrix of per-observation estimating functions.
#' @keywords internal
.sub_phi_multi <- function(psi, y, xi_hat, x, K, P_post, fam) {
  s <- K - 1L
  n <- length(y)
  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[-seq_len(s)]
  eta_base <- as.numeric(x %*% alpha)

  mu_mat <- vapply(seq_len(K),
                   function(ell) fam$linkinv(eta_base + gamma[ell]),
                   numeric(n))
  mu_star <- rowSums(P_post * mu_mat)
  xi_hat * (y - mu_star)
}

#' Analytical Jacobian of mean subtraction-correction score (multicategory)
#'
#' Returns d/dpsi^T [ (1/N) sum_i wt_i phi_i(psi) ].
#' @keywords internal
.sub_jacobian_multi <- function(psi, xi_hat, x, K, P_post, fam, wt = NULL) {
  s <- K - 1L
  n <- nrow(xi_hat)
  N <- if (is.null(wt)) n else sum(wt)
  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[-seq_len(s)]
  eta_base <- as.numeric(x %*% alpha)

  dmu_mat <- vapply(seq_len(K),
                    function(ell) fam$mu.eta(eta_base + gamma[ell]),
                    numeric(n))

  G_gamma <- P_post[, -1L, drop = FALSE] * dmu_mat[, -1L, drop = FALSE]
  w_alpha <- rowSums(P_post * dmu_mat)
  G <- cbind(G_gamma, w_alpha * x)

  if (is.null(wt)) {
    -crossprod(xi_hat, G) / N
  } else {
    -crossprod(xi_hat * wt, G) / N
  }
}

#' Fit subtraction-correction estimator (binary)
#' @keywords internal
.mcglm_fit_sub_bin <- function(psi_init, y, xi_hat, z_hat, x, family,
                               p01, p10, pi_z, wt = NULL) {
  fam <- .normalize_family(family)
  pi_star <- .sub_posterior_bin(z_hat, p01, p10, pi_z)

  if (identical(fam$family, "gaussian")) {
    tilde_xi <- cbind(pi_star, x)
    if (is.null(wt)) {
      A   <- crossprod(xi_hat, tilde_xi)
      rhs <- crossprod(xi_hat, y)
    } else {
      A   <- crossprod(xi_hat * wt, tilde_xi)
      rhs <- crossprod(xi_hat * wt, y)
    }
    return(tryCatch(
      as.numeric(solve(A, rhs)),
      error = function(e) {
        warning("sub solver failed for Gaussian model (singular system): ",
                conditionMessage(e), call. = FALSE)
        rep(NA_real_, length(psi_init))
      }
    ))
  }

  N <- if (is.null(wt)) length(y) else sum(wt)
  phi_mean <- function(psi) {
    Phi <- .sub_phi_bin(psi, y, xi_hat, x, pi_star, fam)
    if (is.null(wt)) colMeans(Phi) else colSums(Phi * wt) / N
  }
  phi_jac <- function(psi) {
    .sub_jacobian_bin(psi, xi_hat, x, pi_star, fam, wt = wt)
  }

  sol <- nleqslv::nleqslv(psi_init, phi_mean, jac = phi_jac,
                          control = list(maxit = 500, ftol = 1e-12))
  if (sol$termcd > 2) {
    warning("sub solver did not converge (termcd = ", sol$termcd, ")",
            call. = FALSE)
    return(rep(NA_real_, length(psi_init)))
  }
  sol$x
}

#' Fit subtraction-correction estimator (multicategory)
#' @keywords internal
.mcglm_fit_sub_multi <- function(psi_init, y, xi_hat, z_hat, x, K, family,
                                 Pi, pi_z, wt = NULL) {
  fam <- .normalize_family(family)
  post <- .sub_posterior_multi(z_hat, Pi, pi_z)
  P_post <- post$P_post

  if (identical(fam$family, "gaussian")) {
    tilde_xi <- cbind(P_post[, -1L, drop = FALSE], x)
    if (is.null(wt)) {
      A   <- crossprod(xi_hat, tilde_xi)
      rhs <- crossprod(xi_hat, y)
    } else {
      A   <- crossprod(xi_hat * wt, tilde_xi)
      rhs <- crossprod(xi_hat * wt, y)
    }
    return(tryCatch(
      as.numeric(solve(A, rhs)),
      error = function(e) {
        warning("sub solver failed for Gaussian model (singular system): ",
                conditionMessage(e), call. = FALSE)
        rep(NA_real_, length(psi_init))
      }
    ))
  }

  N <- if (is.null(wt)) length(y) else sum(wt)
  phi_mean <- function(psi) {
    Phi <- .sub_phi_multi(psi, y, xi_hat, x, K, P_post, fam)
    if (is.null(wt)) colMeans(Phi) else colSums(Phi * wt) / N
  }
  phi_jac <- function(psi) {
    .sub_jacobian_multi(psi, xi_hat, x, K, P_post, fam, wt = wt)
  }

  sol <- nleqslv::nleqslv(psi_init, phi_mean, jac = phi_jac,
                          control = list(maxit = 500, ftol = 1e-12))
  if (sol$termcd > 2) {
    warning("sub solver did not converge (termcd = ", sol$termcd, ")",
            call. = FALSE)
    return(rep(NA_real_, length(psi_init)))
  }
  sol$x
}

#' Validation-sample meat adjustment for subtraction-correction variance
#'
#' Adjusts the sandwich meat matrix S on the sqrt(n) scale for either
#' regressed logistic nuisance parameters eta (K = 2) or constant empirical
#' cell proportions B (K >= 2), under external or internal validation.
#' @keywords internal
.mcglm_sub_validation_meat <- function(S, phi_mat, psi, xi_hat, z_hat, x, K,
                                       fam, validation,
                                       pi_star = NULL, P_post = NULL, q_marg = NULL) {
  n  <- nrow(x)
  nv <- validation$n

  if (isTRUE(validation$regressed) && K == 2L) {
    w   <- validation$w
    rho <- validation$rho
    p01 <- validation$p01
    p10 <- validation$p10

    gamma <- psi[1L]
    alpha <- psi[-1L]
    eta0  <- as.numeric(x %*% alpha)
    delta <- fam$linkinv(gamma + eta0) - fam$linkinv(eta0)

    bt <- validation$block_type
    is_prop <- function(nm) !is.null(bt) && identical(unname(bt[[nm]]), "proportion")

    # Log-odds identity for pi_star = P(Z = 1 | Z_hat, w):
    #   d pi_star / d eta_rho = v_star * w
    #   d pi_star / d eta_01  = v_star * (p01 - z_hat) * w
    #   d pi_star / d eta_10  = v_star * (1 - z_hat - p10) * w
    # where v_star = pi_star * (1 - pi_star).
    # For blocks that fell back to the standard proportion estimator, use direct
    # probability derivatives (smooth and finite even at boundary p01/p10 = 0,1):
    #   d pi_star / d rho = {z_hat*p01*(1-p10) + (1-z_hat)*(1-p01)*p10} / q_i^2
    #   d pi_star / d p01 = (1 - 2*z_hat) * pi_star * (1 - rho) / q_i
    #   d pi_star / d p10 = (1 - 2*z_hat) * (1 - pi_star) * rho / q_i
    # Since phi_i = xi_hat_i * (y_i - mu0_i - pi_star_i * delta_i),
    #   d phi_i / d theta = -xi_hat_i * delta_i * (d pi_star_i / d theta).
    v_star <- pi_star * (1 - pi_star)
    base_w <- delta * v_star

    if (is_prop("rho") || is_prop("p01") || is_prop("p10")) {
      q_i <- ifelse(z_hat == 1L,
                    p01 * (1 - rho) + (1 - p10) * rho,
                    (1 - p01) * (1 - rho) + p10 * rho)
      sign_z <- 1 - 2 * z_hat
    }

    if (is_prop("rho")) {
      dpi_drho <- ifelse(z_hat == 1L,
                         p01 * (1 - p10) / (q_i^2),
                         (1 - p01) * p10 / (q_i^2))
      D_rho <- matrix(-colMeans(xi_hat * (delta * dpi_drho)), ncol = 1L)
    } else {
      D_rho <- -crossprod(xi_hat * base_w, w) / n
    }

    if (is_prop("p01")) {
      dpi_dp01 <- sign_z * pi_star * (1 - rho) / q_i
      D_01 <- matrix(-colMeans(xi_hat * (delta * dpi_dp01)), ncol = 1L)
    } else {
      D_01 <- -crossprod(xi_hat * (base_w * (p01 - z_hat)), w) / n
    }

    if (is_prop("p10")) {
      dpi_dp10 <- sign_z * (1 - pi_star) * rho / q_i
      D_10 <- matrix(-colMeans(xi_hat * (delta * dpi_dp10)), ncol = 1L)
    } else {
      D_10 <- -crossprod(xi_hat * (base_w * (1 - z_hat - p10)), w) / n
    }

    D_mat <- cbind(D_rho, D_01, D_10)
    U <- validation$s %*% t(D_mat)

    S <- S + (n / nv) * crossprod(U) / nv
    if (!is.null(validation$index)) {
      phi_v <- phi_mat[validation$index, , drop = FALSE]
      phi_v <- sweep(phi_v, 2L, colMeans(phi_v))
      cross <- crossprod(phi_v, U) / nv
      S <- S + cross + t(cross)
    }
    return(S)
  }

  # Constant empirical cell probabilities B[j, l] = P(Z_hat = j-1, Z = l-1), K >= 2.
  # For i with Z_hat_i = j-1: d mu*_i / d B[j, l] = (mu_{i,l} - mu*_i) / q_j,
  # so d phi_i / d B[j, l] = -xi_hat_i * I(Z_hat_i = j-1) * (mu_{i,l} - mu*_i) / q_j.
  s <- K - 1L
  p <- length(psi)
  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[-seq_len(s)]
  eta_base <- as.numeric(x %*% alpha)

  mu_mat <- vapply(seq_len(K),
                   function(ell) fam$linkinv(eta_base + gamma[ell]),
                   numeric(n))
  if (K == 2L && is.null(P_post)) {
    P_post <- cbind(1 - pi_star, pi_star)
  }
  mu_star <- rowSums(P_post * mu_mat)

  if (is.null(q_marg)) {
    B_mat <- matrix(validation$b, K, K)
    q_marg <- rowSums(B_mat)
  }

  D <- matrix(0, p, K * K)
  for (j in seq_len(K)) {
    if (q_marg[j] <= 0) next
    idx_j <- which(z_hat == (j - 1L))
    if (!length(idx_j)) next
    xi_j <- xi_hat[idx_j, , drop = FALSE]
    for (ell in seq_len(K)) {
      col_idx <- j + K * (ell - 1L)
      diff_mu <- mu_mat[idx_j, ell] - mu_star[idx_j]
      D[, col_idx] <- -colSums(xi_j * diff_mu) / (n * q_marg[j])
    }
  }

  influence <- sweep(t(D[, validation$cells, drop = FALSE]), 2L,
                     as.numeric(D %*% validation$b))
  S <- S + (n / nv) * crossprod(influence) / nv
  if (!is.null(validation$index)) {
    phi_v <- phi_mat[validation$index, , drop = FALSE]
    phi_v <- sweep(phi_v, 2L, colMeans(phi_v))
    cross <- crossprod(phi_v, influence) / nv
    S <- S + cross + t(cross)
  }
  S
}

#' Sandwich variance for subtraction-correction estimator (binary)
#' @keywords internal
.mcglm_vcov_sub_bin <- function(psi, y, xi_hat, z_hat, x, family,
                                p01, p10, pi_z, wt = NULL,
                                validation = NULL) {
  if (any(!is.finite(psi))) return(NULL)
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)

  pi_star <- .sub_posterior_bin(z_hat, p01, p10, pi_z)
  phi_mat <- .sub_phi_bin(psi, y, xi_hat, x, pi_star, fam)

  if (is.null(wt)) {
    S <- crossprod(phi_mat) / N
  } else {
    S <- crossprod(phi_mat * wt, phi_mat) / N
  }

  if (!is.null(validation)) {
    S <- .mcglm_sub_validation_meat(S, phi_mat, psi, xi_hat, z_hat, x, 2L,
                                    fam, validation, pi_star = pi_star)
  }

  J     <- .sub_jacobian_bin(psi, xi_hat, x, pi_star, fam, wt = wt)
  J_inv <- solve(J)
  J_inv %*% S %*% t(J_inv) / N
}

#' Sandwich variance for subtraction-correction estimator (multicategory)
#' @keywords internal
.mcglm_vcov_sub_multi <- function(psi, y, xi_hat, z_hat, x, K, family,
                                  Pi, pi_z, wt = NULL,
                                  validation = NULL) {
  if (any(!is.finite(psi))) return(NULL)
  fam <- .normalize_family(family)
  n   <- length(y)
  N   <- if (is.null(wt)) n else sum(wt)

  post   <- .sub_posterior_multi(z_hat, Pi, pi_z)
  P_post <- post$P_post
  phi_mat <- .sub_phi_multi(psi, y, xi_hat, x, K, P_post, fam)

  if (is.null(wt)) {
    S <- crossprod(phi_mat) / N
  } else {
    S <- crossprod(phi_mat * wt, phi_mat) / N
  }

  if (!is.null(validation)) {
    S <- .mcglm_sub_validation_meat(S, phi_mat, psi, xi_hat, z_hat, x, K,
                                    fam, validation,
                                    P_post = P_post, q_marg = post$q)
  }

  J     <- .sub_jacobian_multi(psi, xi_hat, x, K, P_post, fam, wt = wt)
  J_inv <- solve(J)
  J_inv %*% S %*% t(J_inv) / N
}
