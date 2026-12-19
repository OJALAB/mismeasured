# ---------------------------------------------------------------------------
# Internal helper functions for computing drift, Fisher info, Jacobian
# Used by mcglm() estimators
# ---------------------------------------------------------------------------

#' Estimate pi_z (true prevalence) from observed proxy and Pi
#'
#' Maximum-likelihood estimate of the latent prevalence from the proxy
#' frequencies (EM, \code{.mc_prevalence_em}). It equals
#' \eqn{\Pi^{-1}\hat p} when that is a valid probability vector and the
#' boundary MLE otherwise (with a warning) -- no clamping.
#' @param z_hat Integer vector of observed proxy values (0-based).
#' @param Pi K x K misclassification matrix.
#' @return Numeric vector of length K (estimated true prevalences); a
#'   scalar \eqn{\Pr(Z = 1)} when K = 2.
#' @keywords internal
.mcglm_estimate_pi_z <- function(z_hat, Pi, w = NULL) {
  K <- nrow(Pi)
  # Coding errors must surface as such, not as empty-category errors
  if (any(z_hat < 0L) || any(z_hat >= K))
    stop("z_hat must be coded 0, ..., K-1 (K = ", K, "); got values in [",
         min(z_hat), ", ", max(z_hat), "].", call. = FALSE)
  tab <- tabulate(z_hat + 1L, nbins = K)
  if (any(tab == 0L))
    stop("Cannot estimate pi_z: proxy category ",
         paste(which(tab == 0L) - 1L, collapse = ", "),
         " has no observations in z_hat (K = ", K, " from Pi). ",
         "Supply pi_z directly, or collapse Pi to the observed categories.",
         call. = FALSE)
  tryCatch(solve(Pi),
           error = function(e)
             stop("Cannot estimate pi_z: the misclassification matrix Pi is ",
                  "singular. Supply pi_z directly.", call. = FALSE))
  freq <- if (is.null(w)) tab else
    vapply(seq_len(K), function(k) sum(w[z_hat == k - 1L]), numeric(1))
  em <- .mc_prevalence_em(freq / sum(freq), Pi)
  if (em$boundary)
    warning("Estimated pi_z lies on the boundary of the probability ",
            "simplex (", paste(round(em$pi, 4), collapse = ", "), "): Pi^{-1} ",
            "applied to the proxy frequencies is not a valid prevalence. ",
            "The observed proxies are barely consistent with Pi; consider ",
            "supplying pi_z directly.", call. = FALSE)
  if (K == 2L) return(em$pi[2])  # scalar for binary case
  em$pi
}

#' Build xi_hat design matrix for mcglm
#'
#' For binary Z: xi_hat = cbind(z_hat, x).
#' For multicategory Z: xi_hat = cbind(d_hat, x) where d_hat is the
#' dummy-encoding of z_hat with baseline = 0.
#' @param z_hat Integer proxy covariate vector.
#' @param x Covariate matrix (n x r).
#' @param K Number of Z categories.
#' @return n x p matrix.
#' @keywords internal
.mcglm_build_xi_hat <- function(z_hat, x, K) {
  if (K == 2L) return(cbind(z_hat, x))
  n <- length(z_hat)
  s <- K - 1L
  d_hat <- matrix(0, n, s)
  for (k in seq_len(s)) d_hat[, k] <- as.numeric(z_hat == k)
  cbind(d_hat, x)
}

# ---- Binary misclassification helpers ----

#' Compute the toggle gap delta_i(psi) for binary misclassification
#' @keywords internal
.mcglm_compute_delta <- function(psi, x, mu_fun) {
  gamma <- psi[1]
  alpha <- psi[-1]
  eta0 <- as.numeric(x %*% alpha)
  mu_fun(gamma + eta0) - mu_fun(eta0)
}

#' Compute per-observation drift m_hat(psi) for binary misclassification
#' @keywords internal
.mcglm_compute_m_bin <- function(psi, x, mu_fun, c1, c2) {
  n <- nrow(x)
  p <- length(psi)
  delta <- .mcglm_compute_delta(psi, x, mu_fun)
  m <- matrix(0, n, p)
  m[, 1]  <- -c1 * delta
  m[, -1] <- -c2 * delta * x
  m
}

#' Compute m_hat(psi) = weighted mean of m_i
#'
#' Not documented in its own Rd file: on case-insensitive file systems
#' (macOS, Windows) it would overwrite that of \code{.mcglm_compute_Mhat_bin}.
#' @noRd
.mcglm_compute_mhat_bin <- function(psi, x, mu_fun, c1, c2, wt = NULL) {
  m <- .mcglm_compute_m_bin(psi, x, mu_fun, c1, c2)
  if (is.null(wt)) return(colMeans(m))
  colSums(wt * m) / sum(wt)
}

#' Compute I_hat(psi) from pre-built xi_hat
#' @keywords internal
.mcglm_compute_Ihat <- function(psi, xi_hat, mu_dot_fun, wt = NULL) {
  n <- nrow(xi_hat)
  eta_tilde <- as.numeric(xi_hat %*% psi)
  w <- mu_dot_fun(eta_tilde)
  if (is.null(wt)) {
    crossprod(xi_hat * w, xi_hat) / n
  } else {
    crossprod(xi_hat * (wt * w), xi_hat) / sum(wt)
  }
}

#' Analytical Jacobian M_hat for binary misclassification
#' @keywords internal
.mcglm_compute_Mhat_bin <- function(psi, x, mu_fun, mu_dot_fun, c1, c2,
                                    wt = NULL) {
  gamma <- psi[1]
  alpha <- psi[-1]
  r <- length(alpha)
  p <- 1L + r
  n <- nrow(x)
  N <- if (is.null(wt)) n else sum(wt)

  eta0 <- as.numeric(x %*% alpha)
  mu_dot1 <- mu_dot_fun(gamma + eta0)
  mu_dot0 <- mu_dot_fun(eta0)
  d_mu_dot <- mu_dot1 - mu_dot0

  M <- matrix(0, p, p)

  if (is.null(wt)) {
    M[1, 1]    <- -mean(c1 * mu_dot1)
    M[1, 2:p]  <- -colMeans(c1 * d_mu_dot * x)
    M[2:p, 1]    <- -colMeans(c2 * mu_dot1 * x)
    M[2:p, 2:p]  <- -crossprod(c2 * d_mu_dot * x, x) / n
  } else {
    M[1, 1]    <- -sum(wt * c1 * mu_dot1) / N
    M[1, 2:p]  <- -colSums(wt * c1 * d_mu_dot * x) / N
    M[2:p, 1]    <- -colSums(wt * c2 * mu_dot1 * x) / N
    M[2:p, 2:p]  <- -crossprod(x * (wt * c2 * d_mu_dot), x) / N
  }

  M
}

# ---- Multicategory misclassification helpers ----

#' Joint probabilities of proxy and true class, row by row
#'
#' @param Pi K x K matrix or n x K x K array (indices i, j, l) of
#'   \eqn{\Pr(\hat Z = j \mid Z = \ell)}.
#' @param pi_z Length-K vector or n x K matrix of \eqn{\Pr(Z = \ell)}.
#' @return \code{NULL} when both are constant, otherwise the n x K x K
#'   array \eqn{B_{ij\ell} = \Pi_{i,j\ell}\pi_{i\ell}}.
#' @keywords internal
.mcglm_joint_rows <- function(Pi, pi_z, n, K) {
  by_row_Pi <- length(dim(Pi)) == 3L
  by_row_pi <- is.matrix(pi_z)
  if (!by_row_Pi && !by_row_pi) return(NULL)
  B <- if (by_row_Pi) Pi else
    array(rep(as.numeric(Pi), each = n), c(n, K, K))
  P <- if (by_row_pi) pi_z else matrix(pi_z, n, K, byrow = TRUE)
  for (l in seq_len(K)) B[, , l] <- B[, , l] * P[, l]
  B
}

#' Compute per-observation drift m_i(psi) for multicategory misclassification
#'
#' \eqn{m_i = \sum_{j,\ell} \Pi_{j\ell}\pi_\ell \hat\xi_j
#' \{\mu_\ell(x_i) - \mu_j(x_i)\}}, with \code{Pi} and \code{pi_z}
#' constant or given per row (see \code{.mcglm_joint_rows}).
#' @keywords internal
.mcglm_compute_m_multi <- function(psi, x, K, mu_fun, Pi, pi_z) {
  n  <- nrow(x)
  s  <- K - 1
  r  <- ncol(x)
  p  <- s + r
  B  <- .mcglm_joint_rows(Pi, pi_z, n, K)
  if (!is.null(B)) {
    gamma <- c(0, psi[seq_len(s)])
    eta_base <- as.numeric(x %*% psi[(s + 1):p])
    mu_mat <- vapply(seq_len(K), function(l) mu_fun(eta_base + gamma[l]),
                     numeric(n))
    w  <- rowSums(B, dims = 2L)                          # P(Z_hat = j | x_i)
    pr <- rowSums(aperm(B, c(1L, 3L, 2L)), dims = 2L)    # P(Z = l | x_i)
    m <- matrix(0, n, p)
    for (k in seq_len(s))
      m[, k] <- rowSums(matrix(B[, k + 1L, ], n, K) * mu_mat) -
        w[, k + 1L] * mu_mat[, k + 1L]
    m[, (s + 1):p] <- rowSums((pr - w) * mu_mat) * x
    return(m)
  }

  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[(s + 1):p]
  eta_base <- as.numeric(x %*% alpha)

  mu_mat <- sapply(seq_len(K), function(ell) {
    mu_fun(eta_base + gamma[ell])
  })

  m <- matrix(0, n, p)

  for (k in seq_len(s)) {
    for (ell in seq_len(K)) {
      coeff <- pi_z[ell] * Pi[k + 1, ell]
      m[, k] <- m[, k] + coeff * (mu_mat[, ell] - mu_mat[, k + 1])
    }
  }

  for (ell in seq_len(K)) {
    for (j in seq_len(K)) {
      coeff <- pi_z[ell] * Pi[j, ell]
      diff_mu <- mu_mat[, ell] - mu_mat[, j]
      m[, (s + 1):p] <- m[, (s + 1):p] + coeff * diff_mu * x
    }
  }

  m
}

#' Weighted mean of the per-observation K-class drift
#'
#' No Rd file, for the same reason as \code{.mcglm_compute_mhat_bin}.
#' @noRd
.mcglm_compute_mhat_multi <- function(psi, x, K, mu_fun, Pi, pi_z, wt = NULL) {
  m <- .mcglm_compute_m_multi(psi, x, K, mu_fun, Pi, pi_z)
  if (is.null(wt)) return(colMeans(m))
  colSums(wt * m) / sum(wt)
}

#' Compute I_hat(psi) for multicategory case
#' @keywords internal
.mcglm_compute_Ihat_multi <- function(psi, xi_hat, z_hat, K, mu_dot_fun,
                                      wt = NULL) {
  n <- nrow(xi_hat)
  s <- K - 1
  r <- ncol(xi_hat) - s
  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[(s + 1):(s + r)]
  eta_base <- as.numeric(xi_hat[, (s + 1):(s + r), drop = FALSE] %*% alpha)

  eta_tilde <- eta_base + gamma[z_hat + 1]
  w <- mu_dot_fun(eta_tilde)
  if (is.null(wt)) {
    crossprod(xi_hat * w, xi_hat) / n
  } else {
    crossprod(xi_hat * (wt * w), xi_hat) / sum(wt)
  }
}

#' Analytical Jacobian M_hat for multicategory drift
#'
#' Closed-form block expression for the K-class Jacobian, with
#' B = Pi column-scaled by pi_z and w = rowSums(B) = Pr(Z_hat = j).
#' Replaces the forward-difference numerical Jacobian.
#'
#' @keywords internal
.mcglm_compute_Mhat_multi_analytical <- function(psi, x, K, mu_dot_fun, Pi, pi_z,
                                                  wt = NULL) {
  s <- K - 1L
  r <- ncol(x)
  p <- s + r
  n <- nrow(x)
  N <- if (is.null(wt)) n else sum(wt)

  gamma <- c(0, psi[seq_len(s)])
  alpha <- psi[(s + 1L):p]
  eta_base <- as.numeric(x %*% alpha)

  dmu_mat <- vapply(seq_len(K),
                    function(ell) mu_dot_fun(eta_base + gamma[ell]),
                    numeric(n))  # n x K

  Bi <- .mcglm_joint_rows(Pi, pi_z, n, K)
  if (!is.null(Bi)) {
    # per-row probabilities: averages of row-wise terms
    wv <- if (is.null(wt)) rep(1, n) else wt
    avg <- function(v) sum(wv * v) / N
    wi <- rowSums(Bi, dims = 2L)
    coeff_i <- rowSums(aperm(Bi, c(1L, 3L, 2L)), dims = 2L) - wi
    M <- matrix(0, p, p)
    for (k in seq_len(s)) {
      for (t in seq_len(s))
        M[k, t] <- avg(Bi[, k + 1L, t + 1L] * dmu_mat[, t + 1L]) -
          (t == k) * avg(wi[, k + 1L] * dmu_mat[, k + 1L])
      g <- rowSums(matrix(Bi[, k + 1L, ], n, K) * dmu_mat) -
        wi[, k + 1L] * dmu_mat[, k + 1L]
      M[k, (s + 1L):p] <- colSums(wv * g * x) / N
    }
    for (t in seq_len(s))
      M[(s + 1L):p, t] <- colSums(wv * coeff_i[, t + 1L] *
                                    dmu_mat[, t + 1L] * x) / N
    M[(s + 1L):p, (s + 1L):p] <- crossprod(x, x * (wv *
      rowSums(coeff_i * dmu_mat))) / N
    return(M)
  }

  B <- sweep(Pi, 2, pi_z, "*")     # B[j, l] = Pi[j, l] * pi_z[l]
  w <- rowSums(B)                   # marginal P(Z_hat = j)

  if (is.null(wt)) {
    mean_dmu <- colMeans(dmu_mat)
  } else {
    mean_dmu <- colSums(wt * dmu_mat) / N
  }

  # Block 1: d m_gamma / d gamma  (s x s)
  M_gg <- matrix(0, s, s)
  for (k in seq_len(s)) {
    for (t in seq_len(s)) {
      if (t != k) {
        M_gg[k, t] <- B[k + 1L, t + 1L] * mean_dmu[t + 1L]
      } else {
        M_gg[k, t] <- (B[k + 1L, k + 1L] - w[k + 1L]) * mean_dmu[k + 1L]
      }
    }
  }

  # Block 2: d m_gamma / d alpha  (s x r)
  dmu_dot <- dmu_mat %*% t(B[2:K, , drop = FALSE])             # n x s
  dmu_k   <- dmu_mat[, 2:K, drop = FALSE]                       # n x s
  s_mat   <- dmu_dot - sweep(dmu_k, 2, w[2:K], "*")
  if (is.null(wt)) {
    M_ga <- crossprod(s_mat, x) / N
  } else {
    M_ga <- crossprod(s_mat, wt * x) / N
  }

  # Block 3: d m_alpha / d gamma  (r x s)
  coeff <- pi_z - w
  M_ag <- matrix(0, r, s)
  for (t in seq_len(s)) {
    dmu_t <- dmu_mat[, t + 1L]
    if (is.null(wt)) {
      M_ag[, t] <- coeff[t + 1L] * colMeans(x * dmu_t)
    } else {
      M_ag[, t] <- coeff[t + 1L] * colSums(wt * x * dmu_t) / N
    }
  }

  # Block 4: d m_alpha / d alpha  (r x r)
  t_vec <- drop(dmu_mat %*% coeff)
  if (is.null(wt)) {
    M_aa <- crossprod(x, x * t_vec) / N
  } else {
    M_aa <- crossprod(x, x * (wt * t_vec)) / N
  }

  M <- matrix(0, p, p)
  M[1L:s, 1L:s]               <- M_gg
  M[1L:s, (s + 1L):p]         <- M_ga
  M[(s + 1L):p, 1L:s]         <- M_ag
  M[(s + 1L):p, (s + 1L):p]   <- M_aa
  M
}

#' Numerical Jacobian M_hat for multicategory drift (forward differences)
#' @keywords internal
.mcglm_compute_Mhat_multi_numerical <- function(psi, x, K, mu_fun, Pi, pi_z,
                                                wt = NULL) {
  p <- length(psi)
  M <- matrix(0, p, p)
  h <- 1e-7
  m0 <- .mcglm_compute_mhat_multi(psi, x, K, mu_fun, Pi, pi_z, wt = wt)
  for (j in seq_len(p)) {
    psi_h <- psi
    psi_h[j] <- psi_h[j] + h
    m1 <- .mcglm_compute_mhat_multi(psi_h, x, K, mu_fun, Pi, pi_z, wt = wt)
    M[, j] <- (m1 - m0) / h
  }
  M
}

#' Dispatch wrapper: analytical (default) or numerical Jacobian for K-class drift
#' @keywords internal
.mcglm_compute_Mhat_multi <- function(psi, x, K, mu_fun, Pi, pi_z, wt = NULL,
                                      jacobian = c("analytical", "numerical"),
                                      mu_dot_fun = NULL) {
  jacobian <- match.arg(jacobian)
  if (jacobian == "analytical") {
    if (is.null(mu_dot_fun))
      stop("Internal error: analytical Jacobian requires mu_dot_fun.")
    .mcglm_compute_Mhat_multi_analytical(psi, x, K, mu_dot_fun, Pi, pi_z,
                                          wt = wt)
  } else {
    .mcglm_compute_Mhat_multi_numerical(psi, x, K, mu_fun, Pi, pi_z, wt = wt)
  }
}

#' glm.fit() with a start that does not depend on the scale of the weights
#'
#' The binomial initialiser of \code{glm()} reads prior weights as trial
#' counts, \code{mustart = (w * y + 0.5) / (w + 1)}, so 0/1 responses with
#' frequency weights in the hundreds or thousands start IRLS at probabilities
#' next to 0 and 1, from where it can diverge to coefficients near 1e15.
#' Weights rescaled to mean 1 have the same estimating equations and the
#' usual start; their solution then starts the fit with the original weights,
#' which keeps the standard errors \code{glm()} gives for frequency weights.
#' Other families, and fits given starting values, go to \code{glm.fit()}
#' unchanged. Use as \code{glm(..., method = .glm_fit_wt)}.
#' @param x,y,weights,start,etastart,mustart,offset,family,... As in
#'   \code{\link[stats]{glm.fit}}.
#' @return The \code{glm.fit()} result.
#' @keywords internal
.glm_fit_wt <- function(x, y, weights = NULL, start = NULL, etastart = NULL,
                        mustart = NULL, offset = NULL,
                        family = stats::gaussian(), ...) {
  scale <- if (is.null(weights)) 1 else mean(weights)
  if (family$family %in% c("binomial", "quasibinomial") && is.null(start) &&
      is.null(etastart) && is.null(mustart) && is.finite(scale) &&
      scale > 0 && scale != 1) {
    b <- tryCatch(suppressWarnings(stats::glm.fit(
      x, y, weights = weights / scale, offset = offset, family = family,
      ...))$coefficients, error = function(e) NULL)
    if (!is.null(b) && all(is.finite(b[!is.na(b)]))) {
      b[is.na(b)] <- 0
      start <- b
    }
  }
  stats::glm.fit(x, y, weights = weights, start = start, etastart = etastart,
                 mustart = mustart, offset = offset, family = family, ...)
}
