# ---------------------------------------------------------------------------
# Bounded fallback of "sub", "cs" and "cs_akn" (control_mc(on_no_root =
# "bound")).
#
# With the mc() term as the only covariate the estimating-function rows of
# the three methods are linear in the class means mu = (mu_0, ..., mu_{K-1})
# (the corrected scores use xi (y - mu) and drifts that are differences of
# class means). With R_i(mu) = R_i(m0) + sum_l (mu_l - m0_l) D_il the
# equations sum_i w_i R_i(mu) = 0 are a K x K linear system A mu = a. When a
# class mean of its solution mu~ lies outside the range of the outcome the
# solver of the method finds no root; the fallback minimises
#   (mu - mu~)' H (mu - mu~),   H = A' Omega^{-1} A,  lo <= mu <= hi,
# with Omega = sum_i w_i R_i(mu~) R_i(mu~)' (generalised method of moments
# with the method's own optimal weight; H^{-1} is the sandwich of mu~), as
# in the BCH method with bounds on the class means. The free class means
# are then solved exactly given the classes at a bound.
# ---------------------------------------------------------------------------

#' Range of the mean of a family
#'
#' @return \code{c(lower, upper)}: \eqn{[0, 1]} for binomial,
#'   \eqn{[0, \infty)} for counts and positive outcomes, the real line
#'   otherwise.
#' @keywords internal
.mc_mean_range <- function(family) {
  fam <- .normalize_family(family)$family
  if (fam %in% c("binomial", "quasibinomial")) c(0, 1) else
    if (fam %in% c("poisson", "quasipoisson", "Gamma", "inverse.gaussian") ||
        grepl("^Negative Binomial", fam)) c(0, Inf) else c(-Inf, Inf)
}

#' Estimating-function rows that are linear in the class means
#'
#' Recovers \eqn{R_i(\mu) = R_i(m_0) + \sum_l (\mu_l - m_{0l}) D_{il}} from
#' \eqn{K + 1} evaluations at points inside the range of the outcome (the
#' rows can then be evaluated at class means outside it) and checks the
#' linearity at a third point.
#' @param rows \code{function(psi)}: n x K rows at the coefficients
#'   \code{psi = (gamma_1, ..., gamma_{K-1}, alpha)}.
#' @param fam Normalised family.
#' @param w Weights.
#' @param m0,h Optional reference point and step (defaults from the range
#'   of the mean and \code{y}).
#' @param check Check the linearity at a third point.
#' @return List with \code{ok} (and \code{reason} when \code{FALSE}),
#'   \code{lin} (\code{function(mu)}: the rows), \code{A} (sum-scale
#'   Jacobian with respect to \eqn{\mu}), \code{mu_tilde} (the root of
#'   the linear system), \code{m0} and \code{h}.
#' @keywords internal
.mc_linear_rows <- function(rows, K, fam, y, w, m0 = NULL, h = NULL,
                            check = TRUE) {
  rg <- .mc_mean_range(fam)
  to_psi <- function(mu) {
    e <- fam$linkfun(mu)
    c(e[-1L] - e[1L], e[1L])
  }
  # reference point inside the range and a step that stays inside
  if (is.null(m0)) {
    if (all(is.finite(rg))) {
      m0 <- rep(mean(rg), K)
      h <- diff(rg) / 4
    } else {
      ybar <- sum(w * y) / sum(w) - rg[1L]
      m0 <- rep(rg[1L] + if (ybar > 0) ybar else 1, K)
      h <- (m0[1L] - rg[1L]) / 2
    }
  }
  R0 <- rows(to_psi(m0))
  D <- lapply(seq_len(K), function(l) {
    m <- m0
    m[l] <- m[l] + h
    (rows(to_psi(m)) - R0) / h
  })
  lin <- function(mu) {
    R <- R0
    for (l in seq_len(K)) R <- R + (mu[l] - m0[l]) * D[[l]]
    R
  }
  if (check) {
    m_chk <- m0 + h * (c(-0.4, 0.3, 0.1)[(seq_len(K) - 1L) %% 3L + 1L])
    R_chk <- rows(to_psi(m_chk))
    if (!all(is.finite(R_chk)) ||
        max(abs(R_chk - lin(m_chk))) > 1e-6 * max(1, max(abs(R_chk))))
      return(list(ok = FALSE, reason = paste0(
        "the estimating equations are not linear in the class means")))
  }
  A <- vapply(D, function(Dl) colSums(w * Dl), numeric(ncol(R0)))
  mu_tilde <- tryCatch(m0 - solve(A, colSums(w * R0)),
                       error = function(e) NULL)
  if (is.null(mu_tilde))
    return(list(ok = FALSE, reason = "the class means are not identified"))
  list(ok = TRUE, lin = lin, A = A, mu_tilde = mu_tilde, m0 = m0, h = h,
       D = D)
}

#' Class means held inside the range of the outcome
#'
#' Bounded fit of a method whose estimating equation has no root, in a
#' model whose only covariate is the \code{mc()} term (see the header of
#' this file).
#'
#' @param rows \code{function(psi)}: n x K estimating-function rows of the
#'   method at the coefficients \code{psi = (gamma_1, ..., gamma_{K-1},
#'   alpha)}.
#' @param x Main-study design without the class indicators (one constant
#'   column).
#' @param K Number of classes.
#' @param family Family of the outcome model.
#' @param y Outcome (for the scale of a reference point).
#' @param wt Frequency weights or \code{NULL}.
#' @param solver \code{"auto"}, \code{"lbfgsb"} or \code{"quadprog"}.
#' @return A list with \code{ok}; when \code{FALSE}, \code{reason}.
#'   Otherwise \code{mu} (bounded class means), \code{mu_free} (the
#'   unconstrained solution), \code{coefficients}, \code{free} (logical),
#'   \code{at} (\code{"lower"}, \code{"upper"} or \code{NA} per class),
#'   \code{vcov_free} (its sandwich covariance), \code{m0} and \code{h}
#'   (the points of the linearisation), \code{solver}, \code{to_psi} (\code{function(mu_F)}: coefficients with
#'   the classes at a bound fixed), \code{L} (the |F| x K weight that turns
#'   the rows into the estimating equations of the free class means),
#'   \code{vcov_mu} (conditional covariance of the free class means) and
#'   \code{jac} (\code{function(V_F)}: covariance of the coefficients, with
#'   \code{NA} for those that involve a class at a bound).
#' @keywords internal
.mcglm_bound_fit <- function(rows, x, K, family, y, wt = NULL,
                             solver = c("auto", "lbfgsb", "quadprog")) {
  solver <- match.arg(solver)
  fail <- function(reason) list(ok = FALSE, reason = reason)
  fam <- .normalize_family(family)
  rg <- .mc_mean_range(fam)
  if (ncol(x) != 1L || any(x[, 1L] != 1))
    return(fail("it needs a model whose only covariate is the mc() term"))
  if (all(is.infinite(rg)))
    return(fail("the mean of this family has no bound"))
  if (solver == "quadprog" && !requireNamespace("quadprog", quietly = TRUE))
    stop("control_mc(bound_solver = \"quadprog\") needs the quadprog ",
         "package; install it or use bound_solver = \"lbfgsb\".",
         call. = FALSE)
  use_qp <- solver == "quadprog" ||
    (solver == "auto" && requireNamespace("quadprog", quietly = TRUE))
  w <- if (is.null(wt)) rep(1, nrow(x)) else wt
  lo <- rep(rg[1L], K)
  hi <- rep(rg[2L], K)

  to_psi <- function(mu) {
    e <- fam$linkfun(mu)
    c(e[-1L] - e[1L], e[1L])
  }
  lr <- .mc_linear_rows(rows, K, fam, y, w)
  if (!lr$ok) return(fail(lr$reason))
  lin <- lr$lin
  A <- lr$A
  mu_free <- lr$mu_tilde
  R_u <- lin(mu_free)
  W_om <- tryCatch(solve(crossprod(R_u * w, R_u)), error = function(e) NULL)
  if (is.null(W_om))
    return(fail("the estimating functions have a singular covariance"))
  H <- crossprod(A, W_om %*% A)
  H <- (H + t(H)) / 2
  Hs <- H / max(abs(diag(H)))

  mu <- NULL
  if (use_qp) {
    fin_lo <- is.finite(lo)
    fin_hi <- is.finite(hi)
    I <- diag(K)
    # quadprog stops on a numerically indefinite matrix: L-BFGS-B then
    mu <- tryCatch(quadprog::solve.QP(
      Hs, drop(Hs %*% mu_free),
      cbind(I[, fin_lo, drop = FALSE], -I[, fin_hi, drop = FALSE]),
      c(lo[fin_lo], -hi[fin_hi]))$solution, error = function(e) NULL)
    if (is.null(mu)) use_qp <- FALSE
  }
  if (is.null(mu)) {
    f <- function(m) {
      d <- m - mu_free
      sum(d * (Hs %*% d))
    }
    g <- function(m) 2 * drop(Hs %*% (m - mu_free))
    mu <- stats::optim(pmin(pmax(mu_free, lo), hi), f, g,
                       method = "L-BFGS-B", lower = lo, upper = hi)$par
  }

  # Classes at a bound, then the free means solved exactly given them
  # (both solvers return the same point once they agree on the set).
  scale <- if (all(is.finite(rg))) diff(rg) else max(1, abs(mu_free))
  at_lo <- mu - lo <= 1e-6 * scale
  at_hi <- hi - mu <= 1e-6 * scale
  bound <- at_lo | at_hi
  free <- !bound
  mu_p <- mu
  mu_p[at_lo] <- lo[at_lo]
  mu_p[at_hi] <- hi[at_hi]
  if (!any(bound)) {
    mu_p <- mu_free
  } else if (any(free)) {
    mu_p[free] <- mu_free[free] -
      drop(solve(H[free, free, drop = FALSE],
                 H[free, bound, drop = FALSE] %*%
                   (mu_p[bound] - mu_free[bound])))
  }
  grad <- drop(Hs %*% (mu_p - mu_free))
  kkt <- all(mu_p[free] > lo[free] & mu_p[free] < hi[free]) &&
    all(grad[at_lo] >= -1e-8) && all(grad[at_hi] <= 1e-8)
  if (kkt) mu <- mu_p

  # coefficients: a class at a bound whose link is infinite there sits
  # 1e-12 inside it
  fix <- mu
  inf_lo <- at_lo & !is.finite(fam$linkfun(lo))
  inf_hi <- at_hi & !is.finite(fam$linkfun(hi))
  fix[inf_lo] <- lo[inf_lo] + 1e-12
  fix[inf_hi] <- hi[inf_hi] - 1e-12
  psi_at <- function(mu_F) {
    m <- fix
    m[free] <- mu_F
    to_psi(m)
  }

  # Estimating equations of the free class means: L sum_i w_i R_i = 0,
  # L = A_F' Omega^{-1} (the first-order conditions with the weight used).
  L <- crossprod(A[, free, drop = FALSE], W_om)
  vcov_mu <- NULL
  if (any(free)) {
    R_hat <- lin(mu)
    LA_inv <- solve(L %*% A[, free, drop = FALSE])
    vcov_mu <- LA_inv %*% (L %*% crossprod(R_hat * w, R_hat) %*% t(L)) %*%
      t(LA_inv)
  }
  # covariance of the coefficients from that of the free class means
  jac <- function(V_F) {
    p <- K
    V <- matrix(NA_real_, p, p)
    if (!any(free) || bound[1L]) return(V)
    de <- 1 / fam$mu.eta(fam$linkfun(fix))
    J <- matrix(0, p, K)
    for (l in seq_len(K - 1L)) {
      J[l, l + 1L] <- de[l + 1L]
      J[l, 1L] <- -de[1L]
    }
    J[p, 1L] <- de[1L]
    V <- J[, free, drop = FALSE] %*% V_F %*% t(J[, free, drop = FALSE])
    na <- which(bound[-1L])
    V[na, ] <- NA_real_
    V[, na] <- NA_real_
    V
  }
  list(ok = TRUE, mu = mu, mu_free = mu_free, vcov_free = solve(H),
       m0 = lr$m0, h = lr$h, coefficients = to_psi(fix),
       free = free, at = ifelse(at_lo, "lower", ifelse(at_hi, "upper",
                                                       NA_character_)),
       range = rg, kkt = kkt,
       solver = if (use_qp) "quadprog" else "lbfgsb",
       to_psi = psi_at, L = L, vcov_mu = vcov_mu, jac = jac)
}

#' Classes held at a bound in a model with covariates
#'
#' With covariates besides the \code{mc()} term, a class at a bound has its
#' mean there for every row: its coefficient \eqn{\gamma_\ell} is minus
#' (lower bound) or plus (upper bound) infinity. The classes held are those
#' whose implied class mean the range test places beyond the range of the
#' outcome. The remaining coefficients \eqn{\theta} (the other
#' \eqn{\gamma}'s and \eqn{\alpha}) solve the method's \eqn{p} estimating
#' equations by iterated GMM: \eqn{\min_\theta \bar g(\theta)^\top
#' \Omega^{-1} \bar g(\theta)} with \eqn{\Omega = \sum_i w_i g_i g_i^\top},
#' by Gauss-Newton with \eqn{\Omega} updated at every step. Without
#' covariates this is the bounded fit of \code{.mcglm_bound_fit()}, whose
#' rows are linear in the class means.
#'
#' @inheritParams .mcglm_bound_fit
#' @param rt Range test (\code{.mcglm_range_test()}).
#' @param start Starting coefficients (the naive fit).
#' @return As \code{.mcglm_bound_fit()}, with \code{mu} the free
#'   coefficients (all of them \code{free}), \code{to_psi}, \code{L} and
#'   \code{jac} on that scale, and \code{at} and \code{range} per class.
#' @keywords internal
.mcglm_bound_fit_cov <- function(rows, x, K, family, y, wt = NULL, rt,
                                 start) {
  fail <- function(reason) list(ok = FALSE, reason = reason)
  fam <- .normalize_family(family)
  rg <- .mc_mean_range(fam)
  if (all(is.infinite(rg)))
    return(fail("the mean of this family has no bound"))
  if (is.null(rt) || anyNA(rt$mean))
    return(fail("the range test could not be computed"))
  at <- ifelse(rt$mean < rg[1L], "lower",
               ifelse(rt$mean > rg[2L], "upper", NA_character_))
  if (!any(!is.na(at)))
    return(fail(paste("the range test places no class mean beyond the",
                      "range of y")))
  if (!is.na(at[1L]))
    return(fail(paste("the reference class (the first level of the mc()",
                      "variable) is at a bound; relevel it")))
  bnd <- which(!is.na(at[-1L]))        # gamma indices of the held classes
  p <- length(start)
  i_free <- setdiff(seq_len(p), bnd)
  w <- if (is.null(wt)) rep(1, nrow(x)) else wt
  ia <- (K - 1L) + seq_len(ncol(x))     # alpha
  # a held class sits 1e-12 inside its bound on every row
  to_psi <- function(th) {
    psi <- numeric(p)
    psi[i_free] <- th
    ax <- drop(x %*% psi[ia])
    for (l in bnd)
      psi[l] <- if (at[l + 1L] == "lower")
        fam$linkfun(rg[1L] + 1e-12) - max(ax) else
        fam$linkfun(rg[2L] - 1e-12) - min(ax)
    psi
  }
  gbar <- function(th) colSums(w * rows(to_psi(th)))
  th <- unname(start[i_free])
  conv <- FALSE
  for (it in seq_len(200L)) {
    R <- rows(to_psi(th))
    g <- colSums(w * R)
    Om <- tryCatch(solve(crossprod(R * w, R)), error = function(e) NULL)
    if (is.null(Om) || !all(is.finite(g)))
      return(fail("the estimating functions have a singular covariance"))
    G <- .mc_num_jacobian(gbar, th)
    H <- crossprod(G, Om %*% G)
    step <- tryCatch(-solve(H, crossprod(G, Om %*% g)),
                     error = function(e) NULL)
    if (is.null(step)) return(fail("the GMM step is singular"))
    Q <- function(t) { gg <- gbar(t); sum(gg * (Om %*% gg)) }
    q0 <- sum(g * (Om %*% g))
    a <- 1
    while (a > 1e-8 && !(is.finite(q1 <- Q(th + a * drop(step))) &&
                         q1 <= q0)) a <- a / 2
    th <- th + a * drop(step)
    if (max(abs(a * step)) < 1e-9 * (1 + max(abs(th)))) {
      conv <- TRUE
      break
    }
  }
  R <- rows(to_psi(th))
  Om <- solve(crossprod(R * w, R))
  G <- .mc_num_jacobian(gbar, th)
  L <- crossprod(G, Om)
  LG_inv <- tryCatch(solve(L %*% G), error = function(e) NULL)
  if (is.null(LG_inv)) return(fail("the GMM step is singular"))
  vcov_mu <- LG_inv %*% (L %*% crossprod(R * w, R) %*% t(L)) %*% t(LG_inv)
  jac <- function(V_F) {
    V <- matrix(NA_real_, p, p)
    if (!is.null(V_F)) V[i_free, i_free] <- V_F
    V
  }
  list(ok = TRUE, mu = th, free = rep(TRUE, length(th)),
       coefficients = to_psi(th), at = at, range = rg, kkt = conv,
       solver = "gmm", to_psi = to_psi, L = L, vcov_mu = vcov_mu, jac = jac)
}

#' Covariance of a bounded fit with estimated probabilities
#'
#' Stacks the estimating equations of the free class means,
#' \eqn{L R_i(\mu_F; \eta)}, with those of the estimate object
#' (\code{.mcglm_fit_validated} at the fitted point), so the uncertainty of
#' the estimated probabilities enters as for the unconstrained methods.
#' @param bf Output of \code{.mcglm_bound_fit}.
#' @param rows_par \code{function(psi, par)}: the method's rows at the
#'   probabilities \code{par}.
#' @keywords internal
.mcglm_bound_vcov_validated <- function(bf, rows_par, est, y, x, z_hat, K,
                                        family, wt = NULL,
                                        control = control_mc()) {
  if (!any(bf$free)) return(bf$jac(NULL))
  fam <- .normalize_family(family)
  U_fun <- function(mF, par) rows_par(bf$to_psi(mF), par) %*% t(bf$L)
  J_fun <- function(mF, par, w)
    .mc_num_jacobian(function(m) colSums(w * U_fun(m, par)), mF)
  mF <- bf$mu[bf$free]
  V_F <- .mcglm_fit_validated(mF, est, y, x, z_hat, K, fam, U_fun, J_fun,
                              wt = wt, control = control, label = "bound",
                              psi_fixed = mF, beta_equation = "none")$vcov
  bf$jac(V_F)
}

#' Covariance of the unconstrained class means with estimated probabilities
#'
#' Stacks the linearised rows of the method at the unconstrained solution
#' \eqn{\tilde\mu} (outside the range of the outcome when the method has
#' no root) with the estimating equations of the estimate object, so the
#' uncertainty of the estimated probabilities enters.
#' @inheritParams .mcglm_bound_vcov_validated
#' @return K x K covariance of \eqn{\tilde\mu}.
#' @keywords internal
.mcglm_bound_vcov_free <- function(bf, rows_par, est, y, x, z_hat, K, family,
                                   wt = NULL, control = control_mc()) {
  fam <- .normalize_family(family)
  w <- if (is.null(wt)) rep(1, length(y)) else wt
  lin_at <- function(par)
    .mc_linear_rows(function(psi) rows_par(psi, par), K, fam, y, w,
                    m0 = bf$m0, h = bf$h, check = FALSE)
  U_fun <- function(m, par) lin_at(par)$lin(m)
  J_fun <- function(m, par, w) {
    D <- lin_at(par)$D
    vapply(D, function(Dl) colSums(w * Dl), numeric(K))
  }
  .mcglm_fit_validated(bf$mu_free, est, y, x, z_hat, K, fam, U_fun, J_fun,
                       wt = wt, control = control, label = "inversion",
                       psi_fixed = bf$mu_free, beta_equation = "none")$vcov
}

#' Describe the classes held at a bound
#' @keywords internal
.mcglm_bound_label <- function(bf, levels) {
  b <- which(!is.na(bf$at))
  if (!length(b)) return("no class at a bound")
  paste0(paste0("'", levels[b], "' at ",
                format(ifelse(bf$at[b] == "lower", bf$range[1L],
                              bf$range[2L])),
                collapse = ", "))
}
