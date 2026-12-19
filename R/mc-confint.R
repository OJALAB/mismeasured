# ---------------------------------------------------------------------------
# Confidence intervals for an estimate_mc() object
#
# The misclassification parameters get Wald intervals. The prevalence of
# each class in each cell (a factor or empty prevalence_formula, or no
# formula) gets an interval that stays valid when the estimate is 0:
#
# * prevalence = "em" (and "inverse"): the per-cell maximum likelihood is
#   solved without the bounds pi >= 0 (the unconstrained root, which is
#   Pi^{-1} p in each cell when Pi is constant); it is asymptotically
#   normal even when a class's prevalence is 0, and its stacked sandwich
#   includes the uncertainty of Pi. The interval is the Wald interval of
#   the unconstrained root intersected with [0, 1]: for a cell estimated
#   at 0, [0, upper]; for an interior cell, the usual Wald interval; NA
#   when the Wald interval misses [0, 1] (the proxies are not compatible
#   with the audit's Pi there). This is the test inversion that
#   confint.mcglm() uses for class means at a bound.
# * prevalence = "validation": the audit's design-weighted shares in each
#   cell, whose standard error is 0 at a share of 0, get Clopper-Pearson
#   intervals at the effective sample size p(1 - p) / v (v the
#   linearisation variance), capped at, and for shares of 0 or 1 equal
#   to, Kish's effective number of audited units in the cell.
# ---------------------------------------------------------------------------

#' Confidence intervals for an estimated misclassification model
#'
#' Wald intervals for the misclassification parameters, and intervals for
#' the prevalence of every class in every cell that remain valid when the
#' prevalence is estimated at, or fixed at, 0.
#'
#' A cell of a constant \eqn{\Pi} that is estimated at 0 or 1 has a
#' standard error of 0, so its Wald interval would be a single point; it
#' gets the Clopper-Pearson interval at Kish's effective number of audited
#' units of its true class instead (\eqn{[0, 1 - (\alpha/2)^{1/n}]} for a
#' cell at 0). With \code{control_mc(estimator = "dirichlet")} the cells
#' get the equal-tailed intervals of their Beta posterior, because a Wald
#' interval around an estimate that the pseudo-counts pull away from 0
#' misses small probabilities. With \code{estimator = "eb"} the Wald
#' intervals are centred on the shrunk estimate and do not account for its
#' bias towards the target.
#'
#' The prevalence rows cover each class in each cell of a factor
#' \code{prevalence_formula} (one cell without a formula), including the
#' reference class and classes fixed at 0. With \code{prevalence = "em"}
#' (or \code{"inverse"}) the per-cell maximum-likelihood prevalence is
#' re-solved without the constraint \eqn{\pi \ge 0}; this unconstrained
#' estimate is asymptotically normal even when a class's prevalence is 0,
#' and its sandwich covariance includes the estimation of \eqn{\Pi}. The
#' interval is its Wald interval intersected with \eqn{[0, 1]}, so a class
#' estimated at 0 gets \eqn{[0, u]} and an interior class the usual Wald
#' interval. When the Wald interval lies entirely outside \eqn{[0, 1]} no
#' prevalence of that class is compatible with the main study's proxies
#' given \eqn{\hat\Pi} (for instance when \eqn{\Pi} does not transport);
#' the interval is then \code{NA} with a warning. The intervals use the
#' maximum-likelihood root, also when \code{control_mc(prevalence_prior = )}
#' shrinks the point estimates. With
#' \code{prevalence = "validation"} the shares of the audit's units in
#' each cell get Clopper-Pearson intervals at the effective sample size
#' \eqn{\hat p(1 - \hat p)/\hat v}, capped at Kish's effective number of
#' audited units in the cell, which is also used for shares of 0 or 1
#' (Horvitz-Thompson shares with \code{validation_sample(estimator = "ht")}).
#' Prevalence models with continuous covariates get Wald intervals for
#' their coefficients.
#'
#' @param object An \code{"mc_estimate"} object from
#'   \code{\link{estimate_mc}} (for a fit, \code{fit$mc_estimate}).
#' @param parm Optional row names or indices of the result to keep.
#' @param level Confidence level.
#' @param ... Not used.
#' @return A two-column matrix of lower and upper limits. Rows: the free
#'   misclassification parameters (as in \code{coef(summary(object))}),
#'   then the prevalence parameters, named \code{pi[l,cell]} (or
#'   \code{pi[l]}) with \code{l} the 0-based class code. Attribute
#'   \code{"estimate"} holds the point estimates of the rows.
#' @seealso \code{\link{estimate_mc}}, \code{\link{control_mc}}
#' @export
confint.mc_estimate <- function(object, parm, level = 0.95, ...) {
  K <- object$K
  s <- K - 1L
  z <- stats::qnorm(1 - (1 - level) / 2)
  eta <- object$eta
  V <- object$vcov
  i_pi <- object$blocks$Pi
  se <- sqrt(pmax(diag(V)[i_pi], 0))
  est_pi <- unname(eta[i_pi])
  out <- cbind(est_pi - z * se, est_pi + z * se)
  if (is.null(object$misclass$model))
    out <- .mc_ci_pi_cells(object, out, est_pi, se, level)
  rownames(out) <- names(eta)[i_pi]
  est <- stats::setNames(est_pi, rownames(out))

  cells <- .mc_ci_cells(object)
  src <- object$prevalence$method
  if (is.null(cells)) {
    # prevalence model with continuous covariates: Wald on its coefficients
    j <- object$blocks$prevalence
    sj <- sqrt(pmax(diag(V)[j], 0))
    out <- rbind(out, cbind(eta[j] - z * sj, eta[j] + z * sj))
    rownames(out)[length(i_pi) + seq_along(j)] <- names(eta)[j]
    est <- c(est, eta[j])
  } else {
    pr <- if (src == "validation") .mc_ci_prev_validation(object, cells, level)
          else .mc_ci_prev_unconstrained(object, cells, level)
    out <- rbind(out, pr$ci)
    est <- c(est, pr$estimate)
  }
  colnames(out) <- paste(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                                trim = TRUE, scientific = FALSE, digits = 3),
                         "%")
  if (!missing(parm)) {
    out <- out[parm, , drop = FALSE]
    est <- est[parm]
  }
  attr(out, "estimate") <- est
  out
}

#' Intervals of the cells of a constant misclassification matrix
#'
#' Replaces the Wald interval of a free cell \eqn{\Pi_{j\ell}} where it is
#' not usable. A cell estimated at 0 or 1 has a standard error of 0; it gets
#' the Clopper-Pearson interval at Kish's effective number of audited units
#' of true class \eqn{\ell}, \eqn{[0, 1 - (\alpha/2)^{1/n}]} for a cell at
#' 0. With \code{estimator = "dirichlet"} every cell gets the equal-tailed
#' interval of its Beta posterior, \eqn{\mathrm{Beta}(x + a, n - x + (K -
#' 1)a)} with \eqn{a} the pseudo-count \code{alpha}, \eqn{n} the effective
#' number of units of the class and \eqn{x} the cell's share of them: the
#' Wald interval is centred on an estimate that the prior pulls away from
#' 0, and misses small probabilities.
#' @param object An \code{"mc_estimate"} object with a constant \eqn{\Pi}.
#' @param out Two-column matrix of Wald limits of the free cells.
#' @param est_pi,se Their estimates and standard errors.
#' @param level Confidence level.
#' @return \code{out} with the affected rows replaced.
#' @keywords internal
.mc_ci_pi_cells <- function(object, out, est_pi, se, level) {
  K <- object$K
  s <- K - 1L
  vb <- object$validation
  if (length(est_pi) != K * s) return(out)
  dw <- vb$d * vb$w_v
  cls <- factor(vb$z, levels = seq_len(K) - 1L)
  tot <- as.numeric(tapply(dw, cls, sum))
  n_kish <- tot^2 / as.numeric(tapply(vb$d^2 * vb$w_v, cls, sum))
  n_cell <- rep(n_kish, each = s)            # free cells are column-major
  a <- (1 - level) / 2
  dirichlet <- identical(object$shrinkage$estimator, "dirichlet")
  if (dirichlet) {
    # the audit's design-weighted column shares, on the effective scale
    cell <- tapply(dw, list(factor(vb$proxy, levels = seq_len(K) - 1L), cls),
                   sum)
    cell[is.na(cell)] <- 0
    share <- as.numeric(sweep(cell, 2L, tot, "/")[-1L, , drop = FALSE])
    al <- object$shrinkage$c / K
    x <- n_cell * share
    ok <- is.finite(n_cell) & n_cell > 0
    out[ok, 1L] <- stats::qbeta(a, x[ok] + al, n_cell[ok] - x[ok] + s * al)
    out[ok, 2L] <- stats::qbeta(1 - a, x[ok] + al, n_cell[ok] - x[ok] + s * al)
    return(out)
  }
  edge <- which(is.finite(est_pi) & is.finite(n_cell) & n_cell > 0 &
                  (est_pi <= 0 | est_pi >= 1) & (!is.finite(se) | se <= 0))
  for (k in edge) {
    x <- n_cell[k] * min(max(est_pi[k], 0), 1)
    out[k, 1L] <- if (x <= 0) 0 else stats::qbeta(a, x, n_cell[k] - x + 1)
    out[k, 2L] <- if (x >= n_cell[k]) 1 else
      stats::qbeta(1 - a, x + 1, n_cell[k] - x)
  }
  out
}

#' Cell layout of the prevalence of an estimate
#'
#' @param object An \code{"mc_estimate"} object.
#' @return \code{NULL} for a prevalence model with continuous covariates,
#'   otherwise a list with \code{main} and \code{v} (cell indicators of the
#'   main-study and validation rows; \code{NULL} when not available),
#'   \code{labels} (\code{NULL} for a single cell) and \code{Pc} (K x
#'   cells: the estimated prevalence).
#' @keywords internal
.mc_ci_cells <- function(object) {
  K <- object$K
  par <- object$map(object$eta)
  n_m <- length(object$z_hat)
  n_v <- object$validation$n
  if (!isTRUE(object$rowwise)) {
    return(list(main = if (n_m) matrix(1, n_m, 1L),
                v = matrix(1, n_v, 1L), labels = NULL,
                Pc = matrix(object$pi, K, 1L)))
  }
  prev <- object$designs$prev
  if (is.null(prev$cells)) return(NULL)
  Pc <- unclass(par$alpha)
  attr(Pc, "cells") <- NULL
  lab <- prev$cells$labels
  list(main = prev$main, v = prev$v,
       labels = if (ncol(Pc) > 1L) lab, Pc = Pc)
}

# Row names pi[l,cell] (or pi[l]) for every class and cell, cell-major.
.mc_ci_names <- function(K, labels) {
  if (is.null(labels)) return(sprintf("pi[%d]", seq_len(K) - 1L))
  as.vector(outer(seq_len(K) - 1L, labels,
                  function(l, k) sprintf("pi[%d,%s]", l, k)))
}

#' Prevalence intervals from the unconstrained per-cell root
#'
#' @param object An \code{"mc_estimate"} object with
#'   \code{prevalence = "em"} or \code{"inverse"}.
#' @param cells Output of \code{.mc_ci_cells}.
#' @param level Confidence level.
#' @return List with \code{ci} (K x cells rows, cell-major) and
#'   \code{estimate} (the constrained estimates).
#' @keywords internal
.mc_ci_prev_unconstrained <- function(object, cells, level) {
  K <- object$K
  s <- K - 1L
  z_hat <- object$z_hat
  n_m <- length(z_hat)
  nms <- .mc_ci_names(K, cells$labels)
  Pc_hat <- cells$Pc
  q_w <- ncol(Pc_hat)
  if (!n_m)
    stop("confint(): the prevalence intervals need the main-study proxies.",
         call. = FALSE)
  wt <- if (is.null(object$main_weights)) rep(1, n_m) else
    object$main_weights
  W <- cells$main
  vb <- object$validation
  eta <- unname(object$eta)
  i_pi <- object$blocks$Pi
  n_pi <- length(i_pi)
  has_mis <- !is.null(object$misclass$model)
  lik <- function(e_pi) {             # P(Z^ = z^_i | Z = l, x_i), n x K
    e <- eta
    e[i_pi] <- e_pi
    par <- object$map(e)
    if (has_mis) .mc_mis_at(par$beta, object$designs$mis$main, z_hat, K)
    else par$Pi[z_hat + 1L, , drop = FALSE]
  }
  L0 <- lik(eta[i_pi])

  # unconstrained maximum likelihood of each cell (class 0 = 1 - others)
  root <- matrix(NA_real_, K, q_w)
  for (k in seq_len(q_w)) {
    i <- W[, k] == 1
    root[, k] <- .mc_ci_cell_root(L0[i, , drop = FALSE], wt[i],
                                  Pc_hat[, k])
  }
  ok_cell <- colSums(is.na(root)) == 0
  est <- stats::setNames(as.vector(Pc_hat), nms)
  ci <- matrix(NA_real_, K * q_w, 2L, dimnames = list(nms, NULL))
  if (!any(ok_cell)) {
    warning("confint(): the unconstrained prevalence could not be ",
            "computed; prevalence intervals are NA.", call. = FALSE)
    return(list(ci = ci, estimate = est))
  }

  # stacked sandwich over (Pi parameters, free root of every usable cell)
  kk <- which(ok_cell)
  g_rows <- function(e_pi, tt) {
    P <- matrix(0, K, q_w)
    P[-1L, kk] <- tt
    P[1L, kk] <- 1 - colSums(P[-1L, kk, drop = FALSE])
    L <- lik(e_pi)
    Wk <- W[, kk, drop = FALSE]
    Lp <- rowSums(L * (W %*% t(P)))
    G <- (L[, -1L, drop = FALSE] - L[, 1L]) / Lp
    G[rowSums(Wk) == 0, ] <- 0
    out <- matrix(0, n_m, s * length(kk))
    for (j in seq_along(kk))
      out[, (j - 1L) * s + seq_len(s)] <- G * Wk[, j]
    out
  }
  theta <- c(eta[i_pi], as.vector(root[-1L, kk, drop = FALSE]))
  split <- function(th) list(e = th[seq_len(n_pi)],
                             t = matrix(th[-seq_len(n_pi)], s))
  total <- function(th) {
    u <- split(th)
    e <- eta
    e[i_pi] <- u$e
    c(object$score(e)[i_pi], colSums(wt * g_rows(u$e, u$t)))
  }
  A <- .mc_num_jacobian(total, theta)
  r <- object$rows(eta)
  G_m <- cbind(if (is.null(r$m)) matrix(0, n_m, n_pi) else
                 r$m[, i_pi, drop = FALSE],
               g_rows(eta[i_pi], split(theta)$t))
  G_v <- cbind(r$v[, i_pi, drop = FALSE],
               matrix(0, nrow(r$v), s * length(kk)))
  B <- .mc_meat(G_m, G_v, vb, wt, n_m, phase2 = TRUE)
  if (!is.null(object$meat_prior))
    B[seq_len(n_pi), seq_len(n_pi)] <- B[seq_len(n_pi), seq_len(n_pi)] +
      object$meat_prior[i_pi, i_pi]
  Vt <- tryCatch(solve(A, t(solve(A, B))), error = function(e) NULL)
  if (is.null(Vt)) {
    warning("confint(): the stacked Jacobian of the unconstrained ",
            "prevalence is singular; prevalence intervals are NA.",
            call. = FALSE)
    return(list(ci = ci, estimate = est))
  }
  Vt <- Vt[-seq_len(n_pi), -seq_len(n_pi), drop = FALSE]
  z <- stats::qnorm(1 - (1 - level) / 2)
  empty <- character(0)
  for (j in seq_along(kk)) {
    k <- kk[j]
    idx <- (j - 1L) * s + seq_len(s)
    Vk <- Vt[idx, idx, drop = FALSE]
    se <- sqrt(pmax(c(sum(Vk), diag(Vk)), 0))   # class 0: 1 - sum
    lo <- pmax(root[, k] - z * se, 0)
    hi <- pmin(root[, k] + z * se, 1)
    bad <- lo > hi
    lo[bad] <- hi[bad] <- NA
    rows <- (k - 1L) * K + seq_len(K)
    ci[rows, ] <- cbind(lo, hi)
    if (any(bad)) empty <- c(empty, nms[rows][bad])
  }
  if (length(empty))
    warning("confint(): no prevalence in [0, 1] is compatible with the ",
            "main-study proxies at level ", format(level), " for ",
            paste(empty, collapse = ", "), " (the audit's Pi may not hold ",
            "for these units); their intervals are NA.", call. = FALSE)
  if (any(!ok_cell))
    warning("confint(): the unconstrained prevalence has no maximum in ",
            "cell(s) ", paste(if (is.null(cells$labels)) "1" else
                                cells$labels[!ok_cell], collapse = ", "),
            "; their intervals are NA.", call. = FALSE)
  list(ci = ci, estimate = est)
}

#' Unconstrained maximum likelihood of one cell's prevalence
#'
#' Maximises \eqn{\sum_i w_i \log(L_i^\top \pi)} over \eqn{\sum_\ell
#' \pi_\ell = 1} without \eqn{\pi \ge 0}, by Newton steps from the
#' constrained estimate, halved to stay where every \eqn{L_i^\top\pi > 0}.
#' @param L Rows' proxy likelihoods (n x K).
#' @param w Their weights.
#' @param start Constrained estimate.
#' @return The root (length K), or \code{NA} when the Hessian is singular
#'   or Newton fails.
#' @keywords internal
.mc_ci_cell_root <- function(L, w, start) {
  K <- ncol(L)
  D <- L[, -1L, drop = FALSE] - L[, 1L]
  f <- function(t) {
    lp <- drop(L[, 1L] + D %*% t)
    if (any(lp <= 0)) -Inf else sum(w * log(lp))
  }
  t <- start[-1L]
  ft <- f(t)
  if (!is.finite(ft)) return(rep(NA_real_, K))
  for (it in seq_len(200L)) {
    lp <- drop(L[, 1L] + D %*% t)
    g <- colSums(w * D / lp)
    H <- -crossprod(D * (w / lp^2), D)
    step <- tryCatch(-solve(H, g), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) return(rep(NA_real_, K))
    a <- 1
    repeat {
      fn <- f(t + a * step)
      if (is.finite(fn) && fn >= ft - 1e-12 * abs(ft)) break
      a <- a / 2
      if (a < 1e-10) return(rep(NA_real_, K))
    }
    t <- t + a * step
    ft <- fn
    if (max(abs(a * step)) < 1e-12) break
  }
  lp <- drop(L[, 1L] + D %*% t)
  H <- -crossprod(D * (w / lp^2), D)
  if (rcond(H) < 1e-12) return(rep(NA_real_, K))
  unname(c(1 - sum(t), t))
}

#' Clopper-Pearson prevalence intervals for audit shares
#'
#' @inheritParams .mc_ci_prev_unconstrained
#' @keywords internal
.mc_ci_prev_validation <- function(object, cells, level) {
  K <- object$K
  vb <- object$validation
  nms <- .mc_ci_names(K, cells$labels)
  Pc <- cells$Pc
  q_w <- ncol(Pc)
  Wv <- cells$v
  dw <- vb$d * vb$w_v
  Zv <- outer(vb$z, seq_len(K) - 1L, "==") * 1
  Dk <- colSums(Wv * dw)
  ph <- t(crossprod(Wv, dw * Zv)) / rep(Dk, each = K)    # K x cells (Hajek)
  # linearisation rows of every share, cell-major
  G_v <- matrix(0, vb$n, K * q_w)
  for (k in seq_len(q_w))
    G_v[, (k - 1L) * K + seq_len(K)] <- vb$d * Wv[, k] *
      (Zv - rep(ph[, k], each = vb$n)) / Dk[k]
  n_m <- length(object$z_hat)
  wt_m <- if (is.null(object$main_weights)) rep(1, n_m) else
    object$main_weights
  v <- pmax(diag(.mc_meat(NULL, G_v, vb, wt_m, n_m, phase2 = TRUE)), 0)
  n_kish <- colSums(Wv * dw)^2 / colSums(Wv * vb$d^2 * vb$w_v)
  p <- as.vector(ph)     # the audit's shares, also under prevalence_prior
  if (vb$estimator == "ht" && !isTRUE(object$rowwise)) {
    # Horvitz-Thompson shares (one cell): the estimate and its sandwich
    ip <- object$blocks$prevalence
    Vp <- object$vcov[ip, ip, drop = FALSE]
    p <- pmin(pmax(as.vector(Pc), 0), 1)
    v <- pmax(c(sum(Vp), diag(Vp)), 0)
  }
  nk <- rep(n_kish, each = K)
  n_eff <- ifelse(p > 0 & p < 1 & v > 0, pmin(p * (1 - p) / v, nk), nk)
  x <- n_eff * p
  a <- (1 - level) / 2
  lo <- ifelse(x <= 0, 0, stats::qbeta(a, x, n_eff - x + 1))
  hi <- ifelse(x >= n_eff, 1, stats::qbeta(1 - a, x + 1, n_eff - x))
  ci <- cbind(lo, hi)
  rownames(ci) <- nms
  list(ci = ci, estimate = stats::setNames(as.vector(Pc), nms))
}
