# ---------------------------------------------------------------------------
# Confidence intervals that respect the range of the outcome (confint(type =
# "inversion")).
#
# In a model whose only covariate is the mc() term, sub, cs and cs_akn solve
# a system that is linear in the class means mu. Its unconstrained root mu~
# is asymptotically normal whether or not a true class mean sits at a bound
# of the range of y, so inverting the Wald test of mu~ gives intervals with
# the nominal coverage at and near the bound:
#   class mean l:  {m in range: (mu~_l - m)^2 <= chi2_1 V_ll},
#   coefficient f(mu) = g(mu_l) - g(mu_0) (or g(mu_0) for the intercept):
#     {f(m): m in range, (mu~ - m)' V^{-1} (mu~ - m) <= chi2_1} on the pair
#     (mu_0, mu_l),
# the image of the 1-df Wald region under f. Wald intervals on the link
# scale and the numerical delta method of the projection undercover near a
# bound (a class mean 0.5 to 2 standard errors inside it).
# ---------------------------------------------------------------------------

#' Test-inversion intervals for the class means and coefficients
#'
#' @param mu Unconstrained class means \eqn{\tilde\mu} (they may lie
#'   outside the range of the outcome).
#' @param V Their K x K covariance.
#' @param family Family of the outcome model (link and range of the mean).
#' @param level Confidence level.
#' @return List with \code{coef} ((K - 1 + 1) x 2: the class coefficients
#'   \eqn{g(\mu_l) - g(\mu_0)}, then the intercept \eqn{g(\mu_0)}) and
#'   \code{means} (K x 2). An interval is \code{NA} when the Wald region
#'   misses the range (the misclassification model does not fit the study).
#' @keywords internal
.mc_inversion_ci <- function(mu, V, family, level = 0.95) {
  fam <- .normalize_family(family)
  rg <- .mc_mean_range(fam)
  g <- function(m) suppressWarnings(fam$linkfun(m))
  K <- length(mu)
  crit <- stats::qchisq(level, 1)
  z <- sqrt(crit)
  se <- sqrt(pmax(diag(V), 0))
  means <- cbind(pmax(mu - z * se, rg[1L]), pmin(mu + z * se, rg[2L]))
  means[means[, 1L] > means[, 2L], ] <- NA_real_
  gsort <- function(a, b) {
    v <- c(g(a), g(b))
    if (anyNA(v)) c(NA_real_, NA_real_) else sort(v)
  }
  coef <- matrix(NA_real_, K, 2L)
  if (!anyNA(means[1L, ])) coef[K, ] <- gsort(means[1L, 1L], means[1L, 2L])
  for (l in seq_len(K - 1L) + 1L) {
    if (anyNA(means[l, ]) || anyNA(means[1L, ])) next
    coef[l - 1L, ] <- .mc_inversion_pair(mu[c(1L, l)],
                                         V[c(1L, l), c(1L, l)], g, rg, crit)
  }
  list(coef = coef, means = means)
}

#' Range of g(mu_l) - g(mu_0) over the Wald region of a pair of class means
#'
#' For each \eqn{\mu_0} the region's slice in \eqn{\mu_l} is an interval
#' (cut to the range); \eqn{g} is monotone, so the extremes of
#' \eqn{g(\mu_l)} are at the ends of the slice and the interval for the
#' coefficient comes from a search over \eqn{\mu_0}.
#' @param m Unconstrained means \code{c(mu_0, mu_l)}.
#' @param V Their 2 x 2 covariance.
#' @param g Link function.
#' @param rg Range of the mean.
#' @param crit Critical value of the chi-squared distribution on 1 df.
#' @return \code{c(lower, upper)}, possibly infinite, or \code{NA}s when the
#'   region misses the range.
#' @keywords internal
.mc_inversion_pair <- function(m, V, g, rg, crit) {
  na <- c(NA_real_, NA_real_)
  if (!all(is.finite(V)) || V[1L, 1L] <= 0) return(na)
  s0 <- sqrt(V[1L, 1L])
  b <- V[2L, 1L] / V[1L, 1L]
  v_c <- max(V[2L, 2L] - V[2L, 1L]^2 / V[1L, 1L], 0)
  slice <- function(u) {
    d2 <- crit - (u - m[1L])^2 / V[1L, 1L]
    if (d2 < 0) return(na)
    r <- sqrt(d2 * v_c)
    ce <- m[2L] + b * (u - m[1L])
    lo <- max(rg[1L], ce - r)
    hi <- min(rg[2L], ce + r)
    if (lo > hi) na else c(lo, hi)
  }
  a0 <- max(rg[1L], m[1L] - sqrt(crit) * s0)
  b0 <- min(rg[2L], m[1L] + sqrt(crit) * s0)
  if (a0 > b0) return(na)
  if (!is.finite(b0)) return(na)
  grid <- seq(a0, b0, length.out = 401L)
  ok <- vapply(grid, function(u) !anyNA(slice(u)), NA)
  if (!any(ok)) return(na)
  # feasible values of mu_0 form an interval: refine its ends
  feas <- function(u) !anyNA(slice(u))
  edge <- function(inside, outside) {
    for (it in seq_len(60L)) {
      mid <- (inside + outside) / 2
      if (feas(mid)) inside <- mid else outside <- mid
    }
    inside
  }
  i <- which(ok)
  lo_u <- if (i[1L] > 1L) edge(grid[i[1L]], grid[i[1L] - 1L]) else grid[1L]
  hi_u <- if (max(i) < length(grid))
    edge(grid[max(i)], grid[max(i) + 1L]) else grid[length(grid)]
  f_ends <- function(u) {
    s <- slice(u)
    if (anyNA(s)) return(c(Inf, -Inf))
    v <- c(g(s), g(c(u, u)))
    e <- v[1:2] - v[3L]
    e[is.nan(e)] <- NA_real_
    range(e, na.rm = TRUE)
  }
  us <- c(lo_u, seq(lo_u, hi_u, length.out = 401L), hi_u)
  fe <- vapply(us, f_ends, numeric(2L))
  refine <- function(row, sgn) {
    k <- if (sgn < 0) which.min(fe[row, ]) else which.max(fe[row, ])
    best <- fe[row, k]
    if (!is.finite(best)) return(best)
    lo <- us[max(1L, k - 1L)]
    hi <- us[min(length(us), k + 1L)]
    if (hi > lo) {
      o <- stats::optimize(function(u) sgn * f_ends(u)[row], c(lo, hi),
                           maximum = TRUE, tol = 1e-10 * max(1, abs(lo)))
      best <- if (sgn < 0) min(best, -o$objective) else max(best, o$objective)
    }
    best
  }
  c(refine(1L, -1), refine(2L, 1))
}

#' Unconstrained class means and their covariance for an mcglm fit
#'
#' From the bounded refit when the method had no root; otherwise from the
#' coefficients and their covariance by the delta method (the estimating
#' equations are linear in the class means, so this is the sandwich of
#' \eqn{\tilde\mu}). With \code{control_mc(variance = "bootstrap")} or
#' \code{"posterior"} the covariance is that of the replicates' unconstrained
#' class means, which stay finite when a replicate's class mean is beyond a
#' bound (the replicate covariance of the coefficients does not).
#' @param object An \code{mcglm} fit.
#' @param method Method name.
#' @return List with \code{ok} and either \code{mu}, \code{V} or
#'   \code{reason}.
#' @keywords internal
.mcglm_inversion_input <- function(object, method) {
  fail <- function(reason) list(ok = FALSE, reason = reason)
  if (!method %in% c("sub", "cs", "cs_akn"))
    return(fail("it is available for 'sub', 'cs' and 'cs_akn' only"))
  if (isTRUE(object$is_multinomial))
    return(fail("it is not available for a multinomial outcome"))
  x <- object$x
  if (is.null(x) || ncol(x) != 1L || any(x[, 1L] != 1))
    return(fail("it needs a model whose only covariate is the mc() term"))
  fam <- .normalize_family(object$family)
  if (all(is.infinite(.mc_mean_range(fam))))
    return(fail("the mean of this family has no bound"))
  b <- object$bound[[method]]
  V_rep <- object$replicates$vcov_means[[method]]
  if (!is.null(V_rep) && !all(is.finite(V_rep)))
    return(fail(paste0("the ", object$replicates$type, " covariance of the ",
                       "unconstrained class means is not available")))
  if (!is.null(b)) {
    if (is.null(V_rep) && !all(is.finite(b$vcov_free)))
      return(fail("the covariance of the unconstrained class means is not available"))
    return(list(ok = TRUE, mu = b$mu_free,
                V = if (is.null(V_rep)) b$vcov_free else V_rep))
  }
  psi <- coef(object, method = method)
  V <- object$vcov[[method]]
  K <- object$K
  if (anyNA(psi) || (is.null(V_rep) && (is.null(V) || !all(is.finite(V)))))
    return(fail(paste0("method '", method, "' has no estimate or covariance")))
  eta <- c(psi[K], psi[K] + psi[seq_len(K - 1L)])
  if (!is.null(V_rep))
    return(list(ok = TRUE, mu = fam$linkinv(eta), V = V_rep))
  d <- fam$mu.eta(eta)
  G <- matrix(0, K, K)   # d mu / d psi, psi = (gamma_1..gamma_{K-1}, alpha)
  G[, K] <- d
  for (l in seq_len(K - 1L)) G[l + 1L, l] <- d[l + 1L]
  list(ok = TRUE, mu = fam$linkinv(eta), V = G %*% V[seq_len(K), seq_len(K)] %*% t(G))
}
