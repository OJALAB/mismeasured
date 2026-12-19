# ---------------------------------------------------------------------------
# Shrinkage estimators of the misclassification matrix
#
# With many categories some true classes have few audited units and the
# column proportions C[, l] / n_l are noisy or contain zeros. The
# empirical-Bayes estimator shrinks each column towards a target T:
#   Pi[, l] = (C[, l] + c T[, l]) / (n_l + c),
# the posterior mean under a Dirichlet(c T[, l]) prior. The concentration c
# is fixed or chosen by maximising the Dirichlet-multinomial marginal
# likelihood. The stacked estimating function C_jl + c T_jl - Pi_jl (n_l + c)
# is zero at the estimate.
#
# Inference. With T and c held fixed the estimate would have the variance
# of the column proportions scaled by {n_l / (n_l + c)}^2, which goes to
# zero as c grows although the estimate then equals the target, itself
# estimated from the same audit. The estimate is a smooth function of the
# (weighted) table of counts C -- through the column proportions, the
# target T(C) and the concentration c(C) -- so its influence function is
# the total derivative dPi / dC applied to the units' contributions to C
# (.mc_shrink_influence). The concentration enters through the implicit
# derivative of its score equation; at a bound of its search interval
# (monotone likelihood) it is held fixed. When the target holds exactly the
# concentration is not regular (its estimate is infinite about half the
# time) and the delta method is an approximation.
# ---------------------------------------------------------------------------

#' Shrinkage target for the misclassification matrix
#'
#' @param C K x K (weighted) counts, rows proxy, columns true category.
#' @param target \code{"pooled"}, \code{"main"}, \code{"groups"},
#'   \code{"loglinear"} or \code{"matrix"}.
#' @param main_share Class shares of the main study for \code{"main"}.
#' @param groups Category-to-group map (length K) for \code{"groups"} and
#'   optionally \code{"loglinear"}.
#' @param target_matrix User target (K x K, columns summing to one).
#' @return K x K column-stochastic matrix.
#' @keywords internal
.mc_shrink_target <- function(C, target, groups = NULL, target_matrix = NULL,
                              main_share = NULL) {
  K <- nrow(C)
  N <- sum(C)
  diag_rate <- sum(diag(C)) / N
  if (target == "main") {
    # the pooled target with the accuracy averaged over the main study's
    # classes instead of the audit's: sum_l pi_l C_ll / n_l
    n_l <- colSums(C)
    acc <- ifelse(n_l > 0, diag(C) / pmax(n_l, 1e-300), diag_rate)
    diag_rate <- sum(main_share * acc) / sum(main_share)
    target <- "pooled"
  }
  if (target == "matrix") {
    T <- as.matrix(target_matrix)
    if (!identical(dim(T), c(K, K)) || any(!is.finite(T)) || any(T < 0) ||
        any(abs(colSums(T) - 1) > 1e-8))
      stop("target_matrix must be a K x K matrix with columns summing to one.",
           call. = FALSE)
    return(T)
  }
  if (target == "pooled") {
    T <- matrix((1 - diag_rate) / (K - 1L), K, K)
    diag(T) <- diag_rate
    return(T)
  }
  if (target %in% c("groups", "loglinear") && !is.null(groups)) {
    if (length(groups) != K || anyNA(groups))
      stop("groups must assign each of the K categories to a group.",
           call. = FALSE)
    same <- outer(groups, groups, "==") & !diag(K)
  } else {
    same <- NULL
  }
  if (target == "groups") {
    if (is.null(same))
      stop("target = 'groups' needs control_mc(groups = ).", call. = FALSE)
    other <- !same & !diag(K)
    rate_same <- sum(C[same]) / N
    rate_other <- sum(C[other]) / N
    T <- matrix(0, K, K)
    for (l in seq_len(K)) {
      ns <- sum(same[, l])
      no <- sum(other[, l])
      T[l, l] <- diag_rate
      if (ns) T[same[, l], l] <- rate_same / ns
      if (no) T[other[, l], l] <- rate_other / no
      T[, l] <- T[, l] / sum(T[, l])
    }
    return(T)
  }
  # loglinear: quasi-independence with a diagonal (and same-group) effect
  cells <- expand.grid(j = factor(seq_len(K)), l = factor(seq_len(K)))
  cells$count <- as.numeric(C)
  cells$diag <- as.numeric(cells$j == cells$l)
  form <- count ~ j + l + diag
  if (!is.null(same)) {
    cells$same <- as.numeric(same)
    form <- count ~ j + l + diag + same
  }
  fit <- suppressWarnings(stats::glm(
    form, family = stats::poisson(), data = cells,
    control = stats::glm.control(epsilon = 1e-12, maxit = 100L)))
  T <- matrix(stats::fitted(fit), K, K)
  sweep(T, 2, colSums(T), "/")
}

#' Score of the Dirichlet-multinomial marginal likelihood in log c
#'
#' \eqn{c\,\partial\ell/\partial c} with \eqn{\ell(c) = \sum_\ell
#' \{\log\Gamma(c) - \log\Gamma(n_\ell + c)\} + \sum_{j\ell}
#' \{\log\Gamma(C_{j\ell} + cT_{j\ell}) - \log\Gamma(cT_{j\ell})\}}. Cells
#' with \eqn{T_{j\ell} = 0} carry no information on \eqn{c} and are left
#' out (with a positive count their likelihood is zero for every \eqn{c}).
#' @param C K x K counts.
#' @param T K x K target.
#' @param logc Log concentration.
#' @keywords internal
.mc_shrink_score <- function(C, T, logc) {
  cc <- exp(logc)
  n_l <- colSums(C)
  pos <- T > 0
  a <- cc * T[pos]
  cc * (sum(digamma(cc) - digamma(n_l + cc)) +
          sum(T[pos] * (digamma(C[pos] + a) - digamma(a))))
}

#' Concentration maximising the Dirichlet-multinomial marginal likelihood
#'
#' Maximised over \eqn{c \in [10^{-3}, 10^{6}]}. When the likelihood still
#' increases at the upper bound (the columns vary around the target no more
#' than multinomial sampling explains) the estimate is the bound, i.e.
#' the target itself.
#' @param C K x K counts.
#' @param T K x K target.
#' @param detail Return a list with \code{c} and \code{boundary}
#'   (\code{"none"}, \code{"upper"} or \code{"lower"}) instead of the
#'   number.
#' @keywords internal
.mc_shrink_concentration <- function(C, T, detail = FALSE) {
  n_l <- colSums(C)
  pos <- T > 0
  loglik <- function(logc) {
    cc <- exp(logc)
    a <- cc * T[pos]
    sum(lgamma(cc) - lgamma(n_l + cc)) + sum(lgamma(C[pos] + a) - lgamma(a))
  }
  score <- function(logc) .mc_shrink_score(C, T, logc)
  lo <- log(1e-3)
  hi <- log(1e6)
  opt <- stats::optimize(loglik, c(lo, hi), maximum = TRUE)$maximum
  boundary <- "none"
  s_lo <- score(lo)
  s_hi <- score(hi)
  if (hi - opt < 0.01 && is.finite(s_hi) && s_hi >= 0) {
    opt <- hi
    boundary <- "upper"
  } else if (opt - lo < 0.01 && is.finite(s_lo) && s_lo <= 0) {
    opt <- lo
    boundary <- "lower"
  } else {
    # polish the interior maximum on the score (optimize() stops at about
    # 1e-4 in log c, too coarse for the derivatives of the estimate)
    a <- max(lo, opt - 0.5)
    b <- min(hi, opt + 0.5)
    sa <- score(a)
    sb <- score(b)
    if (is.finite(sa) && is.finite(sb) && sa > 0 && sb < 0)
      opt <- stats::uniroot(score, c(a, b), tol = 1e-12)$root
  }
  if (detail) list(c = exp(opt), boundary = boundary) else exp(opt)
}

#' Shrinkage specification from validation counts
#'
#' @param C K x K counts normalised to the number of validation units.
#' @param control A \code{\link{control_mc}} object.
#' @param z_hat,wt Main-study proxies (0-based) and frequency weights, for
#'   \code{target = "main"}.
#' @return \code{NULL} for \code{estimator = "mle"}, otherwise a list with
#'   \code{c} (concentration), \code{T} (target), \code{target} and
#'   \code{estimator}.
#' @keywords internal
.mc_shrink_setup <- function(C, control, z_hat = NULL, wt = NULL) {
  if (control$estimator == "mle") return(NULL)
  K <- nrow(C)
  main_share <- NULL
  if (control$estimator == "eb" && control$target == "main") {
    if (!length(z_hat))
      stop("target = 'main' needs the main-study proxies: pass z_hat to ",
           "estimate_mc(), or fit with mcglm().", call. = FALSE)
    # main-study class shares: EM from the proxy shares, with Pi shrunk
    # towards the pooled target (column proportions can be empty)
    T0 <- .mc_shrink_target(C, "pooled")
    c0 <- .mc_shrink_concentration(C, T0)
    Pi0 <- (C + c0 * T0) / rep(colSums(C) + c0, each = K)
    w <- if (is.null(wt)) rep(1, length(z_hat)) else wt
    p <- vapply(seq_len(K) - 1L, function(j) sum(w[z_hat == j]), 0)
    main_share <- .mc_prevalence_em(p / sum(p), Pi0)$pi
  }
  c0_main <- if (is.null(main_share)) NULL else c0
  if (control$estimator == "dirichlet") {
    T <- matrix(1 / K, K, K)
    warning("estimator = 'dirichlet' shrinks towards the uniform matrix, ",
            "which is singular; keep alpha small relative to the counts or ",
            "use estimator = 'eb'.", call. = FALSE)
    return(list(c = K * control$alpha, T = T, target = "uniform",
                estimator = "dirichlet"))
  }
  T <- .mc_shrink_target(C, control$target, control$groups,
                         control$target_matrix, main_share = main_share)
  kap <- tryCatch(kappa(T, exact = TRUE), error = function(e) Inf)
  if (!is.finite(kap) || kap > control$kappa_max)
    stop("The shrinkage target (", control$target, ") is ill-conditioned ",
         "(condition number ", signif(kap, 3), "); shrinking towards it ",
         "would make Pi unidentifiable. Use another target.", call. = FALSE)
  cc <- if (identical(control$concentration, "ml"))
    .mc_shrink_concentration(C, T, detail = TRUE) else
      list(c = control$concentration, boundary = "fixed")
  list(c = cc$c, T = T, target = control$target, estimator = "eb",
       main_share = main_share, c_boundary = cc$boundary, c0 = c0_main)
}

#' Derivatives of the empirical-Bayes estimate in the audit's counts
#'
#' The estimate \eqn{\hat\Pi = \{C + c(C)\,T(C)\} / \{n + c(C)\}} depends
#' on the table of counts \eqn{C} through the column proportions, the
#' target and the concentration. Returns the total derivative of its free
#' entries (rows \eqn{j \ge 1}, column-major) with respect to the cells of
#' \eqn{C} and, for \code{target = "main"}, with respect to the main
#' study's proxy counts. The concentration contributes
#' \eqn{(\partial\hat\Pi/\partial\log c)\,(d\log c / dC)} with
#' \eqn{d\log c/dC = -(\partial s/\partial C)/(\partial s/\partial\log c)}
#' from its score \eqn{s} (\code{.mc_shrink_score}); it is held fixed when
#' given by the user or estimated at a bound. With a given target matrix
#' and the concentration at its upper bound the estimate is the target and
#' does not vary with the audit at all: the derivative returned is then
#' that of the unshrunk column proportions (\code{.mc_shrink_at_target}),
#' so that the standard errors are those of the audit's own estimate
#' rather than zero. The pilot concentration of
#' \code{target = "main"} is held fixed. Derivatives are central
#' differences of closed-form functions; cells without units do not matter
#' (no unit contributes to them) and are skipped.
#' @param C K x K counts normalised to the number of validation units.
#' @param shrink Output of \code{.mc_shrink_setup} (\code{estimator = "eb"}).
#' @param control A \code{\link{control_mc}} object.
#' @param P_main Weighted main-study proxy counts (length K) for
#'   \code{target = "main"}.
#' @param penalty_at Optional K x K matrix \eqn{\Pi}. When given, the
#'   derivatives are those of the shrinkage penalty
#'   \eqn{c(C)\{T(C) - \Pi\}} (free entries) at this fixed \eqn{\Pi}
#'   instead of those of the estimate: the dependence on the audit of the
#'   prior that the induced likelihood adds to its \eqn{\Pi} score.
#' @return List with \code{JC} (K(K-1) x K^2) and \code{JP} (K(K-1) x K, or
#'   \code{NULL}).
#' @keywords internal
.mc_shrink_influence <- function(C, shrink, control, P_main = NULL,
                                 penalty_at = NULL) {
  K <- nrow(C)
  main <- identical(control$target, "main")
  at_target <- .mc_shrink_at_target(shrink)
  target_of <- function(Cm, Pm) {
    if (!main)
      return(.mc_shrink_target(Cm, control$target, control$groups,
                               control$target_matrix))
    T0 <- .mc_shrink_target(Cm, "pooled")
    Pi0 <- (Cm + shrink$c0 * T0) / rep(colSums(Cm) + shrink$c0, each = K)
    share <- .mc_prevalence_em(Pm / sum(Pm), Pi0, tol = 1e-13)$pi
    .mc_shrink_target(Cm, "main", main_share = share)
  }
  free <- function(Cm, Pm, logc) {
    cc <- exp(logc)
    if (!is.null(penalty_at))
      return(as.numeric(cc * (target_of(Cm, Pm) - penalty_at)[-1L, ,
                                                             drop = FALSE]))
    if (at_target) cc <- 0
    Pi <- (Cm + cc * target_of(Cm, Pm)) / rep(colSums(Cm) + cc, each = K)
    as.numeric(Pi[-1L, , drop = FALSE])
  }
  score <- function(Cm, Pm, logc) .mc_shrink_score(Cm, target_of(Cm, Pm), logc)
  logc <- log(shrink$c)
  est_c <- identical(shrink$c_boundary, "none")
  dF_dc <- NULL
  if (est_c) {
    h <- 1e-4
    dS_dc <- (score(C, P_main, logc + h) - score(C, P_main, logc - h)) / (2 * h)
    dF_dc <- (free(C, P_main, logc + h) - free(C, P_main, logc - h)) / (2 * h)
    # a maximum has a negative second derivative; otherwise treat c as fixed
    if (!is.finite(dS_dc) || dS_dc >= 0 || any(!is.finite(dF_dc))) est_c <- FALSE
  }
  deriv <- function(fplus, fminus, splus, sminus, h) {
    d <- (fplus - fminus) / (2 * h)
    if (est_c) d <- d - dF_dc * ((splus - sminus) / (2 * h)) / dS_dc
    d
  }
  n_free <- K * (K - 1L)
  JC <- matrix(0, n_free, K * K)
  for (k in which(as.numeric(C) > 0)) {
    h <- 1e-4 * min(1, C[k])
    Cp <- Cm <- C
    Cp[k] <- C[k] + h
    Cm[k] <- C[k] - h
    JC[, k] <- deriv(free(Cp, P_main, logc), free(Cm, P_main, logc),
                     if (est_c) score(Cp, P_main, logc) else 0,
                     if (est_c) score(Cm, P_main, logc) else 0, h)
  }
  JP <- NULL
  if (main) {
    JP <- matrix(0, n_free, K)
    for (k in which(P_main > 0)) {
      h <- 1e-4 * min(1, P_main[k])
      Pp <- Pm <- P_main
      Pp[k] <- P_main[k] + h
      Pm[k] <- P_main[k] - h
      JP[, k] <- deriv(free(C, Pp, logc), free(C, Pm, logc),
                       if (est_c) score(C, Pp, logc) else 0,
                       if (est_c) score(C, Pm, logc) else 0, h)
    }
  }
  JC[!is.finite(JC)] <- 0
  if (!is.null(JP)) JP[!is.finite(JP)] <- 0
  list(JC = JC, JP = JP, c_estimated = est_c)
}

#' Whether an empirical-Bayes estimate is a given target matrix
#'
#' \code{TRUE} for \code{target = "matrix"} with the concentration
#' estimated at its upper bound: the estimate then equals the target, which
#' the audit could not tell from \eqn{\Pi}, and nothing in it varies with
#' the audit. Standard errors of zero would state that \eqn{\Pi} is known;
#' the covariances use the sampling variation of the unshrunk estimate
#' instead (conservative when the target holds).
#' @param shrink The \code{shrinkage} element of an \code{"mc_estimate"}
#'   object, or \code{NULL}.
#' @keywords internal
.mc_shrink_at_target <- function(shrink)
  !is.null(shrink) && identical(shrink$target, "matrix") &&
    identical(shrink$c_boundary, "upper")

#' Estimating-function rows of the empirical-Bayes estimate
#'
#' Rows whose influence \eqn{-A_{\Pi\Pi}^{-1} g_u} is that of the estimate
#' with its target and concentration estimated: for validation unit
#' \eqn{i}, \eqn{g_i = -A_{\Pi\Pi}\,(d\hat\Pi/dC)\,\tilde d_i(e_i -
#' C/n_V)} with \eqn{e_i} the indicator of its cell of the table and
#' \eqn{\tilde d_i} its normalised design weight; for \code{target =
#' "main"} main unit \eqn{i} adds \eqn{-A_{\Pi\Pi}\,(d\hat\Pi/dP)\,(h_i
#' - P/N)} with \eqn{h_i} the indicator of its proxy. They replace the rows
#' \eqn{\tilde d_i 1(Z_i = \ell)\{1(\hat Z_i = j) - \Pi_{j\ell}\}}, which
#' hold the target and the concentration fixed.
#' @param C,shrink,control As in \code{.mc_shrink_influence}.
#' @param vb Bound validation sample.
#' @param d_pi Normalised design weights of the validation units.
#' @param z_hat,wt_m Main-study proxies and frequency weights.
#' @param A_pp Jacobian block of the \eqn{\Pi} equations.
#' @return List with \code{v} (n_V x K(K-1)) and \code{m} (n x K(K-1), or
#'   \code{NULL}).
#' @keywords internal
.mc_shrink_rows <- function(C, shrink, control, vb, d_pi, z_hat, wt_m, A_pp) {
  K <- nrow(C)
  main <- identical(control$target, "main")
  P_main <- NULL
  if (main) {
    Hm <- outer(z_hat, seq_len(K) - 1L, "==") * 1
    P_main <- colSums(wt_m * Hm)
  }
  inf <- .mc_shrink_influence(C, shrink, control, P_main)
  U <- matrix(0, vb$n, K * K)
  U[cbind(seq_len(vb$n), vb$proxy + 1L + K * vb$z)] <- 1
  U <- d_pi * sweep(U, 2L, as.numeric(C) / sum(vb$w_v))
  v <- -(U %*% t(inf$JC)) %*% t(A_pp)
  m <- NULL
  if (main)
    m <- -(sweep(Hm, 2L, P_main / sum(wt_m)) %*% t(inf$JP)) %*% t(A_pp)
  list(v = v, m = m, c_estimated = inf$c_estimated)
}

#' Rows of the shrinkage prior in the induced likelihood
#'
#' \code{method = "il"} adds the penalty \eqn{c\{T - \Pi\}} of the
#' Dirichlet prior to its \eqn{\Pi} score, with the concentration \eqn{c}
#' and the target \eqn{T} of the \code{estimate_mc()} object. With
#' \code{estimator = "eb"} both are functions of the audit's table of
#' counts \eqn{C}, so each audited unit also contributes
#' \eqn{(\partial\,c\{T - \Pi\} / \partial C)\,\tilde d_i(e_i - C/n_V)}
#' to the equations (and, for \code{target = "main"}, each main-study unit
#' the corresponding term in the proxy counts). These rows sum to zero, so
#' the estimate is unchanged; in the sandwich they carry the sampling
#' variation of the target and of the concentration, which the rows of a
#' fixed prior leave out (the standard errors of \eqn{\Pi} then go to
#' zero as \eqn{c} grows).
#' @param est An \code{"mc_estimate"} object.
#' @param Pi K x K matrix at which the penalty is evaluated (the fit's).
#' @param z_hat,wt_m Main-study proxies (0-based) and frequency weights.
#' @return \code{NULL} when nothing is estimated (no shrinkage,
#'   \code{"dirichlet"}, or a given target with a given concentration),
#'   otherwise a list with \code{v} (n_V x K(K-1), rows of the audited
#'   units, to be weighted by their frequency weights) and \code{m}
#'   (n x K(K-1) or \code{NULL}).
#' @keywords internal
.mc_shrink_penalty_rows <- function(est, Pi, z_hat = NULL, wt_m = NULL) {
  sh <- est$shrinkage
  if (is.null(sh) || !identical(sh$estimator, "eb")) return(NULL)
  if (identical(sh$target, "matrix") && identical(sh$c_boundary, "fixed"))
    return(NULL)
  vb <- est$validation
  control <- est$control
  K <- est$K
  d_pi <- vb$d * sum(vb$w_v) / sum(vb$d * vb$w_v)
  Zv <- outer(vb$z, seq_len(K) - 1L, "==") * 1
  Hv <- outer(vb$proxy, seq_len(K) - 1L, "==") * 1
  C <- crossprod(Hv * (d_pi * vb$w_v), Zv)
  main <- identical(control$target, "main")
  P_main <- NULL
  if (main) {
    if (is.null(wt_m)) wt_m <- rep(1, length(z_hat))
    Hm <- outer(z_hat, seq_len(K) - 1L, "==") * 1
    P_main <- colSums(wt_m * Hm)
  }
  inf <- .mc_shrink_influence(C, sh, control, P_main, penalty_at = Pi)
  U <- matrix(0, vb$n, K * K)
  U[cbind(seq_len(vb$n), vb$proxy + 1L + K * vb$z)] <- 1
  U <- d_pi * sweep(U, 2L, as.numeric(C) / sum(vb$w_v))
  list(v = U %*% t(inf$JC),
       m = if (main) sweep(Hm, 2L, P_main / sum(wt_m)) %*% t(inf$JP))
}

#' Shrinkage penalty in the estimating function of the free Pi entries
#'
#' \eqn{c(T_{j\ell} - \Pi_{j\ell})} for \eqn{j \ge 1}, ordered as the free
#' entries (column-major over \eqn{\ell}); zero without shrinkage.
#' @keywords internal
.mc_shrink_penalty <- function(Pi, cc, Tm) {
  if (cc == 0) return(numeric(length(Pi) - ncol(Pi)))
  as.numeric(cc * (Tm[-1L, , drop = FALSE] - Pi[-1L, , drop = FALSE]))
}
