# ---------------------------------------------------------------------------
# Diagnostics for estimated misclassification matrices
# ---------------------------------------------------------------------------

#' Diagnose an estimated misclassification matrix
#'
#' Reports quantities that signal an unreliable correction: the smallest
#' singular value and condition number of \eqn{\hat\Pi}, the number of
#' validation units per true category, empty cells, the conditioning of the
#' matrix inverted by the AKN corrected score (\code{method = "cs_akn"}),
#' whether the estimated prevalence lies on the boundary, and the classes
#' whose prevalence is fixed at 0 in a cell of a saturated
#' \code{prevalence_formula} (or, without one, with \code{misclass_formula}).
#'
#' For a fit from \code{\link{mcglm}} it adds a range test of the class
#' means implied by the misclassification model (element \code{range}):
#' the linear system \eqn{E\{Y 1(\hat Z = j)\} = \sum_\ell
#' \Pi_{j\ell}\pi_\ell\mu_\ell} solved for the class means \eqn{\mu}
#' without link or covariates, with delta-method standard errors that
#' include the estimation of \eqn{\Pi} and \eqn{\pi} and their covariance
#' with the proxy-class means (an internal audit, or a prevalence estimated
#' from the main study's proxies). A class
#' mean outside the range of the outcome (\eqn{[0, 1]} for binomial
#' outcomes, \eqn{[0, \infty)} for counts) by more than two standard
#' errors means that \eqn{\Pi} does not fit the study (it does not
#' transport from the audit, or the errors are differential); one outside
#' by less is a mean on the boundary within sampling noise. Methods
#' \code{"sub"}, \code{"cs"} and \code{"cs_akn"} have no solution in either
#' case; \code{"ec"} returns the boundary solution.
#'
#' @param object An \code{"mc_estimate"} from \code{\link{estimate_mc}}, or
#'   a fit from \code{\link{mcglm}}.
#' @param kappa_max,sigma_min,min_class_n Thresholds; default to those in
#'   the estimate's \code{\link{control_mc}}.
#' @return An object of class \code{"mc_diagnostics"}; its
#'   \code{problems} element lists the thresholds that are violated, and
#'   for an \code{mcglm} fit \code{range} holds the range test (class,
#'   implied mean, standard error and status \code{"inside"},
#'   \code{"boundary"}, \code{"outside"} or \code{"unidentified"}).
#' @seealso \code{\link{estimate_mc}}
#' @export
diagnose_mc <- function(object,
                        kappa_max = object$control$kappa_max,
                        sigma_min = object$control$sigma_min,
                        min_class_n = object$control$min_class_n) {
  if (inherits(object, "mcglm")) {
    est <- object$mc_estimate
    if (is.null(est)) {
      out <- structure(list(problems = character()), class = "mc_diagnostics")
    } else {
      args <- list(est)
      if (!missing(kappa_max)) args$kappa_max <- kappa_max
      if (!missing(sigma_min)) args$sigma_min <- sigma_min
      if (!missing(min_class_n)) args$min_class_n <- min_class_n
      out <- do.call(diagnose_mc, args)
    }
    if (!isTRUE(object$is_multinomial)) {
      mc <- object$misclass
      out$range <- .mcglm_range_test(
        object$y, object$z_hat, object$K, object$family, object$weights, est,
        mc$Pi, mc$pi_z, mc$p01, mc$p10,
        .mcglm_model_levels(object$z_levels, object$K),
        pi_em = isTRUE(mc$pi_em))
      bad <- out$range$status == "outside"
      if (any(bad))
        out$problems <- c(out$problems, sprintf(
          "implied class mean%s %s outside the range of the outcome beyond sampling noise",
          if (sum(bad) > 1L) "s of" else " of",
          paste0("'", out$range$class[bad], "'", collapse = ", ")))
    }
    return(out)
  }
  if (!inherits(object, "mc_estimate"))
    stop("diagnose_mc() needs an object from estimate_mc() or mcglm().",
         call. = FALSE)
  K  <- object$K
  Pi <- object$Pi
  n_class <- tabulate(object$validation$z + 1L, nbins = K)
  sv <- svd(Pi)$d
  smin <- min(sv)
  kap <- if (smin > 0) max(sv) / smin else Inf
  if (K == 2L) {
    akn <- c(`|1 - p01 - p10|` = abs(1 - Pi[2, 1] - Pi[1, 2]))
  } else {
    Q <- Pi[-1L, -1L, drop = FALSE] - Pi[-1L, 1L]
    akn <- c(`kappa(Q)` = tryCatch(kappa(Q, exact = TRUE),
                                   error = function(e) Inf))
  }
  boundary <- isTRUE(object$prevalence$boundary)

  problems <- character()
  if (smin < sigma_min)
    problems <- c(problems, sprintf("smallest singular value of Pi %.3g < %g",
                                    smin, sigma_min))
  if (kap > kappa_max)
    problems <- c(problems, sprintf(paste0(
      "condition number of Pi %.3g > %g (Wald intervals are unreliable; ",
      "use control_mc(variance = \"bootstrap\") with confint(type = ",
      "\"percentile\"))"), kap, kappa_max))
  if (any(n_class < min_class_n))
    problems <- c(problems, sprintf(
      "true categor%s %s with fewer than %d validation units",
      if (sum(n_class < min_class_n) > 1L) "ies" else "y",
      paste0("'", (if (is.null(object$levels)) seq_len(K) - 1L else
        object$levels)[n_class < min_class_n], "'", collapse = ", "),
      as.integer(min_class_n)))
  if (boundary)
    problems <- c(problems, "estimated prevalence on the boundary (variance unreliable)")

  lev <- if (is.null(object$levels)) as.character(seq_len(K) - 1L) else
    object$levels
  structure(list(n_class = stats::setNames(n_class, lev),
                 zero_cells = sum(Pi == 0), sigma_min = smin, kappa = kap,
                 akn = akn, boundary = boundary,
                 prevalence_zero = object$prevalence$zero,
                 problems = problems),
            class = "mc_diagnostics")
}

#' @export
print.mc_diagnostics <- function(x, ...) {
  cat("Misclassification diagnostics\n")
  if (!is.null(x$sigma_min)) {
    cat(sprintf("  smallest singular value of Pi: %.4g\n", x$sigma_min))
    cat(sprintf("  condition number of Pi:        %.4g\n", x$kappa))
    cat(sprintf("  %s: %.4g\n", names(x$akn), x$akn))
    cat("  validation units per true category:",
        paste(names(x$n_class), x$n_class, sep = "=", collapse = ", "), "\n")
    cat("  empty cells of Pi:", x$zero_cells, "\n")
  }
  if (!is.null(x$prevalence_zero))
    cat("  prevalence fixed at 0:", .mc_format_zero_cells(x$prevalence_zero),
        "\n")
  if (!is.null(x$range)) {
    rg <- attr(x$range, "range")
    cat(sprintf("  class means implied by Pi (identity scale; range of y [%g, %g]):\n",
                rg[1L], rg[2L]))
    tab <- x$range
    tab$mean <- signif(tab$mean, 4L)
    tab$se <- signif(tab$se, 2L)
    print(tab, row.names = FALSE)
  }
  if (length(x$problems)) {
    cat("  Problems:\n")
    for (p in x$problems) cat("   -", p, "\n")
  } else {
    cat("  No problems detected.\n")
  }
  invisible(x)
}

#' Act on diagnostic problems
#' @keywords internal
.mc_on_ill <- function(diag, on_ill) {
  if (!length(diag$problems) || on_ill == "none") return(invisible(NULL))
  if (on_ill == "regularize") on_ill <- "warn"
  msg <- paste0("Estimated misclassification matrix: ",
                paste(diag$problems, collapse = "; "), ".")
  if (on_ill == "error") stop(msg, call. = FALSE)
  warning(msg, call. = FALSE)
  invisible(NULL)
}

#' Range test of the class means implied by the misclassification model
#'
#' Under constant, non-differential misclassification the proxy-class
#' means of the outcome satisfy
#' \eqn{E\{Y 1(\hat Z = j)\} = \sum_\ell \Pi_{j\ell}\pi_\ell\mu_\ell} with
#' \eqn{\mu_\ell = E(Y \mid Z = \ell)}. The test solves this linear system
#' for \eqn{\tilde\mu} (no link, no covariates) and compares it with the
#' range of the mean of the family: \eqn{[0, 1]} for binomial outcomes,
#' \eqn{[0, \infty)} for counts and positive outcomes. A class mean outside
#' the range by more than two standard errors means that \eqn{\Pi} does not
#' fit this study (it does not transport, or the errors are differential);
#' one outside by less is a mean on the boundary within sampling noise.
#' In a class-saturated model \code{sub}, \code{cs} and \code{cs_akn}
#' solve class-mean equations of this kind, and exactly this system when
#' the prevalence is \eqn{\Pi^{-1}} times the proxy shares (otherwise
#' their class means differ slightly from \eqn{\tilde\mu}); they have no
#' root when a class mean is outside the range.
#' @param y,z_hat,w Outcome, 0-based proxy codes and frequency weights.
#' @param K Number of categories.
#' @param Pi,pi Misclassification matrix and prevalence (averages for
#'   covariate-dependent probabilities).
#' @param family Family of the outcome model.
#' @param est Optional \code{"mc_estimate"}; the standard errors then
#'   include its estimation (through the average \eqn{\Pi} and \eqn{\pi}
#'   with a prevalence or misclassification model) and its covariance with
#'   the proxy-class means, see \code{.mc_range_joint_vcov}.
#' @param levels Category labels.
#' @return Data frame with \code{class}, \code{mean}, \code{se} and
#'   \code{status} (\code{"inside"}, \code{"boundary"}, \code{"outside"},
#'   or \code{"unidentified"} when \eqn{\Pi\,\mathrm{diag}(\pi)} is
#'   singular); attribute \code{range}.
#' @keywords internal
.mc_range_test <- function(y, z_hat, K, Pi, pi, family, w = NULL, est = NULL,
                           levels = NULL, pi_em = FALSE) {
  fam <- .normalize_family(family)$family
  range <- if (fam %in% c("binomial", "quasibinomial")) c(0, 1) else
    if (fam %in% c("poisson", "quasipoisson", "Gamma", "inverse.gaussian") ||
        grepl("^Negative Binomial", fam)) c(0, Inf) else c(-Inf, Inf)
  if (is.null(w)) w <- rep(1, length(y))
  N <- sum(w)
  U <- outer(z_hat, 0:(K - 1L), "==") * y
  b <- colSums(w * U) / N
  solve_mu <- function(Pi, pi)
    tryCatch(as.numeric(solve(Pi %*% diag(pi, K), b)),
             error = function(e) rep(NA_real_, K))
  mu <- solve_mu(Pi, pi)
  M_inv <- tryCatch(solve(Pi %*% diag(pi, K)), error = function(e) NULL)
  V <- matrix(NA_real_, K, K)
  if (!is.null(M_inv)) {
    Uc <- sweep(U, 2L, b)
    G_mu <- (Uc %*% t(M_inv)) / N      # influence rows of b on the means
    # pi = Pi^{-1} p_hat from the same proxies (EM inside the simplex):
    # d mu = M^{-1} d b - diag(mu) M^{-1} d p_hat
    h <- if (pi_em && is.null(est)) .mcglm_pi_em_if(z_hat, Pi, w)
    if (!is.null(h))
      G_mu <- G_mu - sweep(h %*% t(Pi) %*% t(M_inv), 2L, mu, "*") / N
    V <- crossprod(G_mu * w, G_mu)
    if (!is.null(est) && all(is.finite(est$vcov))) {
      # with a prevalence or misclassification model, through the average
      # Pi and pi that the test uses
      avg <- if (!isTRUE(est$rowwise)) est$map else function(e)
        .mc_average_par(est$map(e), est$designs, K,
                        w_main = est$main_weights,
                        w_v = est$validation$d * est$validation$w_v)
      J <- .mc_num_jacobian(function(e) {
        par <- avg(e)
        solve_mu(par$Pi, par$pi)
      }, unname(est$eta))
      V_joint <- .mc_range_joint_vcov(G_mu, J, est, w)
      V <- if (is.null(V_joint)) V + J %*% est$vcov %*% t(J) else V_joint
    }
  }
  se <- sqrt(pmax(diag(V), 0))
  status <- ifelse(is.na(mu), "unidentified",
                   ifelse(mu >= range[1L] & mu <= range[2L], "inside",
                          ifelse(mu + 2 * se < range[1L] |
                                   mu - 2 * se > range[2L],
                                 "outside", "boundary")))
  structure(data.frame(class = if (is.null(levels)) as.character(0:(K - 1L))
                       else levels, mean = mu, se = se, status = status,
                       stringsAsFactors = FALSE),
            range = range, estimated = !is.null(est))
}

#' Joint covariance of the implied class means and the estimate
#'
#' The proxy-class means \eqn{b} and the estimated probabilities are not
#' independent when the same units enter both: an internal audit's units are
#' main-study units, and \code{prevalence = "em"} or \code{"inverse"} (or
#' \code{target = "main"}) uses the main-study proxies. The influence rows
#' of the means, \eqn{M^{-1}(U_i - b)/N} for main unit \eqn{i}, are
#' therefore added to \eqn{-J A^{-1} g_u}, the influence of the estimate's
#' estimating-function rows \eqn{g_u} of the main and validation units, and
#' the covariance is their meat (validation rows merged into their main
#' unit for an internal audit). For an external audit whose estimate does
#' not use the main study this equals the sum of the two covariances.
#' @param G_mu n x K influence rows of the proxy-class means.
#' @param J Jacobian of the implied means with respect to \code{est$eta}.
#' @param est The \code{"mc_estimate"} object.
#' @param w Main-study frequency weights.
#' @return The K x K covariance, or \code{NULL} when the estimate's rows do
#'   not belong to these main-study units (the caller then adds the
#'   covariances).
#' @keywords internal
.mc_range_joint_vcov <- function(G_mu, J, est, w) {
  n <- nrow(G_mu)
  vb <- est$validation
  r <- tryCatch(est$rows(est$eta), error = function(e) NULL)
  A_inv <- tryCatch(solve(est$A), error = function(e) NULL)
  if (is.null(r) || is.null(A_inv) || is.null(vb) ||
      nrow(r$v) != vb$n) return(NULL)
  if (!is.null(r$m) && nrow(r$m) != n) return(NULL)
  if (vb$type == "internal" && (is.null(vb$index) || max(vb$index) > n ||
                                length(vb$w_v) != vb$n ||
                                any(vb$w_v != w[vb$index]))) return(NULL)
  L <- -J %*% A_inv                      # K x q
  G_m <- G_mu
  if (!is.null(r$m)) G_m <- G_m + r$m %*% t(L)
  G_v <- r$v %*% t(L)
  V <- .mc_meat(G_m, G_v, vb, w, n, phase2 = TRUE)
  if (!is.null(est$meat_prior)) V <- V + L %*% est$meat_prior %*% t(L)
  if (!all(is.finite(V))) return(NULL)
  V
}

#' Explain a range test in a warning or error
#' @param rt Output of \code{.mc_range_test}.
#' @keywords internal
.mc_range_message <- function(rt) {
  rg <- attr(rt, "range")
  if (any(rt$status == "unidentified"))
    return(paste0("Pi diag(pi) is singular, so the class means are not ",
                  "identified."))
  bad <- rt[rt$status != "inside", , drop = FALSE]
  if (!nrow(bad))
    return(paste0("The class means implied by Pi and the proxy-class means ",
                  "of y are inside the range of the outcome, so the failure ",
                  "has another cause (fitted means at a bound for some ",
                  "covariate values, or misclassification probabilities ",
                  "close to singular for some rows)."))
  side <- ifelse(bad$mean < rg[1L], sprintf("below %g", rg[1L]),
                 sprintf("above %g", rg[2L]))
  desc <- sprintf("class '%s' %.4g (SE %.2g, %s %s)", bad$class, bad$mean,
                  bad$se, side,
                  ifelse(bad$status == "outside", "beyond sampling noise",
                         "within sampling noise"))
  paste0("Implied class means of y (identity scale): ",
         paste(desc, collapse = "; "), ". ",
         if (any(bad$status == "outside"))
           paste0("A mean outside the range beyond sampling noise means ",
                  "that Pi does not fit this study (it does not transport ",
                  "from the audit, or the errors are differential). ")
         else
           paste0("Within sampling noise the true mean may be at or near ",
                  "the bound: the noise of the proxy-class means",
                  if (isTRUE(attr(rt, "estimated")))
                    " or of the estimated Pi (a small or weak audit)",
                  " can push its estimate across. "),
         "method = 'ec' returns the solution on the boundary.")
}

#' Range test from the probabilities given to or estimated by mcglm()
#'
#' Takes \eqn{(\Pi, \pi)} from the estimate (averages for covariate-
#' dependent probabilities) or from the supplied \code{Pi}, or
#' \code{p01}/\code{p10} (means of per-observation rates), and
#' \code{pi_z}; without \code{pi_z}, \eqn{\pi} is the EM prevalence of the
#' main-study proxies, whose variance the standard errors include (also
#' when \code{pi_em} says that \code{pi_z} is that EM prevalence).
#' @return Output of \code{.mc_range_test}, or \code{NULL} when the
#'   probabilities are not available (\code{c1}/\code{c2} only).
#' @keywords internal
.mcglm_range_test <- function(y, z_hat, K, family, wt, est, Pi, pi_z, p01,
                              p10, levels = NULL, pi_em = FALSE) {
  if (!is.null(est))
    return(.mc_range_test(y, z_hat, K, unname(est$Pi), unname(est$pi),
                          family, wt, est = est, levels = levels))
  if (is.null(Pi)) {
    if (K != 2L || is.null(p01) || is.null(p10)) return(NULL)
    a <- mean(p01)
    b <- mean(p10)
    Pi <- matrix(c(1 - a, a, b, 1 - b), 2L)
  }
  Pi <- unname(as.matrix(Pi))
  pi_em <- is.null(pi_z) || isTRUE(pi_em)
  pi <- if (is.null(pi_z)) NULL else if (is.matrix(pi_z)) colMeans(pi_z) else
    if (K == 2L) c(1 - mean(pi_z), mean(pi_z)) else
      if (length(pi_z) == K) as.numeric(pi_z)
  if (is.null(pi)) {
    w <- if (is.null(wt)) rep(1, length(z_hat)) else wt
    p <- vapply(seq_len(K) - 1L, function(j) sum(w[z_hat == j]), 0)
    pi <- .mc_prevalence_em(p / sum(p), Pi)$pi
  }
  .mc_range_test(y, z_hat, K, Pi, pi, family, wt, levels = levels,
                 pi_em = pi_em)
}
