# ---------------------------------------------------------------------------
# Score test of whether the main study agrees with the audit's
# misclassification probabilities (il with control_mc(il_feedback = 0)).
#
# The restricted fit estimates Pi from the audit alone and (psi, pi) from the
# main study given it. The scores of the main-study likelihood with respect
# to the Pi parameters, s = sum_i w_i g_i(theta), are left out of its
# estimating equations; under transport (and a correct outcome model) they
# have mean zero. With A the Jacobian of the estimating equations in use and
# G = ds/dtheta, s ~ sum_i w_i {g_i - G A^{-1} psi_i} - sum_v G A^{-1} psi_v,
# so the influence rows give its covariance, including the audit's sampling
# design. The statistic s' V^+ s is chi-squared on rank(V) degrees of
# freedom. It replaces a Hausman comparison of ec and il, whose difference is
# second order when both use the outcome to classify.
#
# Where it is evaluated. The null hypothesis is that the main study shares
# the audit's Pi, and its fit is the one in which the left-out rows inform
# Pi too (il_feedback = 1). mcglm() evaluates s, G, A and the rows at that
# fit, where s is the left-out rows' share of a Pi score that sums to zero
# with the audit's. Evaluating them at the restricted fit instead puts the
# audit's own noisy Pi into the variance (a Wald-type variance: a rare
# error type that the audit happens to under-count gets a small variance
# and a large score), and the test then rejects too often when the audit
# is small relative to the main study: 13% at the 5% level for K = 3, a
# gaussian outcome, n = 1500 and 400 audited units, 20% for n = 6000,
# against 7% and 9% at the null fit. With fewer than about ten audited
# units of an error type the chi-squared approximation remains rough.
#
# What it can detect. A 0/1 outcome and K proxy categories give the main
# study 2K - 1 free cell probabilities per covariate pattern, which the K
# regression and K - 1 prevalence parameters already use up: Pi is then
# identified only through the audit's prevalence (prevalence =
# "validation") and the functional form of the covariates. The test is
# then conservative (the weakly identified directions count as degrees of
# freedom but contribute little) and has little power against a different
# Pi; a count or continuous outcome identifies Pi through the shape of its
# mixture distribution.
# ---------------------------------------------------------------------------

#' Score test of the transport of the misclassification probabilities
#'
#' @param A Sum-scale Jacobian of the estimating equations at the fit where
#'   the test is evaluated.
#' @param G_m,G_v Their rows for the main study and the external audit.
#' @param vb_meat Validation bookkeeping for \code{.mc_meat}.
#' @param w Main-study weights.
#' @param n Main-study size.
#' @param S n x n_a main-study scores of the misclassification parameters
#'   left out of the restricted fit.
#' @param G_th Sum-scale Jacobian of their sum (n_a x all parameters).
#' @param n_a Number of misclassification parameters.
#' @param K,s Number of classes and \code{K - 1}.
#' @param has_mis Whether a misclassification model is used.
#' @param est The \code{"mc_estimate"} object (for the class labels and
#'   the parameter layout of a misclassification model).
#' @param B_prior Meat of the pseudo-units of
#'   \code{control_mc(misclass_prior = )} on the scale of \code{A}, or
#'   \code{NULL}.
#' @param evaluated \code{"null"} when the arguments come from the fit
#'   under the null hypothesis (the left-out rows inform \eqn{\Pi}),
#'   \code{"restricted"} when they come from the restricted fit.
#' @param binary Whether the outcome is 0/1; the result then carries a
#'   note, and a warning is issued, that the test is conservative and has
#'   little power.
#' @return Object of class \code{"mc_transport"}: \code{statistic},
#'   \code{df}, \code{p_value}, \code{by_class} (the same test for the
#'   parameters of each true class), \code{evaluated} and \code{notes}, or
#'   \code{NULL} when the Jacobian is singular.
#' @keywords internal
.mcglm_il_transport_test <- function(A, G_m, G_v, vb_meat, w, n, S, G_th,
                                     n_a, K, s, has_mis, est,
                                     B_prior = NULL,
                                     evaluated = c("restricted", "null"),
                                     binary = FALSE) {
  evaluated <- match.arg(evaluated)
  s_pi <- colSums(w * S)
  M <- tryCatch(G_th %*% solve(A), error = function(e) NULL)
  if (is.null(M) || !all(is.finite(M))) return(NULL)
  H_m <- S - G_m %*% t(M)
  H_v <- -G_v %*% t(M)
  V <- .mc_meat(H_m, H_v, vb_meat, w, n)
  if (!is.null(B_prior)) V <- V + M %*% B_prior %*% t(M)
  if (!all(is.finite(V))) return(NULL)
  wald <- function(i) {
    Vi <- V[i, i, drop = FALSE]
    e <- eigen((Vi + t(Vi)) / 2, symmetric = TRUE)
    keep <- e$values > 1e-8 * max(e$values, 0)
    if (!any(keep)) return(c(statistic = NA_real_, df = 0, p_value = NA_real_))
    z <- crossprod(e$vectors[, keep, drop = FALSE], s_pi[i])
    stat <- sum(z^2 / e$values[keep])
    c(statistic = stat, df = sum(keep),
      p_value = stats::pchisq(stat, sum(keep), lower.tail = FALSE))
  }
  group <- if (has_mis) rep(seq_len(K), est$misclass$model$constraint$m) else
    rep(seq_len(K), each = s)
  lev <- if (is.null(est$levels)) as.character(seq_len(K) - 1L) else
    as.character(est$levels)
  by_class <- do.call(rbind, lapply(seq_len(K), function(l)
    wald(which(group == l))))
  by_class <- data.frame(class = lev, by_class, row.names = NULL)
  all <- wald(seq_len(n_a))

  notes <- character()
  if (binary)
    notes <- c(notes, paste0(
      "0/1 outcome: the main study identifies Pi only through the class ",
      "prevalences (and the functional form of the covariates), so the ",
      "test is conservative and has little power against a different Pi; ",
      "a large p-value is not evidence that Pi transports"))
  vb <- est$validation
  if (!is.null(vb$z) && !is.null(vb$proxy)) {
    cnt <- tabulate(vb$proxy + 1L + K * vb$z, nbins = K * K)
    off <- cnt[-seq(1L, K * K, by = K + 1L)]
    if (min(off) < 10)
      notes <- c(notes, sprintf(paste0(
        "the rarest error type has %d audited unit%s; with fewer than about ",
        "10 the chi-squared approximation is rough and the test can reject ",
        "too often"), min(off), if (min(off) == 1L) "" else "s"))
  }
  if (evaluated == "restricted")
    notes <- c(notes, paste0(
      "evaluated at the restricted fit (the fit under the null hypothesis ",
      "did not converge); the test rejects too often when the audit is ",
      "small relative to the main study"))
  if (binary)
    warning("il_feedback = 0: with a 0/1 outcome the main study identifies ",
            "the misclassification probabilities only through the class ",
            "prevalences (and the functional form of the covariates). The ",
            "transport score test is then conservative and has little power ",
            "against a different Pi; do not read a large p-value as evidence ",
            "that Pi transports.", call. = FALSE)
  structure(list(statistic = unname(all["statistic"]),
                 df = unname(all["df"]), p_value = unname(all["p_value"]),
                 by_class = by_class, score = s_pi, vcov = V,
                 evaluated = evaluated, notes = notes),
            class = "mc_transport")
}

#' @export
print.mc_transport <- function(x, digits = 4L, ...) {
  cat("Score test of the audit's misclassification probabilities in the ",
      "main study\n", sep = "")
  cat(sprintf("  statistic = %.*g on %d df, p = %s\n", digits, x$statistic,
              as.integer(x$df), format.pval(x$p_value, digits = digits)))
  tab <- x$by_class
  tab$statistic <- signif(tab$statistic, digits)
  tab$p_value <- format.pval(tab$p_value, digits = digits)
  cat("  by true class (errors of that class):\n")
  print(tab, row.names = FALSE)
  for (nt in x$notes)
    cat(strwrap(paste0("Note: ", nt, "."), indent = 2L, exdent = 4L),
        sep = "\n")
  invisible(x)
}
