# ---------------------------------------------------------------------------
# Score test of whether the main study agrees with the audit's
# misclassification probabilities (il with control_mc(il_feedback = 0)).
#
# The restricted fit estimates Pi from the audit alone and (psi, pi) from the
# main study given it. The scores of the main-study likelihood with respect
# to the Pi parameters, s = sum_i w_i g_i(theta^), are left out of its
# estimating equations; under transport (and a correct outcome model) they
# have mean zero. With A the Jacobian of the restricted equations and
# G = ds/dtheta, s ~ sum_i w_i {g_i - G A^{-1} psi_i} - sum_v G A^{-1} psi_v,
# so the influence rows give its covariance, including the audit's sampling
# design. The statistic s' V^+ s is chi-squared on rank(V) degrees of
# freedom (the main study carries no information on some directions of Pi
# when the outcome says little about the true class; they drop out of the
# rank). It replaces a Hausman comparison of ec and il, whose difference is
# second order when both use the outcome to classify.
# ---------------------------------------------------------------------------

#' Score test of the transport of the misclassification probabilities
#'
#' @param A Sum-scale Jacobian of the restricted estimating equations.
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
#' @return Object of class \code{"mc_transport"}: \code{statistic},
#'   \code{df}, \code{p_value} and \code{by_class} (the same test for the
#'   parameters of each true class), or \code{NULL} when the Jacobian is
#'   singular.
#' @keywords internal
.mcglm_il_transport_test <- function(A, G_m, G_v, vb_meat, w, n, S, G_th,
                                     n_a, K, s, has_mis, est,
                                     B_prior = NULL) {
  s_pi <- colSums(w * S)
  M <- tryCatch(G_th %*% solve(A), error = function(e) NULL)
  if (is.null(M) || !all(is.finite(M))) return(NULL)
  H_m <- S - G_m %*% t(M)
  H_v <- -G_v %*% t(M)
  V <- .mc_meat(H_m, H_v, vb_meat, w, n)
  if (!is.null(B_prior)) V <- V + M %*% B_prior %*% t(M)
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
  structure(list(statistic = unname(all["statistic"]),
                 df = unname(all["df"]), p_value = unname(all["p_value"]),
                 by_class = by_class, score = s_pi, vcov = V),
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
  invisible(x)
}
