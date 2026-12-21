# ---------------------------------------------------------------------------
# Main study / validation study designs for the regression estimators
# (Yi, Yan, Liao and Spiegelman, 2019, Section 4).
#
# The misclassification nuisance eta comes from estimate_mc() (an
# "mc_estimate" object with design-weighted estimating functions). The
# regression parameter psi solves, over the main-study units,
#
#   external validation:          sum_M w_i U_i(psi, eta) = 0,
#   internal, beta_equation "yi":  sum_{M \ V} w_i U_i + sum_V w_i S_i = 0,
#   internal, "weighted":          sum_M w_i U_i + sum_V w_i d_i (S_i - U_i) = 0,
#
# where U is the method's corrected estimating function, S the score at the
# true category, w main-study frequency weights and d design weights.
# "yi" (eq. 23) needs U to keep mean zero on the rows that were not
# selected into V. That depends on the method: "sub" conditions on
# (Z_hat, x), so selection may depend on them but not on y; "ec" conditions
# on (y, Z_hat, x), so selection may depend on any of them; "cs_akn" is
# unbiased given (y, Z, x), so selection must not depend on the proxy
# (among the rows left out of a proxy-stratified audit, P(Z_hat | Z) is no
# longer Pi). "weighted" is unbiased for any known inclusion probabilities,
# whatever U is: its expectation is that of sum_M w_i S_i.
# beta_equation = "auto" uses "yi" only for designs known to satisfy the
# method's condition (see .mcglm_beta_equation()).
#
# Inference stacks theta = (psi, eta):
#   Var(theta_hat) = A^{-1} B A^{-T},  A = sum_u w_u d g_u / d theta',
# with B from .mc_meat() (validation rows merged into their main unit for
# internal designs, with the two-phase variance of a fixed number of
# audited units per stratum when the design weights are N_h / n_h;
# stratum-centred for stratified external designs).
# ---------------------------------------------------------------------------

# Methods whose misclassification nuisance is estimated from a validation
# sample (rather than supplied) when mcglm(validation = ) is used.
.mcglm_validated_methods <- c("sub", "ec", "il", "cs_akn")

#' Warn when the misclassification model uses variables the prevalence model omits
#'
#' \code{"sub"}, \code{"ec"} and \code{"il"} use
#' \eqn{\Pr(Z = \ell \mid \hat Z_i, v_i) \propto
#' \Pr(\hat Z = \hat z_i \mid Z = \ell, v_i)\, \pi_\ell(v_i)}, and
#' \code{"bca"}, \code{"bcm"} and \code{"cs"} the drift
#' \eqn{p_{01}(v_i)\{1 - \rho(v_i)\}}. When \eqn{v} enters
#' \code{misclass_formula} but not \code{prevalence_formula}, the prevalence
#' ignores \eqn{v}, and these methods are biased if the true category
#' depends on \eqn{v}. \code{"cs_akn"}
#' does not use the prevalence.
#'
#' @param est A row-wise \code{mc_estimate}.
#' @param method Methods requested from \code{mcglm()}.
#' @return \code{NULL}, invisibly; warns when a method that uses the
#'   prevalence is requested and a variable is missing.
#' @keywords internal
.mcglm_check_prevalence_vars <- function(est, method) {
  mis <- est$designs$mis$formula
  if (is.null(mis)) return(invisible(NULL))
  missing_v <- setdiff(all.vars(mis), all.vars(est$designs$prev$formula))
  uses <- intersect(method, c("sub", "ec", "il", "bca", "bcm", "cs"))
  if (length(missing_v) && length(uses))
    warning("misclass_formula uses ",
            paste0("'", missing_v, "'", collapse = ", "),
            " but prevalence_formula does not: method(s) ",
            paste(uses, collapse = ", "), " then use a prevalence that ",
            "ignores ", if (length(missing_v) > 1L) "them" else "it",
            " and are biased if the true category depends on ",
            if (length(missing_v) > 1L) "them" else "it",
            ". Add ", paste(missing_v, collapse = ", "),
            " to prevalence_formula ('cs_akn' does not use the prevalence).",
            call. = FALSE)
  invisible(NULL)
}

#' Score at the true category for internal validation rows
#'
#' @return List with \code{U} (rows \eqn{\xi_i\{Y_i - \mu(\psi^\top\xi_i)\}})
#'   and \code{xi}, \code{mud} for the Jacobian.
#' @keywords internal
.mcglm_true_parts <- function(psi, y, z, x, K, fam) {
  xi  <- .mcglm_build_xi_hat(z, x, K)
  eta <- as.numeric(xi %*% psi)
  list(U = xi * (y - fam$linkinv(eta)), xi = xi, mud = fam$mu.eta(eta))
}

#' Sum-scale Jacobian of the true-score rows
#' @keywords internal
.mcglm_true_jacobian <- function(parts, w) {
  -crossprod(parts$xi * (w * parts$mud), parts$xi)
}

#' Row-specific probabilities for the main study
#'
#' Adds to the parameters returned by an estimate's \code{map()}:
#' \code{Wi} (n x K, \eqn{\Pr(Z = \ell \mid \hat Z_i, x_i)}): the proxy's
#' row of the predictive matrix for constant probabilities, otherwise
#' \eqn{L_{i\ell}\pi_\ell(x_i) / \sum_m L_{im}\pi_m(x_i)} with
#' \eqn{L_{i\ell} = \Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)}. With a
#' prevalence or misclassification model it also adds \code{P} (n x K
#' prevalences) and, for K = 2, the per-row \code{p01_i}, \code{p10_i} and
#' \code{rho_i}; for K > 2, \code{Pi_i}: the n x K x K array of per-row
#' misclassification matrices, or the constant \eqn{\Pi} without a
#' misclassification model.
#' @param par Output of \code{est$map(eta)}.
#' @param z_hat Main-study proxy codes.
#' @param est The \code{"mc_estimate"} object (its main-study designs).
#' @keywords internal
.mc_with_rows <- function(par, z_hat, est) {
  if (!isTRUE(est$rowwise)) {
    par$Wi <- par$W[z_hat + 1L, , drop = FALSE]
    return(par)
  }
  K <- est$K
  n <- length(z_hat)
  par$P <- .mc_prev_probs(par$alpha, est$designs$prev$main)
  L <- if (is.null(par$beta)) par$Pi[z_hat + 1L, , drop = FALSE] else
    .mc_mis_at(par$beta, est$designs$mis$main, z_hat, K)
  joint <- L * par$P
  par$Wi <- joint / rowSums(joint)
  if (K == 2L) {
    if (is.null(par$beta)) {
      par$p01_i <- rep(par$Pi[2L, 1L], n)
      par$p10_i <- rep(par$Pi[1L, 2L], n)
    } else {
      V <- est$designs$mis$main
      par$p01_i <- .mc_mis_probs(par$beta[[1L]], V, 0L, K)[, 2L]
      par$p10_i <- .mc_mis_probs(par$beta[[2L]], V, 1L, K)[, 1L]
    }
    par$rho_i <- par$P[, 2L]
  } else {
    par$Pi_i <- if (is.null(par$beta)) par$Pi else
      .mc_mis_array(par$beta, est$designs$mis$main, K)
  }
  par
}

#' Complete the main-study designs of an estimate
#'
#' An estimate built from an external audit without the main-study data has
#' no main-study model matrices; they are built here from \code{data}
#' (or, for an intercept-only design, from the number of rows). Called for
#' estimates with a misclassification or prevalence model.
#' @keywords internal
.mc_complete_designs <- function(est, data, n) {
  what <- c(prev = "prevalence_formula", mis = "misclass_formula")
  for (nm in names(what)) {
    d <- est$designs[[nm]]
    if (is.null(d) || !is.null(d$main)) next
    x <- .mc_model_design(d$formula, data, what[[nm]], n = n,
                          terms = d$terms, xlevels = d$xlevels)
    est$designs[[nm]]$main <- if (is.null(d$cells)) x$x else
      .mc_cell_indicator(d$cells, x)
  }
  est
}

#' Drift rows of "cs", "bca" and "bcm" for estimated probabilities
#'
#' The binary drift with per-row \eqn{c_{1i} = p_{01i}(1 - \rho_i)} and
#' \eqn{c_{2i} = c_{1i} - p_{10i}\rho_i} when the estimate has a prevalence
#' or misclassification model (K = 2), the multicategory drift with per-row
#' \eqn{(\Pi_i, \pi_i)} for K > 2, and with the constant \eqn{(\Pi, \pi)}
#' otherwise.
#' @keywords internal
.mcglm_drift_par <- function(b, x, K, linkinv, par) {
  if (!is.null(par$rho_i)) {
    c1 <- par$p01_i * (1 - par$rho_i)
    return(.mcglm_compute_m_bin(b, x, linkinv, c1, c1 - par$p10_i * par$rho_i))
  }
  if (!is.null(par$Pi_i))
    return(.mcglm_compute_m_multi(b, x, K, linkinv, par$Pi_i, par$P))
  .mcglm_compute_m_multi(b, x, K, linkinv, par$Pi, par$pi)
}

#' Check that an estimate object belongs to the main study being fitted
#' @keywords internal
.mcglm_check_estimate <- function(est, z_hat, K, wt) {
  if (est$K != K)
    stop("The estimate_mc() object has K = ", est$K, " but the model has K = ",
         K, ".", call. = FALSE)
  if (isTRUE(est$rowwise)) {
    for (d in est$designs)
      if (!is.null(d) && nrow(d$main) != length(z_hat))
        stop("The estimate_mc() object's misclassification or prevalence ",
             "model has covariates for ", nrow(d$main), " main-study rows, ",
             "but the model has ", length(z_hat), "; build it with ",
             "estimate_mc(data = <the fitted data>).", call. = FALSE)
  }
  if (isTRUE(est$main_dependent)) {
    if (!identical(as.integer(est$z_hat), as.integer(z_hat)))
      stop("The estimate_mc() object was computed with different main-study ",
           "proxies (internal validation or prevalence = 'em'/'inverse' ",
           "use them); pass the fitted data's z_hat to estimate_mc().",
           call. = FALSE)
    same_w <- if (is.null(est$main_weights)) is.null(wt) || all(wt == 1) else
      !is.null(wt) && isTRUE(all.equal(est$main_weights, wt))
    if (!same_w)
      stop("The estimate_mc() object was computed with different main-study ",
           "weights.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Regression equation used for an internal audit
#'
#' Resolves \code{control_mc(beta_equation = "auto")}. The unweighted
#' \code{"yi"} equation (true-category score on audited rows, corrected
#' score on the others) is chosen only when the audit's design is known to
#' leave the corrected score unbiased on the rows that were not audited:
#' \itemize{
#'   \item \code{yi_selection = "proxy"} (\code{sub}, \code{ec}): a simple
#'     random audit or one stratified by the proxy
#'     (\code{strata = "z_hat"}), without user-supplied weights;
#'   \item \code{yi_selection = "srs"} (\code{cs_akn}, whose corrected
#'     score is biased among the rows left out when selection depends on
#'     the proxy): a simple random audit only.
#' }
#' User-supplied strata or design weights may depend on the response (or on
#' variables outside the model), so they give \code{"weighted"}, which is
#' unbiased for any known inclusion probabilities.
#' @param beq \code{"auto"}, \code{"yi"}, \code{"weighted"} or
#'   \code{"none"}.
#' @param vb Bound validation sample.
#' @param yi_selection Which designs keep the method's \code{"yi"} equation
#'   unbiased (see above).
#' @return The equation to use.
#' @keywords internal
.mcglm_beta_equation <- function(beq, vb, yi_selection = c("proxy", "srs")) {
  if (beq != "auto") return(beq)
  yi_selection <- match.arg(yi_selection)
  strata_type <- if (is.null(vb$strata_type))
    if (is.null(vb$strata)) "none" else "user" else vb$strata_type
  if (isTRUE(vb$user_weights) || strata_type == "user") return("weighted")
  if (strata_type == "z_hat" && yi_selection == "srs") return("weighted")
  "yi"
}

#' Whether an internal audit's inclusion probabilities differ by proxy class
#' @keywords internal
.mcglm_proxy_selected <- function(vb) {
  if (!identical(vb$type, "internal") ||
      !identical(vb$strata_type, "z_hat")) return(FALSE)
  diff(range(vb$d)) > 1e-8 * max(vb$d)
}

#' Fit a corrected estimating equation with estimated misclassification
#'
#' Generic solver and stacked sandwich for a method whose corrected
#' estimating function depends on the misclassification probabilities.
#'
#' @param psi_init Starting values (typically the naive estimate).
#' @param est An \code{"mc_estimate"} object.
#' @param U_fun \code{function(psi, par)} returning the n x p matrix of
#'   corrected estimating-function rows for every main-study row, where
#'   \code{par = est$map(eta)} has \code{Pi}, \code{pi}, \code{W}.
#' @param J_fun \code{function(psi, par, w)}: sum-scale Jacobian of
#'   \code{colSums(w * U_fun(psi, par))} with respect to \code{psi}.
#' @param control A \code{\link{control_mc}} object (\code{beta_equation},
#'   \code{variance}).
#' @param label Method label for messages.
#' @param warn Warn when the solver does not converge (\code{FALSE} for
#'   \code{sub} and \code{cs_akn}, which \code{mcglm()} reports itself).
#' @param psi_fixed Optional point estimate; when given the equation is not
#'   solved and only the stacked sandwich is computed at it (used for
#'   estimators whose point estimate comes from elsewhere).
#' @param beta_equation Optional override of \code{control$beta_equation};
#'   \code{"none"} keeps the corrected score on every row (no true-category
#'   rows), for methods whose estimate does not use the audit's true
#'   categories.
#' @param yi_selection Designs under which the method's unweighted
#'   \code{"yi"} equation is unbiased, for \code{beta_equation = "auto"}
#'   (see \code{.mcglm_beta_equation}).
#' @param true_fun Optional list of \code{U(psi)} (rows for the internal
#'   validation units at their true category) and \code{J(psi, w)} (their
#'   sum-scale Jacobian). Defaults to the canonical GLM score
#'   \eqn{\xi_i\{Y_i - \mu(\psi^\top\xi_i)\}}.
#' @return List with \code{coefficients}, convergence fields, \code{vcov}
#'   (psi block), \code{nuisance}, \code{beta_equation} and \code{rows}
#'   (\code{function(psi, par)}: the estimating-function rows of the main
#'   study, with the true-category rows of an internal audit).
#' @keywords internal
.mcglm_fit_validated <- function(psi_init, est, y, x, z_hat, K, fam,
                                 U_fun, J_fun, wt = NULL,
                                 control = control_mc(), label = "method",
                                 true_fun = NULL, psi_fixed = NULL,
                                 warn = TRUE,
                                 beta_equation = NULL,
                                 yi_selection = "proxy") {
  .mcglm_check_estimate(est, z_hat, K, wt)
  vb  <- est$validation
  n   <- length(y)
  p   <- length(psi_init)
  q   <- length(est$eta)
  wt_m <- if (is.null(wt)) rep(1, n) else wt
  internal <- vb$type == "internal"

  beq <- if (is.null(beta_equation)) control$beta_equation else beta_equation
  beq <- .mcglm_beta_equation(beq, vb, yi_selection)
  if (beq == "none") internal <- FALSE   # no true-category rows
  if (internal) {
    idx <- vb$index
    y_v <- y[idx]
    x_v <- x[idx, , drop = FALSE]
    d_main <- numeric(n)
    d_main[idx] <- vb$d
    w_U <- wt_m
    if (beq == "yi") w_U[idx] <- 0
    if (is.null(true_fun))
      true_fun <- list(
        U = function(psi) .mcglm_true_parts(psi, y_v, vb$z, x_v, K, fam)$U,
        J = function(psi, w)
          .mcglm_true_jacobian(.mcglm_true_parts(psi, y_v, vb$z, x_v, K,
                                                 fam), w))
  }

  psi_rows <- function(psi, par) {
    G <- U_fun(psi, par)
    if (internal) {
      S <- true_fun$U(psi)
      G[idx, ] <- if (beq == "yi") S else
        G[idx, , drop = FALSE] + vb$d * (S - G[idx, , drop = FALSE])
    }
    G
  }
  psi_jac <- function(psi, par) {
    if (!internal) return(J_fun(psi, par, wt_m))
    if (beq == "yi")
      J_fun(psi, par, w_U) + true_fun$J(psi, wt_m[idx])
    else
      J_fun(psi, par, wt_m) - J_fun(psi, par, d_main * wt_m) +
        true_fun$J(psi, vb$d * wt_m[idx])
  }

  par0 <- .mc_with_rows(est$map(est$eta), z_hat, est)
  N <- sum(wt_m)
  if (is.null(psi_fixed)) {
    sol <- nleqslv::nleqslv(
      psi_init,
      function(psi) colSums(wt_m * psi_rows(psi, par0)) / N,
      jac = function(psi) psi_jac(psi, par0) / N,
      control = list(maxit = 500, ftol = 1e-12))
    if (warn && sol$termcd > 2)
      warning(label, " solver did not converge (termcd = ", sol$termcd, ")")
    psi <- sol$x
  } else {
    sol <- list(termcd = NA_integer_, iter = NA_integer_)
    psi <- psi_fixed
  }

  beq_out <- if (vb$type == "internal") beq else NA_character_
  nuisance <- list(eta = est$eta, vcov = est$vcov, Pi = est$Pi,
                   pi_z = est$pi, W = est$W,
                   prevalence = est$prevalence$method,
                   variance = control$variance, beta_equation = beq_out)
  converged <- is.na(sol$termcd) || sol$termcd <= 2
  if (!converged)   # no root: mcglm() reports it (NA or a bounded refit)
    return(list(coefficients = psi, converged = FALSE, termcd = sol$termcd,
                iterations = sol$iter, vcov = matrix(NA_real_, p, p),
                rows = psi_rows, beta_equation = beq_out,
                nuisance = nuisance))

  # Stacked sandwich over (psi, eta).
  A_pp <- psi_jac(psi, par0)
  A_pe <- .mc_num_jacobian(
    function(e) colSums(wt_m * psi_rows(psi, .mc_with_rows(est$map(e), z_hat,
                                                            est))),
    unname(est$eta))
  A <- rbind(cbind(A_pp, A_pe), cbind(matrix(0, q, p), est$A))
  # Rows split into what a unit contributes whether audited or not (the
  # corrected score, G_m) and what its audit adds (G_v: the true-category
  # score replacing the corrected one, and the audit rows of the nuisance
  # equations), so that an internal audit of fixed size per stratum gets
  # its two-phase variance (.mc_meat(phase2 = TRUE)); the sum of the two
  # parts is the unit's row either way.
  r <- est$rows(est$eta)
  U_all <- U_fun(psi, par0)
  v_psi <- matrix(0, vb$n, p)
  if (internal)
    v_psi <- (if (beq == "yi") 1 else vb$d) *
      (true_fun$U(psi) - U_all[idx, , drop = FALSE])
  G_m <- cbind(U_all, if (is.null(r$m)) matrix(0, n, q) else r$m)
  G_v <- cbind(v_psi, r$v)
  B <- .mc_add_prior_meat(.mc_meat(G_m, G_v, vb, wt_m, n, phase2 = TRUE),
                          est, p)

  V_psi <- .mc_sandwich_or_na(
    if (control$variance == "conditional") A_pp else A,
    if (control$variance == "conditional")
      B[seq_len(p), seq_len(p), drop = FALSE] else B,
    label)[seq_len(p), seq_len(p), drop = FALSE]

  list(coefficients = psi, converged = converged, termcd = sol$termcd, iterations = sol$iter, vcov = V_psi,
       rows = psi_rows, beta_equation = beq_out, nuisance = nuisance)
}
