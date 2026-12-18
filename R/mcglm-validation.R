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
# "yi" (eq. 23) needs selection into V to depend on (Z_hat, x) only;
# "weighted" is unbiased for any known inclusion probabilities.
#
# Inference stacks theta = (psi, eta):
#   Var(theta_hat) = A^{-1} B A^{-T},  A = sum_u w_u d g_u / d theta',
# with B from .mc_meat() (validation rows merged into their main unit for
# internal designs; stratum-centred for stratified external designs).
# ---------------------------------------------------------------------------

# Methods whose misclassification nuisance is estimated from a validation
# sample (rather than supplied) when mcglm(validation = ) is used.
.mcglm_validated_methods <- c("sub", "ec", "il", "cs_akn")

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
                                 beta_equation = NULL) {
  .mcglm_check_estimate(est, z_hat, K, wt)
  vb  <- est$validation
  n   <- length(y)
  p   <- length(psi_init)
  q   <- length(est$eta)
  wt_m <- if (is.null(wt)) rep(1, n) else wt
  internal <- vb$type == "internal"

  beq <- if (is.null(beta_equation)) control$beta_equation else beta_equation
  if (beq == "auto") beq <- if (vb$user_weights) "weighted" else "yi"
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
  r <- est$rows(est$eta)
  G_m <- cbind(psi_rows(psi, par0),
               if (is.null(r$m)) matrix(0, n, q) else r$m)
  G_v <- cbind(matrix(0, vb$n, p), r$v)
  B <- .mc_add_prior_meat(.mc_meat(G_m, G_v, vb, wt_m, n), est, p)

  V_psi <- .mc_sandwich_or_na(
    if (control$variance == "conditional") A_pp else A,
    if (control$variance == "conditional")
      B[seq_len(p), seq_len(p), drop = FALSE] else B,
    label)[seq_len(p), seq_len(p), drop = FALSE]

  list(coefficients = psi, converged = converged, termcd = sol$termcd, iterations = sol$iter, vcov = V_psi,
       rows = psi_rows, beta_equation = beq_out, nuisance = nuisance)
}
