# ---------------------------------------------------------------------------
# Latent prevalence from proxy frequencies
#
# Given the misclassification matrix Pi and the proxy distribution p, the
# latent prevalence solves p = Pi pi. The maximum-likelihood estimate over
# the simplex is found by the EM (maximum-likelihood label shift) iteration
#   pi_l <- sum_j p_j P(Z = l | Z_hat = j; Pi, pi)
# (Saerens, Latinne and Decaestecker, 2002). It equals Pi^{-1} p whenever
# that lies inside the simplex and otherwise returns the boundary MLE
# instead of clamping.
# ---------------------------------------------------------------------------

#' EM estimate of the latent prevalence
#'
#' @param p Proxy proportions (length K, summing to one).
#' @param Pi K x K column-stochastic misclassification matrix.
#' @param maxit,tol Iteration limit and convergence tolerance (maximum
#'   absolute change in the prevalence).
#' @param boundary_tol Prevalences below this are reported as boundary.
#' @return List with \code{pi}, \code{converged}, \code{iterations} and
#'   \code{boundary}.
#' @details When \eqn{\Pi^{-1} p} is not inside the simplex the MLE can
#'   have zero classes, where EM converges at rate \eqn{1 - \lambda}
#'   (\eqn{\lambda} the Karush-Kuhn-Tucker multiplier), slowly when
#'   \eqn{\Pi^{-1} p} is only slightly negative. The EM result is then
#'   finished by the face solver of \code{.mc_cell_em()} (rows \eqn{\Pi},
#'   weights \eqn{p}), which returns exact zeros, and \code{converged}
#'   reports the KKT conditions.
#' @keywords internal
.mc_prevalence_em <- function(p, Pi, maxit = 1000L, tol = 1e-10,
                              boundary_tol = 1e-6) {
  K <- nrow(Pi)
  inv <- tryCatch(as.numeric(solve(Pi, p)), error = function(e) NULL)
  interior <- !is.null(inv) && all(is.finite(inv)) && all(inv > 0)
  if (interior) {
    pi <- inv / sum(inv)
  } else {
    start <- if (is.null(inv) || any(!is.finite(inv))) rep(1 / K, K) else
      pmax(inv, 0)
    if (sum(start) <= 0) start <- rep(1 / K, K)
    pi <- 0.5 * start / sum(start) + 0.5 / K
  }
  converged <- FALSE
  for (it in seq_len(maxit)) {
    joint <- sweep(Pi, 2, pi, "*")
    marg <- rowSums(joint)
    post <- joint / ifelse(marg > 0, marg, 1)
    pi_new <- colSums(p * post)
    pi_new <- pi_new / sum(pi_new)
    if (max(abs(pi_new - pi)) < tol) {
      pi <- pi_new
      converged <- TRUE
      break
    }
    pi <- pi_new
  }
  if (!interior) {
    pos <- p > 0
    loglik <- function(q) sum(p[pos] * log(drop(Pi %*% q)[pos]))
    face <- tryCatch(.mc_cell_em(Pi, p, boundary_tol), error = function(e) NULL)
    if (!is.null(face) && all(is.finite(face)) &&
        is.finite(loglik(face)) && loglik(face) >= loglik(pi) - 1e-12)
      pi <- face
    # KKT: gradient 1 on the support, at most 1 off it
    g <- colSums(p[pos] * Pi[pos, , drop = FALSE] / drop(Pi %*% pi)[pos])
    S <- pi > 0
    converged <- all(is.finite(g)) && all(abs(g[S] - 1) < 1e-7) &&
      all(g[!S] <= 1 + 1e-7)
  }
  list(pi = pi, converged = converged, iterations = it,
       boundary = any(pi < boundary_tol))
}

# ---------------------------------------------------------------------------
# Covariate-dependent prevalence P(Z = l | x) (Yi et al., 2019, Section 4.3)
# and misclassification P(Z_hat = j | Z = l, x)
#
# The prevalence model is a multinomial logit (binary logit for K = 2) with
# coefficients alpha, a (K - 1) x q matrix (row l: class l against the
# baseline class 0). The misclassification model has one such logit per
# true class l, with the correct classification Z_hat = l as its baseline:
# for K = 2, logit p01(x) and logit p10(x). For K > 2 its slopes are shared
# by the K - 1 logits of a class by default (.mc_mis_constraint). Both use
# design matrices built from one-sided formulas; fits use nnet::multinom
# (stats::glm.fit for shared slopes).
# ---------------------------------------------------------------------------

#' Check a prevalence or misclassification formula
#'
#' @param formula \code{NULL} or a one-sided formula.
#' @param what Argument name for messages.
#' @keywords internal
.mc_check_formula <- function(formula, what) {
  if (is.null(formula)) return(invisible(NULL))
  if (!inherits(formula, "formula") || length(formula) != 2L)
    stop(what, " must be a one-sided formula, e.g. ~ x1 + region.",
         call. = FALSE)
  invisible(NULL)
}

#' Design matrix of a prevalence or misclassification model
#'
#' @param formula One-sided formula, e.g. \code{~ x1 + region}.
#' @param data Data frame (may be \code{NULL} for \code{~ 1} when \code{n}
#'   is given).
#' @param what Argument name for messages.
#' @param n Number of rows of an intercept-only design without data.
#' @param terms,xlevels Terms and factor levels of an earlier design; when
#'   given, \code{data} is coded consistently with it.
#' @return List with \code{x} (model matrix), \code{terms}, \code{xlevels}.
#' @keywords internal
.mc_model_design <- function(formula, data, what = "prevalence_formula",
                             n = NULL, terms = NULL, xlevels = NULL) {
  f <- if (is.null(terms)) formula else terms
  if (is.null(data) && !is.null(n) && !length(all.vars(f)))
    data <- data.frame(.row = seq_len(n))
  if (is.null(data))
    stop(what, " needs the data containing its variables (use the formula ",
         "interface of mcglm(), the data argument of estimate_mc(), and ",
         "validation_sample(data = ) for an external audit).", call. = FALSE)
  if (is.null(terms)) {
    .mc_check_formula(formula, what)
    miss <- setdiff(all.vars(formula), names(data))
    if (length(miss))
      stop(what, ": variable(s) ", paste(miss, collapse = ", "),
           " not found in the data.", call. = FALSE)
    mf <- stats::model.frame(formula, data, na.action = stats::na.fail)
    terms <- stats::terms(mf)
    xlevels <- stats::.getXlevels(terms, mf)
  } else {
    miss <- setdiff(all.vars(terms), names(data))
    if (length(miss))
      stop(what, ": variable(s) ", paste(miss, collapse = ", "),
           " not found in the data (for an external audit, give them in ",
           "validation_sample(data = )).", call. = FALSE)
    mf <- stats::model.frame(terms, data, xlev = xlevels,
                             na.action = stats::na.fail)
  }
  x <- stats::model.matrix(terms, mf)
  list(x = x, terms = terms, xlevels = xlevels,
       cells = .mc_design_cells(mf, xlevels, nrow(x)))
}

#' Cell of each row of a design built from factors only
#'
#' @param mf Model frame.
#' @param xlevels Factor levels of the design.
#' @param n Number of rows.
#' @return \code{NULL} when a variable is not a factor (or character);
#'   otherwise a list with \code{label} (levels joined by ":", "(all)"
#'   without variables) and \code{code} (integer, in the order of the
#'   factor levels) for each row.
#' @keywords internal
.mc_design_cells <- function(mf, xlevels, n) {
  if (!ncol(mf)) return(list(label = rep("(all)", n), code = rep(1L, n)))
  nms <- names(mf)
  if (!all(nms %in% names(xlevels)) ||
      !all(vapply(mf, function(v) is.factor(v) || is.character(v), NA)))
    return(NULL)
  code <- rep(1L, n)
  for (nm in nms) {
    lev <- xlevels[[nm]]
    code <- (code - 1L) * length(lev) + match(as.character(mf[[nm]]), lev)
  }
  list(label = do.call(paste, c(lapply(mf, as.character), sep = ":")),
       code = code)
}

#' Saturated prevalence designs as cell indicators
#'
#' A prevalence formula made of factors whose model matrix has one column
#' per observed combination of their levels (\code{~ region},
#' \code{~ region * sex} with every combination observed, or \code{~ 1})
#' is saturated: the prevalence is a free probability vector in each cell.
#' The model matrices are then replaced by cell indicators, so that
#' \code{.mc_nuisance_model} can estimate the prevalence cell by cell on
#' the probability scale.
#' @param prev Design from \code{.estimate_mc_codes} (\code{main}, \code{v},
#'   \code{cells_main}, \code{cells_v}).
#' @param src Prevalence source: the cells come from the validation rows
#'   (\code{"validation"}) or from the main-study rows (\code{"em"}).
#' @return \code{prev}, with \code{main} and \code{v} replaced by indicator
#'   matrices (columns named by cell) and \code{cells} (labels and the
#'   model-matrix row of each cell) when the design is saturated.
#' @keywords internal
.mc_prev_cell_design <- function(prev, src) {
  use_v <- src == "validation"
  has <- c(main = !is.null(prev$main), v = !is.null(prev$v))
  if (!any(has) || (has["main"] && is.null(prev$cells_main)) ||
      (has["v"] && is.null(prev$cells_v)))
    return(prev)
  x <- rbind(prev$main, prev$v)
  code <- c(prev$cells_main$code, prev$cells_v$code)
  label <- c(prev$cells_main$label, prev$cells_v$label)
  q <- ncol(x)
  first <- which(!duplicated(code))
  if (length(first) != q || qr(x[first, , drop = FALSE])$rank < q)
    return(prev)
  first <- first[order(code[first])]
  codes <- code[first]
  labels <- label[first]
  est <- if (use_v) prev$cells_v else prev$cells_main
  miss <- !codes %in% est$code
  if (any(miss))
    stop("prevalence_formula: cell(s) ",
         paste0("'", labels[miss], "'", collapse = ", "), " have no ",
         if (use_v)
           paste0("validation unit; their prevalence cannot be estimated ",
                  "from the audit (merge the cells, or use ",
                  "control_mc(prevalence = \"em\"))")
         else "main-study row",
         ".", call. = FALSE)
  indicator <- function(cl) {
    if (is.null(cl)) return(NULL)
    m <- outer(match(cl$code, codes), seq_len(q), "==") * 1
    dimnames(m) <- list(NULL, labels)
    m
  }
  prev$main <- indicator(prev$cells_main)
  prev$v <- indicator(prev$cells_v)
  prev$cells <- list(labels = labels, code = codes,
                     x = x[first, , drop = FALSE])
  prev
}

#' Describe the classes fixed at prevalence 0
#'
#' @param zero Data frame with \code{class} and \code{cell}.
#' @return "class 'a' in 'x', class 'b' in 'y'" (without cells for an
#'   intercept-only design).
#' @keywords internal
.mc_format_zero_cells <- function(zero) {
  paste0("class '", zero$class, "'",
         ifelse(zero$cell == "(all)", "", paste0(" in '", zero$cell, "'")),
         collapse = ", ")
}

#' Cell indicators of a model matrix for a saturated prevalence design
#'
#' @param cells \code{cells} element of a prevalence design.
#' @param design Output of \code{.mc_model_design} for new rows.
#' @keywords internal
.mc_cell_indicator <- function(cells, design) {
  k <- match(design$cells$code, cells$code)
  if (is.null(design$cells) || anyNA(k))
    stop("prevalence_formula: the main study has cell(s) ",
         paste0("'", unique(design$cells$label[is.na(k)]), "'",
                collapse = ", "),
         " without validation units; their prevalence cannot be estimated.",
         call. = FALSE)
  m <- outer(k, seq_along(cells$code), "==") * 1
  dimnames(m) <- list(NULL, cells$labels)
  m
}

#' Posterior mode of the prevalence of one cell under a Dirichlet prior
#'
#' EM for \eqn{\max_\pi \sum_i w_i \log \sum_\ell L_{i\ell}\pi_\ell +
#' \sum_\ell a_\ell \log \pi_\ell}: \eqn{\pi \leftarrow (\sum_i w_i
#' p_i(\pi) + a) / (\sum_i w_i + \sum_\ell a_\ell)} with the posterior class
#' probabilities \eqn{p_i}. The objective is concave, so the fixed point is
#' the unique mode; it is positive wherever \eqn{a_\ell > 0}.
#' @param L Rows of \eqn{\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)}
#'   (n x K).
#' @param w Non-negative weights.
#' @param a Pseudo-counts (length K).
#' @return Prevalence vector of length K.
#' @keywords internal
.mc_cell_map_em <- function(L, w, a, maxit = 10000L, tol = 1e-13) {
  keep <- w > 0
  L <- L[keep, , drop = FALSE]
  w <- w[keep]
  K <- ncol(L)
  total <- sum(w) + sum(a)
  p <- (a + 1e-3) / sum(a + 1e-3)
  for (it in seq_len(maxit)) {
    joint <- L * rep(p, each = nrow(L))
    post <- joint / rowSums(joint)
    p_new <- (colSums(w * post) + a) / total
    done <- max(abs(p_new - p)) < tol
    p <- p_new
    if (done) break
  }
  p
}

#' Maximum-likelihood prevalence of one cell with exact zeros
#'
#' Maximises \eqn{\sum_i w_i \log \sum_\ell L_{i\ell}\pi_\ell} over the
#' simplex: EM iterations, then Newton steps on the classes with positive
#' prevalence (the support), dropping classes that reach 0 and adding back
#' classes whose derivative violates the Karush-Kuhn-Tucker conditions.
#' Classes outside the support are returned as exact zeros.
#' @param L Rows of \eqn{\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)}
#'   (n x K).
#' @param w Non-negative weights.
#' @param boundary_tol Prevalences below this are set to 0.
#' @return Prevalence vector of length K.
#' @keywords internal
.mc_cell_em <- function(L, w, boundary_tol = 1e-6) {
  K <- ncol(L)
  keep <- w > 0
  L <- L[keep, , drop = FALSE]
  w <- w[keep] / sum(w[keep])
  grad <- function(pi) colSums(w * L / drop(L %*% pi))
  pi <- rep(1 / K, K)
  for (it in seq_len(500L)) {                 # EM: pi_l <- pi_l g_l
    new <- pi * grad(pi)
    new <- new / sum(new)
    done <- max(abs(new - pi)) < 1e-10
    pi <- new
    if (done) break
  }
  support <- pi >= boundary_tol
  for (outer in seq_len(3L * K)) {
    pi[!support] <- 0
    pi <- pi / sum(pi)
    S <- which(support)
    if (length(S) > 1L) {
      # Newton on the support with pi_S[1] = 1 - sum(pi_S[-1])
      for (it in seq_len(100L)) {
        m <- drop(L %*% pi)
        D <- L[, S[-1L], drop = FALSE] - L[, S[1L]]
        g <- colSums(w * D / m)
        H <- crossprod(D * (w / m^2), D)
        step <- tryCatch(solve(H, g), error = function(e) NULL)
        if (is.null(step)) break
        t <- 1
        repeat {
          cand <- pi
          cand[S[-1L]] <- pi[S[-1L]] + t * step
          cand[S[1L]] <- 1 - sum(cand[S[-1L]])
          if (all(cand[S] > 0) || t < 1e-10) break
          t <- t / 2
        }
        if (any(cand[S] <= 0)) break          # drop below
        pi <- cand
        if (max(abs(t * step)) < 1e-13) break
      }
    }
    low <- support & pi < boundary_tol
    if (any(low) && sum(support) > 1L) {
      support[which(low)[which.min(pi[low])]] <- FALSE
      next
    }
    # KKT: derivative at most 1 (the Lagrange multiplier) off the support
    g <- grad(pi)
    viol <- !support & g > 1 + 1e-8
    if (!any(viol)) break
    add <- which(viol)[which.max(g[viol])]
    support[add] <- TRUE
    pi[add] <- 1e-3
  }
  pi[!support] <- 0
  pi / sum(pi)
}

#' Misclassification probabilities of one true class
#'
#' @param beta (K - 1) x q coefficients of the logit of
#'   \eqn{\Pr(\hat Z = j \mid Z = \ell, x)} against the correct
#'   classification \eqn{\hat Z = \ell}; row \eqn{c} is the proxy category
#'   \eqn{(\ell + c) \bmod K}.
#' @param v n x q design matrix.
#' @param l True class (0-based).
#' @param K Number of categories.
#' @return n x K matrix of \eqn{\Pr(\hat Z = j \mid Z = \ell, x_i)},
#'   columns \eqn{j = 0, \dots, K - 1}.
#' @keywords internal
.mc_mis_probs <- function(beta, v, l, K) {
  P <- .mc_prev_probs(beta, v)       # by code c = (j - l) mod K
  P[, ((seq_len(K) - 1L) - l) %% K + 1L, drop = FALSE]
}

#' Coefficient map of a misclassification model
#'
#' The coefficients of true class \eqn{\ell}, a (K - 1) x q matrix
#' \eqn{\beta_\ell} stored column-major, are \eqn{C_\ell\theta_\ell} for
#' free parameters \eqn{\theta_\ell}. With separate slopes \eqn{C_\ell} is
#' the identity. With shared slopes \eqn{\theta_\ell} holds the K - 1
#' intercepts (one per error type) and then one slope per non-intercept
#' column, common to the K - 1 logits. An error type never seen in the
#' audit is a structural zero: its row of \eqn{\beta_\ell} is dropped from
#' \eqn{C_\ell} and its probability is fixed at 0 (attribute \code{"zero"}
#' of \eqn{\beta_\ell}, used by \code{.mc_prev_probs}).
#' @param cols Column names of the design matrix.
#' @param K Number of categories.
#' @param slopes \code{"separate"} or \code{"shared"}.
#' @param zero Optional list of K logical vectors (length K - 1): the
#'   error types (codes \eqn{1, \dots, K - 1}) fixed at probability 0.
#' @return List with \code{C} (list of K matrices, (K - 1)q x free
#'   parameters of the class), \code{m} (their numbers of columns),
#'   \code{zero}, \code{shared} and \code{icol} (the intercept column).
#' @keywords internal
.mc_mis_constraint <- function(cols, K, slopes = "separate", zero = NULL) {
  s <- K - 1L
  q <- length(cols)
  shared <- slopes == "shared" && s > 1L && !identical(cols, "(Intercept)")
  icol <- NA_integer_
  if (!shared) {
    C0 <- diag(s * q)
  } else {
    icol <- match("(Intercept)", cols)
    if (is.na(icol))
      stop("misclass_slopes = 'shared' needs an intercept in ",
           "misclass_formula; add one or use ",
           "control_mc(misclass_slopes = 'separate').", call. = FALSE)
    C0 <- matrix(0, s * q, s + q - 1L)
    other <- setdiff(seq_len(q), icol)
    for (c in seq_len(s)) {
      C0[(icol - 1L) * s + c, c] <- 1
      for (k in seq_along(other)) C0[(other[k] - 1L) * s + c, s + k] <- 1
    }
  }
  if (is.null(zero)) zero <- rep(list(rep(FALSE, s)), K)
  C <- lapply(zero, function(z) {
    if (!any(z)) return(C0)
    Cz <- C0
    Cz[as.vector(outer(which(z), (seq_len(q) - 1L) * s, "+")), ] <- 0
    Cz[, colSums(Cz != 0) > 0, drop = FALSE]
  })
  list(C = C, m = vapply(C, ncol, integer(1)), zero = zero, shared = shared,
       icol = icol)
}

#' Fit the misclassification model of one true class
#'
#' Separate slopes: a weighted multinomial logit of the proxy code. Shared
#' slopes: the likelihood factorises into a binary logit of being
#' misclassified on the covariates and the constant split of the errors
#' among the other categories, so the fit is a weighted logistic
#' regression plus proportions (intercept of error type \eqn{c}: the
#' logit intercept plus \eqn{\log} of its share). Error types fixed at
#' zero are left out. The weights are scaled to mean 1 for the logit,
#' which leaves its estimating equations unchanged: \code{glm.fit()}'s
#' binomial starting values treat weights as numbers of trials, so large
#' design weights start it at fitted probabilities near 0 and 1, from
#' which it can diverge.
#' @param code Proxy codes \eqn{(\hat z - \ell) \bmod K} (0: correct).
#' @param V Design matrix.
#' @param weights Non-negative weights.
#' @param K Number of categories.
#' @param con Output of \code{.mc_mis_constraint}.
#' @param l True class (0-based).
#' @param prior Optional pseudo-units of the class
#'   (\code{.mc_mis_prior_data}): rows \code{V} with weights \code{a},
#'   spread over the proxy codes as \code{T}; they enter as fractional
#'   observations.
#' @return Free parameters \eqn{\theta_\ell}.
#' @keywords internal
.mc_mis_fit <- function(code, V, weights, K, con, l, prior = NULL) {
  obs <- which(!con$zero[[l + 1L]])     # error types that are modelled
  if (!length(obs)) return(numeric(0))
  keep <- weights > 0 & code %in% c(0L, obs)
  if (!con$shared) {
    lev <- c(0L, obs)
    cd <- match(code[keep], lev) - 1L
    X <- V[keep, , drop = FALSE]
    wt <- weights[keep]
    if (!is.null(prior)) {
      for (k in seq_along(lev)) {
        pw <- prior$a * prior$T[lev[k] + 1L]
        cd <- c(cd, rep(k - 1L, length(pw)))
        X <- rbind(X, prior$V)
        wt <- c(wt, pw)
      }
    }
    return(as.numeric(.mc_multinom(cd, X, wt, length(lev))))
  }
  y <- as.numeric(code[keep] != 0L)
  X <- V[keep, , drop = FALSE]
  wt <- weights[keep]
  share <- vapply(obs, function(c) sum(weights[keep & code == c]),
                  numeric(1))
  if (!is.null(prior)) {
    y <- c(y, rep(1 - prior$T[1L], nrow(prior$V)))
    X <- rbind(X, prior$V)
    wt <- c(wt, prior$a)
    share <- share + sum(prior$a) * prior$T[obs + 1L]
  }
  fit <- suppressWarnings(stats::glm.fit(
    X, y, weights = wt / mean(wt),
    family = stats::quasibinomial(),
    control = stats::glm.control(epsilon = 1e-12, maxit = 100)))
  b <- fit$coefficients
  b[is.na(b)] <- 0
  c(b[con$icol] + log(share / sum(share)), b[-con$icol])
}

#' Expand free parameters of a misclassification model
#'
#' @param theta Free parameters of all K true classes, stacked.
#' @param con Output of \code{.mc_mis_constraint}.
#' @param K Number of categories.
#' @param q Number of design columns.
#' @return List of K (K - 1) x q coefficient matrices, with attribute
#'   \code{"zero"} when some error types are fixed at zero.
#' @keywords internal
.mc_mis_beta <- function(theta, con, K, q) {
  off <- c(0L, cumsum(con$m))
  lapply(seq_len(K), function(l) {
    C <- con$C[[l]]
    b <- matrix(if (ncol(C)) C %*% theta[off[l] + seq_len(ncol(C))] else 0,
                K - 1L, q)
    if (any(con$zero[[l]])) attr(b, "zero") <- con$zero[[l]]
    b
  })
}

#' Score rows of a misclassification model
#'
#' \eqn{\sum_\ell \omega_{i\ell} C_\ell^\top \{(1(c_{i\ell} = c) -
#' \Pr(c \mid \ell, v_i))_{c \ge 1} \otimes v_i\}}, with
#' \eqn{c_{i\ell} = (\hat z_i - \ell) \bmod K}: the score of
#' \eqn{\sum_\ell \omega_{i\ell}\log\Pr(\hat Z = \hat z_i \mid Z = \ell,
#' v_i)} in the free parameters. \code{omega} is the indicator of the true
#' class times the design weight for validation units and the posterior
#' class weights for main-study rows of the induced likelihood.
#' @param beta List from \code{.mc_mis_beta}.
#' @param V n x q design matrix.
#' @param z_hat Proxy codes (0-based).
#' @param omega n x K weights.
#' @param con Output of \code{.mc_mis_constraint}.
#' @param K Number of categories.
#' @return n x \code{sum(con$m)} matrix.
#' @keywords internal
.mc_mis_scores <- function(beta, V, z_hat, omega, con, K) {
  s <- K - 1L
  q <- ncol(V)
  off <- c(0L, cumsum(con$m))
  out <- matrix(0, nrow(V), off[K + 1L])
  for (l in seq_len(K)) {
    i <- which(omega[, l] != 0)
    C <- con$C[[l]]
    if (!length(i) || !ncol(C)) next
    code <- (z_hat[i] - (l - 1L)) %% K
    Pc <- .mc_prev_probs(beta[[l]], V[i, , drop = FALSE])
    R <- omega[i, l] * (outer(code, seq_len(s), "==") -
                          Pc[, -1L, drop = FALSE])
    full <- matrix(0, length(i), s * q)
    for (k in seq_len(q)) full[, (k - 1L) * s + seq_len(s)] <- R * V[i, k]
    out[i, off[l] + seq_len(ncol(C))] <- full %*% C
  }
  out
}

#' Misclassification matrices of every row
#'
#' @param beta List of K coefficient matrices.
#' @param V n x q design matrix.
#' @param K Number of categories.
#' @return n x K x K array of \eqn{\Pr(\hat Z = j \mid Z = \ell, v_i)}
#'   (indices i, j, l).
#' @keywords internal
.mc_mis_array <- function(beta, V, K) {
  out <- array(0, c(nrow(V), K, K))
  for (l in seq_len(K)) out[, , l] <- .mc_mis_probs(beta[[l]], V, l - 1L, K)
  out
}

#' Probability of each row's proxy under every true class
#'
#' @param beta List of K coefficient matrices (see \code{.mc_mis_probs}).
#' @param v n x q design matrix.
#' @param z_hat Proxy codes (0-based).
#' @param K Number of categories.
#' @return n x K matrix of \eqn{\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)}.
#' @keywords internal
.mc_mis_at <- function(beta, v, z_hat, K) {
  n <- length(z_hat)
  out <- matrix(0, n, K)
  for (l in seq_len(K))
    out[, l] <- .mc_mis_probs(beta[[l]], v, l - 1L, K)[cbind(seq_len(n),
                                                            z_hat + 1L)]
  out
}

#' Class probabilities of a prevalence model
#'
#' @param alpha (K - 1) x q coefficient matrix; an attribute \code{"zero"}
#'   (logical, length K - 1) fixes those classes at probability 0. With the
#'   attribute \code{"cells"} (a saturated design), \code{alpha} is instead
#'   the K x q matrix of class probabilities in each cell and \code{w} the
#'   cell indicators.
#' @param w n x q design matrix.
#' @return n x K matrix of \eqn{\Pr(Z = \ell \mid x_i)}.
#' @keywords internal
.mc_prev_probs <- function(alpha, w) {
  if (isTRUE(attr(alpha, "cells")))
    return(w %*% t(unclass(alpha)))
  eta <- cbind(0, w %*% t(alpha))
  zero <- attr(alpha, "zero")     # structural zeros of a misclassification model
  if (!is.null(zero)) eta[, 1L + which(zero)] <- -Inf
  eta <- eta - eta[cbind(seq_len(nrow(eta)), max.col(eta, ties.method = "first"))]
  ex <- exp(eta)
  ex / rowSums(ex)
}

#' Classes of a prevalence logit model without a maximum likelihood estimate
#'
#' A non-saturated prevalence model has no maximum likelihood estimate when
#' a class's fitted probability goes to 0 on some rows, typically because no
#' audited unit of that class has some level of a factor. The logit then
#' runs off to minus infinity, with an arbitrary large coefficient and a
#' meaningless standard error.
#'
#' @param alpha Prevalence logit coefficients, (K - 1) x columns of \code{V}.
#' @param V Model matrix of the rows that inform the model.
#' @param z,w True classes (0-based) and weights of those rows, when they are
#'   audited units (\code{prevalence = "validation"}); \code{NULL} otherwise.
#' @param levels Category labels.
#' @return \code{NULL} if every fitted probability is at least 3e-7,
#'   otherwise a description of the cells: the classes absent from a level
#'   of a factor (indicator columns of \code{V}) when \code{z} is given and
#'   such a level exists, else the coefficients beyond 15 in absolute value.
#' @keywords internal
.mc_prev_no_mle <- function(alpha, V, z = NULL, w = NULL, levels) {
  K <- nrow(alpha) + 1L
  P <- .mc_prev_probs(alpha, V)
  if (!length(P) || min(P) >= 3e-7) return(NULL)
  cols <- colnames(V)
  found <- character(0)
  if (!is.null(z)) {
    ind <- which(cols != "(Intercept)" &
                   apply(V, 2L, function(v) all(v == 0 | v == 1)))
    for (k in ind) {
      on <- V[, k] == 1
      tot <- vapply(seq_len(K) - 1L, function(l) sum(w[on & z == l]),
                    numeric(1))
      for (l in which(tot == 0))
        found <- c(found, sprintf("class '%s' at %s", levels[l], cols[k]))
    }
  }
  if (!length(found)) {
    big <- which(abs(alpha) > 15, arr.ind = TRUE)
    found <- sprintf("class '%s' (coefficient of %s: %.1f)",
                     levels[big[, 1L] + 1L], cols[big[, 2L]], alpha[big])
  }
  if (!length(found)) found <- "some rows"
  paste(found, collapse = ", ")
}

#' Weighted multinomial logit fit with nnet::multinom
#'
#' @param codes 0-based class codes.
#' @param w Design matrix (including any intercept column).
#' @param weights Non-negative weights.
#' @param K Number of classes.
#' @return (K - 1) x q coefficient matrix.
#' @keywords internal
.mc_multinom <- function(codes, w, weights, K) {
  keep <- weights > 0
  response <- factor(codes[keep], levels = seq_len(K) - 1L)
  design <- w[keep, , drop = FALSE]
  wts <- weights[keep]
  fit <- nnet::multinom(response ~ design - 1, weights = wts, trace = FALSE,
                        maxit = 1000L, reltol = 1e-12,
                        MaxNWts = max(1000L, 2L * K * ncol(w)))
  matrix(stats::coef(fit), K - 1L, ncol(w))
}

#' Likelihood-ratio test of independence between Z and covariates
#'
#' Compares multinomial logits of the true category on the non-constant,
#' linearly independent columns of \code{x} and on an intercept only,
#' within the validation sample; the degrees of freedom count those columns
#' (a column that is a linear combination of others adds none). Used to
#' warn when the constant-prevalence methods are at risk.
#' @param w Frequency weights of the validation rows (\code{NULL}: one each).
#' @return \code{NULL} when \code{x} has no non-constant column, otherwise
#'   a list with \code{statistic}, \code{df} and \code{p.value}.
#' @keywords internal
.mc_independence_test <- function(z, x, K, w = NULL) {
  X <- .mc_test_columns(x)
  if (is.null(X)) return(NULL)
  response <- factor(z, levels = seq_len(K) - 1L)
  if (is.null(w)) w <- rep(1, length(z))
  f1 <- nnet::multinom(response ~ X, weights = w, trace = FALSE,
                       maxit = 1000L)
  f0 <- nnet::multinom(response ~ 1, weights = w, trace = FALSE,
                       maxit = 1000L)
  stat <- max(f0$deviance - f1$deviance, 0)
  df <- (K - 1L) * ncol(X)
  list(statistic = stat, df = df,
       p.value = stats::pchisq(stat, df, lower.tail = FALSE))
}

#' Linearly independent non-constant columns of a covariate matrix
#' @keywords internal
.mc_test_columns <- function(x) {
  keep <- vapply(seq_len(ncol(x)), function(k) length(unique(x[, k])) > 1L,
                 logical(1))
  if (!any(keep)) return(NULL)
  X <- x[, keep, drop = FALSE]
  q <- qr(cbind(1, X))
  cols <- setdiff(q$pivot[seq_len(q$rank)], 1L) - 1L
  if (!length(cols)) return(NULL)
  X[, sort(cols), drop = FALSE]
}

#' Likelihood-ratio test of misclassification depending on covariates
#'
#' Within each true class, compares a multinomial logit (binary for two
#' observed proxy categories) of the proxy on the non-constant columns of
#' \code{x} with an intercept-only fit, on the validation rows of that
#' class. The statistics and degrees of freedom are summed over the classes
#' that can be tested; under \eqn{\Pr(\hat Z \mid Z, x) = \Pr(\hat Z \mid Z)}
#' the sum is asymptotically \eqn{\chi^2}. Sampling on the proxy (audits
#' stratified on \eqn{\hat Z}) shifts only the intercepts, so the test is
#' run without design weights.
#' @param z,z_hat True and proxy codes of the validation rows (0-based).
#' @param x Covariates of the validation rows.
#' @param K Number of categories.
#' @param w Frequency weights of the validation rows (\code{NULL}: one
#'   each).
#' @param min_n Smallest number of units (rows counted with their
#'   frequency weights) for a class to be tested.
#' @return \code{NULL} when \code{x} has no non-constant column, otherwise a
#'   data frame with one row per class (\code{part} \code{"p01"},
#'   \code{"p10"} for K = 2 and \code{"z = <code>"} otherwise) and a last
#'   row \code{"all"} with the combined test.
#' @keywords internal
.mc_misclass_test <- function(z, z_hat, x, K, w = NULL, min_n = 10) {
  if (is.null(.mc_test_columns(x))) return(NULL)
  if (is.null(w)) w <- rep(1, length(z))
  part <- if (K == 2L) c("p01", "p10") else sprintf("z = %d", seq_len(K) - 1L)
  rows <- lapply(seq_len(K), function(l) {
    i <- z == l - 1L
    out <- data.frame(check = "misclassification", part = part[l],
                      statistic = NA_real_, df = NA_integer_,
                      p.value = NA_real_, n = sum(w[i]), note = "",
                      stringsAsFactors = FALSE)
    if (sum(w[i]) < min_n) {
      out$note <- sprintf("fewer than %d validation units", min_n)
      return(out)
    }
    response <- droplevels(factor(z_hat[i]))
    if (nlevels(response) < 2L) {
      out$note <- "no misclassified validation units"
      return(out)
    }
    X <- .mc_test_columns(x[i, , drop = FALSE])
    if (is.null(X)) {
      out$note <- "covariates constant within the class"
      return(out)
    }
    wi <- w[i]
    nw <- max(1000L, 2L * nlevels(response) * (ncol(X) + 2L))
    f1 <- nnet::multinom(response ~ X, weights = wi, trace = FALSE,
                         maxit = 1000L, MaxNWts = nw)
    f0 <- nnet::multinom(response ~ 1, weights = wi, trace = FALSE,
                         maxit = 1000L, MaxNWts = nw)
    out$statistic <- max(f0$deviance - f1$deviance, 0)
    out$df <- (nlevels(response) - 1L) * ncol(X)
    out$p.value <- stats::pchisq(out$statistic, out$df, lower.tail = FALSE)
    out
  })
  tab <- do.call(rbind, rows)
  ran <- !is.na(tab$statistic)
  all <- data.frame(check = "misclassification", part = "all",
                    statistic = NA_real_, df = NA_integer_, p.value = NA_real_,
                    n = sum(tab$n[ran]), note = "", stringsAsFactors = FALSE)
  if (any(ran)) {
    all$statistic <- sum(tab$statistic[ran])
    all$df <- sum(tab$df[ran])
    all$p.value <- stats::pchisq(all$statistic, all$df, lower.tail = FALSE)
  } else {
    all$note <- "no class could be tested"
  }
  rbind(tab, all)
}

#' Covariate checks of the constant-probability assumptions
#'
#' Runs, on an internal validation sample, the likelihood-ratio tests of
#' the true category on the covariates (prevalence) and of the proxy on the
#' covariates within each true class (misclassification), for the checks
#' that apply: the prevalence check when a method that assumes a constant
#' prevalence is fitted without a prevalence model, the misclassification
#' check when a corrected method is fitted without a misclassification
#' model.
#' @param vd Bound validation sample.
#' @param est The \code{"mc_estimate"} object.
#' @param x Main-study covariates (without the misclassified variable).
#' @param K Number of categories.
#' @param method Fitted methods.
#' @param labels Category labels in model order.
#' @param z_name Name of the misclassified variable.
#' @param covariates Covariate terms for the suggested formula.
#' @param min_n Smallest number of validation rows per tested class.
#' @return \code{NULL} when no check applies, otherwise a list with
#'   \code{table} (data frame: \code{check}, \code{part}, \code{statistic},
#'   \code{df}, \code{p.value}, \code{n} (validation units),
#'   \code{note}) and \code{messages}
#'   (warnings to issue).
#' @keywords internal
.mcglm_covariate_checks <- function(vd, est, x, K, method, labels,
                                    z_name = "z", covariates = NULL,
                                    min_n = 10) {
  if (vd$type != "internal") return(NULL)
  prev_risk <- intersect(method, c("sub", "ec", "il", "cs", "bca", "bcm"))
  corrected <- setdiff(method, "naive")
  run_prev <- is.null(est$prevalence$model) && length(prev_risk) > 0L
  run_mis <- is.null(est$misclass$model) && length(corrected) > 0L
  if (!run_prev && !run_mis) return(NULL)
  xv <- x[vd$index, , drop = FALSE]
  if (is.null(.mc_test_columns(xv))) return(NULL)
  if (is.null(covariates) || !length(covariates)) {
    cols <- which(vapply(seq_len(ncol(xv)), function(k)
      length(unique(xv[, k])) > 1L, logical(1)))
    nm <- colnames(x)[cols]
    if (is.null(nm)) nm <- rep("", length(cols))
    covariates <- ifelse(nzchar(nm), nm, sprintf("x[, %d]", cols))
  }
  rhs <- paste("~", paste(covariates, collapse = " + "))
  note_row <- function(check, part, note)
    data.frame(check = check, part = part, statistic = NA_real_,
               df = NA_integer_, p.value = NA_real_, n = sum(vd$w_v),
               note = note,
               stringsAsFactors = FALSE)

  if (vd$user_weights) {
    nt <- "not run: the validation sample has design weights"
    tab <- rbind(if (run_prev) note_row("prevalence", "Z ~ x", nt),
                 if (run_mis) note_row("misclassification", "all", nt))
    return(list(table = tab, messages = character()))
  }

  tab <- NULL
  prev_p <- NA_real_
  if (run_prev) {
    it <- .mc_independence_test(vd$z, xv, K, w = vd$w_v)
    if (!is.null(it)) {
      tab <- data.frame(check = "prevalence", part = "Z ~ x",
                        statistic = it$statistic, df = as.integer(it$df),
                        p.value = it$p.value, n = sum(vd$w_v), note = "",
                        stringsAsFactors = FALSE)
      prev_p <- it$p.value
    }
  }
  mis_all <- NULL
  if (run_mis) {
    mt <- .mc_misclass_test(vd$z, vd$proxy, xv, K, w = vd$w_v, min_n = min_n)
    if (!is.null(mt)) {
      if (K > 2L) mt$part[mt$part != "all"] <- paste0("z = ", labels)
      tab <- rbind(tab, mt)
      mis_all <- mt[mt$part == "all", ]
    }
  }
  rownames(tab) <- NULL   # not NULL: xv has a testable column

  fmt <- function(r) sprintf("LR = %.3g, df = %d, p = %s", r$statistic,
                             as.integer(r$df),
                             format.pval(r$p.value, digits = 2))
  messages <- character()
  mis_flag <- !is.null(mis_all) && isTRUE(mis_all$p.value < 0.01)
  if (mis_flag) {
    detail <- ""
    if (K == 2L) {
      cls <- tab[tab$check == "misclassification" & tab$part != "all" &
                   !is.na(tab$p.value), ]
      if (nrow(cls))
        detail <- paste0("; ", paste(sprintf("%s: p = %s", cls$part,
                                             format.pval(cls$p.value,
                                                         digits = 2)),
                                     collapse = ", "))
    }
    hint <- paste0("consider misclass_formula = ", rhs, ".")
    messages <- c(messages, paste0(
      "In the validation sample the misclassification of ", z_name,
      " depends on the covariates (", fmt(mis_all), detail, "). All ",
      "corrected methods assume constant misclassification probabilities; ",
      hint))
  }
  if (isTRUE(prev_p < 0.01)) {
    if (mis_flag && identical(vd$strata_type, "z_hat")) {
      tab$note[tab$check == "prevalence"] <-
        "not interpretable: audit stratified on z_hat and misclassification depends on x"
    } else {
      r <- tab[tab$check == "prevalence", ]
      messages <- c(messages, paste0(
        "In the validation sample the true category of ", z_name, " is ",
        "associated with the covariates (", fmt(r), "). ",
        paste(prev_risk, collapse = "/"),
        if (length(prev_risk) == 1L) " assumes" else " assume",
        " a constant prevalence; consider prevalence_formula = ", rhs,
        " or method = 'cs_akn'."))
    }
  }
  list(table = tab, messages = messages)
}
