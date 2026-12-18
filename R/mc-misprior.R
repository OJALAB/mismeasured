# ---------------------------------------------------------------------------
# Pseudo-units for a misclassification model (control_mc(misclass_prior = c))
#
# Separation (an error type of a true class that never occurs at one level
# of a covariate) and empty cells (a level with no audited unit of a class)
# send maximum-likelihood logits to infinity or leave them unidentified, and
# the sandwich comes back NA. The prior adds, for every true class l, c
# pseudo-units per coefficient, spread over the distinct covariate patterns
# r of the audit and the main study by their leverage h_r (with factor
# covariates: c per cell), each distributed over the proxy categories as
# the class's constant column T_l (the weighted shares of its audited
# units). The estimate maximises
#   loglik + sum_l u_l c sum_r h_r sum_j T_jl log Pr(Z^ = j | Z = l, v_r),
# a conjugate (Dirichlet-type) penalty: with factor covariates and separate
# slopes each cell's column is (counts + c u_l T_l) / (n + c u_l). u_l is
# the mean weight of the class's audited units, so that a pseudo-unit
# counts as one audited unit. The pseudo-units also enter the meat of the
# sandwich as if they were observed (u_l times the penalty's information):
# a cell that the audit says nothing about keeps the prior's uncertainty
# instead of a variance of zero.
# ---------------------------------------------------------------------------

#' Pseudo-units of a misclassification model
#'
#' @param cprior Pseudo-units per coefficient and true class
#'   (\code{control_mc(misclass_prior = )}).
#' @param V Rows of the misclassification design (audit and, when
#'   available, main study); the distinct rows are the pseudo-units'
#'   covariate patterns.
#' @param z,proxy 0-based true and proxy codes of the audited units.
#' @param wts Their weights.
#' @param K Number of categories.
#' @return \code{NULL} for \code{cprior = 0}, otherwise a list with
#'   \code{c}, \code{V} (distinct patterns), \code{h} (their leverages,
#'   summing to the rank of \code{V}) and \code{Tc} (K x K: column
#'   \eqn{\ell} gives the shares of the proxy codes
#'   \eqn{(\hat z - \ell) \bmod K} among the audited units of class
#'   \eqn{\ell}).
#' @keywords internal
.mc_mis_prior_setup <- function(cprior, V, z, proxy, wts, K) {
  if (is.null(cprior) || !(cprior > 0)) return(NULL)
  Vp <- unique(V)
  qv <- qr(Vp)
  Q <- qr.Q(qv)[, seq_len(qv$rank), drop = FALSE]
  Tc <- vapply(seq_len(K) - 1L, function(l) {
    i <- z == l
    t <- tapply(wts[i], factor((proxy[i] - l) %% K, levels = seq_len(K) - 1L),
                sum)
    t[is.na(t)] <- 0
    as.numeric(t / sum(t))
  }, numeric(K))
  list(c = cprior, V = Vp, h = rowSums(Q^2), Tc = Tc)
}

#' Mean weight of the audited units of each class
#'
#' @param z 0-based true codes of the audit rows.
#' @param row_w Weight of each row in the fitter's estimating equations.
#' @param units Number of units in each row.
#' @param K Number of categories.
#' @keywords internal
.mc_mis_prior_unit <- function(z, row_w, units, K) {
  vapply(seq_len(K) - 1L, function(l) {
    i <- z == l
    if (!any(i)) 1 else sum(row_w[i]) / sum(units[i])
  }, numeric(1))
}

#' Pseudo-units of one true class as data for \code{.mc_mis_fit}
#'
#' @param prior Output of \code{.mc_mis_prior_setup}.
#' @param l True class (0-based).
#' @param u Unit weights from \code{.mc_mis_prior_unit}.
#' @keywords internal
.mc_mis_prior_data <- function(prior, l, u) {
  if (is.null(prior)) return(NULL)
  list(V = prior$V, a = prior$c * prior$h * u[l + 1L],
       T = prior$Tc[, l + 1L])
}

#' Score of the pseudo-units in the free misclassification parameters
#'
#' \eqn{\sum_\ell u_\ell c \sum_r h_r C_\ell^\top \{(T_{c\ell} -
#' \Pr(c \mid \ell, v_r))_{c \ge 1} \otimes v_r\}}, in the layout of
#' \code{.mc_mis_scores}.
#' @param beta List from \code{.mc_mis_beta}.
#' @param prior Output of \code{.mc_mis_prior_setup}.
#' @param con Output of \code{.mc_mis_constraint}.
#' @param K Number of categories.
#' @param u Unit weights from \code{.mc_mis_prior_unit}.
#' @keywords internal
.mc_mis_prior_score <- function(beta, prior, con, K, u) {
  s <- K - 1L
  q <- ncol(prior$V)
  off <- c(0L, cumsum(con$m))
  out <- numeric(off[K + 1L])
  a <- prior$c * prior$h
  for (l in seq_len(K)) {
    C <- con$C[[l]]
    if (!ncol(C)) next
    Pc <- .mc_prev_probs(beta[[l]], prior$V)
    R <- (u[l] * a) * (matrix(prior$Tc[-1L, l], nrow(Pc), s, byrow = TRUE) -
                         Pc[, -1L, drop = FALSE])
    full <- numeric(s * q)
    for (k in seq_len(q))
      full[(k - 1L) * s + seq_len(s)] <- colSums(R * prior$V[, k])
    out[off[l] + seq_len(ncol(C))] <- drop(full %*% C)
  }
  out
}

#' Information of a weighted multinomial logit
#'
#' \eqn{\sum_i a_i (\mathrm{diag}(p_i) - p_i p_i^\top) \otimes d_i d_i^\top}
#' over the non-reference categories, in the layout \eqn{(k - 1)s + j}.
#' @param P n x K probabilities (column 1 the reference).
#' @param a Weights.
#' @param D n x q design.
#' @keywords internal
.mc_logit_info <- function(P, a, D) {
  s <- ncol(P) - 1L
  qd <- ncol(D)
  H <- matrix(0, s * qd, s * qd)
  Pn <- P[, -1L, drop = FALSE]
  for (j in seq_len(s)) for (jj in j:s) {
    v <- -a * Pn[, j] * Pn[, jj]
    if (j == jj) v <- v + a * Pn[, j]
    B <- crossprod(D * v, D)
    ij <- (seq_len(qd) - 1L) * s + j
    ijj <- (seq_len(qd) - 1L) * s + jj
    H[ij, ijj] <- B
    H[ijj, ij] <- t(B)
  }
  H
}

#' Information of the pseudo-units in the free misclassification parameters
#'
#' Minus the Jacobian of \code{.mc_mis_prior_score}; with \code{u^2} in
#' place of \code{u}, the pseudo-units' contribution to the meat.
#' @inheritParams .mc_mis_prior_score
#' @keywords internal
.mc_mis_prior_info <- function(beta, prior, con, K, u) {
  off <- c(0L, cumsum(con$m))
  H <- matrix(0, off[K + 1L], off[K + 1L])
  a <- prior$c * prior$h
  for (l in seq_len(K)) {
    C <- con$C[[l]]
    if (!ncol(C)) next
    Pc <- .mc_prev_probs(beta[[l]], prior$V)
    j <- off[l] + seq_len(ncol(C))
    H[j, j] <- crossprod(C, .mc_logit_info(Pc, u[l] * a, prior$V) %*% C)
  }
  H
}

#' Log-prior of the pseudo-units
#'
#' @inheritParams .mc_mis_prior_score
#' @keywords internal
.mc_mis_prior_loglik <- function(beta, prior, K, u) {
  a <- prior$c * prior$h
  sum(vapply(seq_len(K), function(l) {
    Tl <- prior$Tc[, l]
    pos <- Tl > 0
    Pc <- .mc_prev_probs(beta[[l]], prior$V)[, pos, drop = FALSE]
    u[l] * sum(a * (log(Pc) %*% Tl[pos]))
  }, numeric(1)))
}

#' Add the pseudo-units' meat to a stacked meat
#'
#' @param B Stacked meat.
#' @param est The \code{"mc_estimate"} object.
#' @param offset Number of parameters before the nuisance block.
#' @keywords internal
.mc_add_prior_meat <- function(B, est, offset) {
  Bp <- est$meat_prior
  if (is.null(Bp)) return(B)
  i <- offset + seq_len(nrow(Bp))
  B[i, i] <- B[i, i] + Bp
  B
}
