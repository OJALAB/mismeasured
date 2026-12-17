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
#' @keywords internal
.mc_prevalence_em <- function(p, Pi, maxit = 1000L, tol = 1e-10,
                              boundary_tol = 1e-6) {
  K <- nrow(Pi)
  inv <- tryCatch(as.numeric(solve(Pi, p)), error = function(e) NULL)
  if (!is.null(inv) && all(is.finite(inv)) && all(inv > 0)) {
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
# for K = 2, logit p01(x) and logit p10(x). Both use design matrices built
# from one-sided formulas; fits use nnet::multinom.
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
  list(x = stats::model.matrix(terms, mf), terms = terms, xlevels = xlevels)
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
#' @param alpha (K - 1) x q coefficient matrix.
#' @param w n x q design matrix.
#' @return n x K matrix of \eqn{\Pr(Z = \ell \mid x_i)}.
#' @keywords internal
.mc_prev_probs <- function(alpha, w) {
  eta <- cbind(0, w %*% t(alpha))
  eta <- eta - eta[cbind(seq_len(nrow(eta)), max.col(eta, ties.method = "first"))]
  ex <- exp(eta)
  ex / rowSums(ex)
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
#' Compares multinomial logits of the true category on the non-constant
#' columns of \code{x} and on an intercept only, within the validation
#' sample. Used to warn when the constant-prevalence methods are at risk.
#' @param w Frequency weights of the validation rows (\code{NULL}: one each).
#' @return \code{NULL} when \code{x} has no non-constant column, otherwise
#'   a list with \code{statistic}, \code{df} and \code{p.value}.
#' @keywords internal
.mc_independence_test <- function(z, x, K, w = NULL) {
  keep <- vapply(seq_len(ncol(x)), function(k) length(unique(x[, k])) > 1L,
                 logical(1))
  if (!any(keep)) return(NULL)
  X <- x[, keep, drop = FALSE]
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
.mcglm_covariate_checks <- function(vd, est, x, K, method, labels = NULL,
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
  if (is.null(labels)) labels <- as.character(seq_len(K) - 1L)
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
  if (is.null(tab)) return(NULL)
  rownames(tab) <- NULL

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
    hint <- if (K == 2L) paste0("consider misclass_formula = ", rhs, ".") else
      "misclass_formula is available for K = 2 only."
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
