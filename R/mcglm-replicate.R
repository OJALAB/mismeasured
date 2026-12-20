# ---------------------------------------------------------------------------
# Replication-based variances for estimated misclassification probabilities
# (control_mc(variance = "bootstrap" / "posterior")).
#
# bootstrap: resample the regression units with replacement (an internal
#   audit's membership travels with its rows, i.e. Poisson sampling of the
#   audit within the main study) and an external audit within its strata;
#   re-estimate the probabilities and refit every corrected method.
#   bootstrap = "frw" (fractional random weights) multiplies the weights
#   instead: Exp(1) draws with mean 1 for the regression units (an internal
#   audit's units carry theirs) and within each stratum of an external
#   audit, so that no replicate loses a class or a stratum.
#   A row with frequency weight w (also a 0/1 row of a grouped binomial
#   response) is w units: its FRW draw is Gamma(w), the sum of w Exp(1)
#   draws, and resampling draws N = sum(w) units, i.e. counts
#   Multinomial(N, w / N) for the rows.
# posterior: for an external audit with a constant prevalence, draw each
#   column of Pi from its Dirichlet posterior (prior c T under shrinkage,
#   Jeffreys 0.5 otherwise) and the prevalence likewise (or by EM / inversion
#   from the main study), refit with the draws treated as known, and combine
#   V = mean_b V_b + (1 + 1/B) Var_b(psi_b)   (Rubin's rule).
#   A Dirichlet draw is a set of independent Gamma draws divided by their
#   sum, and Gamma(count) is a sum of Exp(1) draws, one per audited unit.
#   For an audit with unequal design weights or strata each unit's Exp(1)
#   draw is multiplied by its design weight (a weighted Bayesian bootstrap
#   plus the prior's Gamma draws), scaled to mean 1 within each stratum
#   because the stratum sizes are known. The spread of the draws then
#   follows the design, as the sandwich and the bootstrap do; for a simple
#   random audit it is the Dirichlet posterior.
# ---------------------------------------------------------------------------

#' Evaluate an expression with a temporary seed
#' @keywords internal
.mc_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  force(expr)
}

#' Resample a validation sample along with the main study
#'
#' @param val An \code{"mc_validation"} object.
#' @param idx Resampled main-study row numbers.
#' @return The validation sample of the resampled data.
#' @keywords internal
.mc_resample_validation <- function(val, idx) {
  if (val$type == "internal") {
    pos <- which(idx %in% val$index)
    src <- match(idx[pos], val$index)
    return(validation_sample(val$z[src], index = pos,
                             weights = val$weights[src],
                             strata = if (val$strata_type == "z_hat") "z_hat"
                                      else val$strata[src],
                             estimator = val$estimator, N = NULL,
                             N_strata = val$N_strata))
  }
  groups <- switch(val$strata_type, z_hat = val$z_hat, user = val$strata,
                   none = rep(1L, val$n))
  # an audit drawn by Poisson sampling has a random size
  poisson <- identical(val$sampling, "poisson")
  pick <- unlist(lapply(split(seq_len(val$n), groups), function(g) {
    m <- if (poisson) max(2L, stats::rpois(1L, length(g))) else length(g)
    g[sample.int(length(g), m, replace = TRUE)]
  }), use.names = FALSE)
  validation_sample(val$z[pick], val$z_hat[pick], weights = val$weights[pick],
                    strata = if (val$strata_type == "z_hat") "z_hat"
                             else val$strata[pick],
                    estimator = val$estimator, N = val$N,
                    N_strata = val$N_strata,
                    data = if (is.null(val$data)) NULL else
                      val$data[pick, , drop = FALSE],
                    sampling = if (poisson) "poisson" else "fixed")
}

#' External audit with fractional random weights
#'
#' Its design weights times Exp(1) draws scaled to mean 1 within each
#' stratum (\eqn{n_h} times a Dirichlet(1, ..., 1) draw); the draws are
#' not scaled for an audit drawn by Poisson sampling
#' (\code{validation_sample(sampling = "poisson")}), whose size is random.
#' @param val The validation sample (\code{validation_sample()}).
#' @param vb Its bound form (with the design weights \code{d}).
#' @keywords internal
.mc_frw_validation <- function(val, vb) {
  groups <- switch(val$strata_type, z_hat = val$z_hat, user = val$strata,
                   none = rep(1L, val$n))
  g <- stats::rexp(val$n)
  poisson <- identical(val$sampling, "poisson")
  if (!poisson) g <- g / stats::ave(g, groups)
  validation_sample(val$z, val$z_hat, weights = vb$d * g,
                    strata = if (val$strata_type == "z_hat") "z_hat"
                             else val$strata,
                    estimator = val$estimator, N = val$N,
                    N_strata = val$N_strata, data = val$data,
                    sampling = if (poisson) "poisson" else "fixed")
}

#' Dirichlet draw
#' @keywords internal
.mc_rdirichlet <- function(a) {
  g <- stats::rgamma(length(a), shape = a)
  g / sum(g)
}

#' Replace covariances by bootstrap or posterior replication
#'
#' @param out The fitted \code{"mcglm"} object.
#' @param args The evaluated arguments of the original \code{mcglm()} call.
#' @return \code{out} with \code{vcov}, \code{se} and \code{replicates}
#'   updated for the corrected methods.
#' @keywords internal
.mcglm_replicate <- function(out, args) {
  ctrl <- args$mc_control
  type <- ctrl$variance
  B <- ctrl$B
  est <- out$mc_estimate
  methods <- setdiff(names(out$coefficients), "naive")
  supplied <- !vapply(args[c("Pi", "pi_z", "p01", "p10", "c1", "c2")],
                      is.null, logical(1))
  # args hold the rows of the fit: a cbind() response is already its 0/1
  # column there
  if (inherits(args$formula, "formula") &&
      !is.null(.mcglm_parse_formula(args$formula, args$data,
                                    environment(args$formula))$Pi))
    supplied["Pi"] <- TRUE
  if (any(supplied))
    stop("variance = '", type, "' re-estimates the probabilities; do not ",
         "supply ", paste(names(supplied)[supplied], collapse = ", "),
         " (use mc(z) without a matrix).", call. = FALSE)
  if (type == "posterior") {
    if (est$validation$type != "external")
      stop("variance = 'posterior' is for external audits; use 'bootstrap' ",
           "or 'delta' for an internal one.", call. = FALSE)
    if (isTRUE(est$rowwise))
      stop("variance = 'posterior' needs constant misclassification ",
           "probabilities and prevalence; use 'bootstrap' or 'delta' with ",
           "misclass_formula or prevalence_formula.", call. = FALSE)
  }
  if (inherits(args$validation, "mc_estimate") || is.null(args$validation))
    stop("variance = '", type, "' needs the validation sample itself ",
         "(validation_sample() or a list), not an estimate_mc() object or ",
         "mc(z, estimate).", call. = FALSE)
  val <- as_validation_sample(args$validation)
  # il estimates Pi jointly (a posterior draw has no meaning for it); the
  # conditional covariances of bca/bcm are drifting-regime formulas that
  # understate the fixed-misclassification variance, so Rubin's rule would
  # too. They keep their delta-method covariance, and nothing is drawn when
  # no other corrected method is fitted.
  delta_only <- c("il", "bca", "bcm")
  if (type == "posterior" && !length(setdiff(methods, delta_only))) {
    out$replicates <- list(type = type, B = 0L, failed = 0L,
                           coefficients = list(), delta_kept = methods)
    return(out)
  }
  formula_fit <- !is.null(out$formula)
  n <- out$n
  base <- args
  base$mc_control$variance <- "conditional"
  base$mc_control$on_ill <- "none"
  if (!identical(base$mc_control$on_no_root, "bound"))
    base$mc_control$on_no_root <- "warn"
  base$mc_control$covariate_check <- "none"
  refit <- function(a) tryCatch(suppressWarnings(do.call(mcglm, a)),
                                error = function(e) NULL)
  keep_methods <- methods

  frw <- type == "bootstrap" && identical(ctrl$bootstrap, "frw")
  if (frw && val$type == "internal" && !is.null(val$weights))
    stop("control_mc(bootstrap = \"frw\") does not support an internal ",
         "audit with design weights; use bootstrap = \"resample\".",
         call. = FALSE)
  # frequency weights of the rows; unit rows keep the draws of 0.8.0
  fw <- args$weights
  unit <- is.null(fw) || all(fw == 1)
  draws <- .mc_with_seed(ctrl$seed, lapply(seq_len(B), function(b) {
    a <- base
    if (frw) {
      if (unit) {
        g <- stats::rexp(n)
        g <- g / mean(g)
        a$weights <- if (is.null(fw)) g else fw * g
      } else {
        g <- stats::rgamma(n, shape = fw)
        a$weights <- g * (sum(fw) / sum(g))
      }
      if (val$type == "external")
        a$validation <- .mc_frw_validation(val, est$validation)
    } else if (type == "bootstrap") {
      cnt <- NULL
      if (unit) {
        idx <- sample.int(n, n, replace = TRUE)
      } else {
        cnt <- drop(stats::rmultinom(1L, max(1, round(sum(fw))), fw))
        idx <- which(cnt > 0)
      }
      if (formula_fit) {
        a$data <- args$data[idx, , drop = FALSE]
      } else {
        a$formula <- args$formula[idx]
        a$z_hat <- args$z_hat[idx]
        a$x <- as.matrix(args$x)[idx, , drop = FALSE]
      }
      a$weights <- if (!is.null(cnt)) cnt[idx] else if (!is.null(fw)) fw[idx]
      a$validation <- .mc_resample_validation(val, idx)
    } else {
      pr <- .mc_posterior_draw(est, out)
      a$validation <- NULL
      a$Pi <- pr$Pi
      a$pi_z <- if (out$K == 2L) pr$pi[2L] else pr$pi
      a$method <- setdiff(args$method, "il")
    }
    fit <- refit(a)
    if (is.null(fit)) return(NULL)
    list(coef = fit$coefficients, vcov = fit$vcov)
  }))
  ok <- !vapply(draws, is.null, logical(1))
  if (sum(ok) < 2L)
    stop("variance = '", type, "': fewer than two replicates could be ",
         "fitted.", call. = FALSE)
  draws <- draws[ok]
  if (type == "posterior")   # see delta_only above
    keep_methods <- setdiff(methods, delta_only)
  reps <- list()
  # a method without a root in the fit keeps NA; replicates in which it
  # has no root (NA coefficients) are left out of its covariance
  keep_methods <- keep_methods[!vapply(keep_methods, function(m)
    anyNA(out$coefficients[[m]]), NA)]
  for (m in keep_methods) {
    coefs <- do.call(rbind, lapply(draws, function(d) d$coef[[m]]))
    ok_m <- stats::complete.cases(coefs)
    reps[[m]] <- coefs
    V <- if (sum(ok_m) >= 2L) stats::cov(coefs[ok_m, , drop = FALSE]) else
      matrix(NA_real_, ncol(coefs), ncol(coefs))
    if (type == "posterior") {
      Vb <- Reduce(`+`, lapply(draws[ok_m], function(d) d$vcov[[m]])) /
        sum(ok_m)
      V <- Vb + (1 + 1 / sum(ok_m)) * V
    }
    dimnames(V) <- dimnames(out$vcov[[m]])
    out$vcov[[m]] <- V
    out$se[[m]] <- stats::setNames(sqrt(pmax(diag(V), 0)), rownames(V))
  }
  out$replicates <- list(type = type, B = B, failed = sum(!ok),
                         coefficients = reps,
                         delta_kept = setdiff(methods, keep_methods))
  out
}

#' One draw of (Pi, pi) from the posterior of an external audit
#'
#' Simple random audit: each column of \eqn{\Pi} from its Dirichlet
#' posterior. Audit with unequal design weights or strata: the same draw
#' written as normalised Gamma draws, with each unit's Exp(1) draw
#' multiplied by its (normalised) design weight and scaled to mean 1
#' within each stratum, plus the prior's Gamma draws (a weighted Bayesian
#' bootstrap), so that the spread of the draws follows the design. The
#' prevalence of such an audit is drawn as the ratio of the same weighted
#' totals (the Hajek estimator) or, for \code{estimator = "ht"} without
#' strata, as the weighted totals over the frame size \eqn{N}, with the
#' Exp(1) draws scaled to mean 1 for a sample of fixed size and left
#' unscaled for \code{validation_sample(sampling = "poisson")}; the draws
#' are then centred on the Horvitz--Thompson estimate and have its
#' variance.
#' @keywords internal
.mc_posterior_draw <- function(est, out) {
  vb <- est$validation
  K <- est$K
  s <- K - 1L
  Zv <- outer(vb$z, 0:s, "==") * 1
  Hv <- outer(vb$proxy, 0:s, "==") * 1
  dw <- vb$d * vb$w_v
  d_pi <- vb$d * sum(vb$w_v) / sum(dw)
  # a given target matrix with the concentration at its upper bound would
  # be a point-mass prior at the target: draw from the audit's own
  # posterior instead (.mc_shrink_at_target)
  prior <- if (is.null(est$shrinkage) ||
               .mc_shrink_at_target(est$shrinkage)) matrix(0.5, K, K) else
    est$shrinkage$c * est$shrinkage$T
  method <- est$prevalence$method
  designed <- !is.null(vb$strata) || diff(range(vb$d)) > 1e-8 * max(vb$d)
  if (designed) {
    g <- stats::rexp(vb$n)
    if (!is.null(vb$strata)) g <- g / stats::ave(g, vb$strata)
    u <- d_pi * vb$w_v * g
    Cb <- crossprod(Hv * u, Zv) +
      matrix(stats::rgamma(K * K, shape = as.numeric(prior)), K, K)
    Pi <- sweep(Cb, 2, colSums(Cb), "/")
  } else {
    C <- crossprod(Hv * (d_pi * vb$w_v), Zv)
    Pi <- vapply(seq_len(K), function(l) .mc_rdirichlet(C[, l] + prior[, l]),
                 numeric(K))
  }
  if (method == "validation" && designed && identical(vb$estimator, "ht") &&
      is.null(vb$strata) && !is.null(vb$N)) {
    gt <- if (identical(vb$sampling, "poisson")) g else g / mean(g)
    p <- colSums(Zv * (dw * gt))[-1L] / vb$N
    p <- p * min(1, (1 - 1e-8) / sum(p))
    pi <- c(1 - sum(p), p)
  } else if (method == "validation" && designed) {
    pi <- colSums(Zv * u) + stats::rgamma(K, shape = 0.5)
    pi <- pi / sum(pi)
  } else if (method == "validation") {
    counts <- colSums(Zv * (vb$d * vb$w_v)) * vb$n / sum(dw)
    pi <- .mc_rdirichlet(counts + 0.5)
  } else {
    zh <- out$z_hat
    w <- if (is.null(out$weights)) rep(1, length(zh)) else out$weights
    p <- as.numeric(tapply(w, factor(zh, levels = 0:s), sum))
    p[is.na(p)] <- 0
    p <- p / sum(p)
    pi <- if (method == "em") .mc_prevalence_em(p, Pi)$pi else
      as.numeric(solve(Pi, p))
  }
  list(Pi = Pi, pi = pi)
}
