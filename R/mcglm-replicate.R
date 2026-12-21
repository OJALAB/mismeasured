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
#   A replicate in which sub, cs or cs_akn has no root is refitted with the
#   class means held in the range of the outcome (on_no_root = "bound"); a
#   coefficient of a class held where its link is infinite is +-Inf in that
#   replicate, not the coefficient 1e-12 inside the bound.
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
                           no_root = integer(), coefficients = list(),
                           delta_kept = methods)
    return(out)
  }
  formula_fit <- !is.null(out$formula)
  n <- out$n
  base <- args
  base$mc_control$variance <- "conditional"
  base$mc_control$on_ill <- "none"
  # a replicate without a root is held at the bound, so that the side on
  # which its coefficients lie is known
  base$mc_control$on_no_root <- "bound"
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
  K <- out$K
  lv <- .mcglm_model_levels(out$z_levels, K)
  if (is.null(lv)) lv <- as.character(seq_len(K) - 1L)
  inv_methods <- intersect(c("sub", "cs", "cs_akn"), methods)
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
    coef <- fit$coefficients
    held <- stats::setNames(logical(length(coef)), names(coef))
    for (m in intersect(names(coef), c("sub", "cs", "cs_akn"))) {
      at <- fit$convergence[[m]]$at_bound
      held[[m]] <- length(at) > 0L
      if (held[[m]])
        coef[[m]] <- .mc_replicate_at_bound(coef[[m]], at, lv, K, out$family)
    }
    # unconstrained class means (and their conditional covariance) for
    # confint(type = "inversion")
    means <- stats::setNames(lapply(inv_methods, function(m) {
      ii <- .mcglm_inversion_input(fit, m)
      if (isTRUE(ii$ok)) ii[c("mu", "V")] else
        if (!is.null(fit$bound[[m]])) list(mu = fit$bound[[m]]$mu_free)
    }), inv_methods)
    list(coef = coef, vcov = fit$vcov, held = held, means = means)
  }))
  ok <- !vapply(draws, is.null, logical(1))
  if (sum(ok) < 2L)
    stop("variance = '", type, "': fewer than two replicates could be ",
         "fitted.", call. = FALSE)
  draws <- draws[ok]
  if (type == "posterior")   # see delta_only above
    keep_methods <- setdiff(methods, delta_only)
  reps <- list()
  reps_means <- list()
  vcov_means <- list()
  no_root <- integer()
  nb <- length(draws)
  # Rubin's rule adds the mean conditional covariance
  rubin <- function(V, Vs) {
    if (type != "posterior") return(V)
    if (any(vapply(Vs, is.null, NA))) return(V * NA_real_)
    Reduce(`+`, Vs) / nb + (1 + 1 / nb) * V
  }
  # a method without a root in the fit keeps NA
  keep_methods <- keep_methods[!vapply(keep_methods, function(m)
    anyNA(out$coefficients[[m]]), NA)]
  for (m in keep_methods) {
    coefs <- do.call(rbind, lapply(draws, function(d) d$coef[[m]]))
    reps[[m]] <- coefs
    held <- vapply(draws, function(d) isTRUE(d$held[[m]]), NA)
    no_root[[m]] <- sum(held | !stats::complete.cases(coefs))
    # a coefficient that is infinite or unknown in a replicate has no
    # replicate variance
    fin <- apply(coefs, 2L, function(v) all(is.finite(v)))
    V <- matrix(NA_real_, ncol(coefs), ncol(coefs))
    if (any(fin))
      V[fin, fin] <- stats::cov(coefs[, fin, drop = FALSE])
    V <- rubin(V, lapply(draws, function(d) d$vcov[[m]]))
    dimnames(V) <- dimnames(out$vcov[[m]])
    out$vcov[[m]] <- V
    out$se[[m]] <- stats::setNames(sqrt(pmax(diag(V), 0)), rownames(V))
    if (m %in% inv_methods) {
      mm <- lapply(draws, function(d) d$means[[m]])
      if (all(vapply(mm, is.null, NA))) next
      M <- do.call(rbind, lapply(mm, function(x)
        if (is.null(x)) rep(NA_real_, K) else x$mu))
      reps_means[[m]] <- M
      vcov_means[[m]] <- if (anyNA(M)) matrix(NA_real_, K, K) else
        rubin(stats::cov(M), lapply(mm, `[[`, "V"))
    }
  }
  out$replicates <- list(type = type, B = B, failed = sum(!ok),
                         no_root = no_root, coefficients = reps,
                         class_means = reps_means, vcov_means = vcov_means,
                         delta_kept = setdiff(methods, keep_methods))
  nr <- no_root[no_root > 0L]
  if (length(nr)) {
    what <- if (type == "posterior") "draws" else "replicates"
    warning("variance = \"", type, "\": ",
            paste0("'", names(nr), "' has no root in ", nr, " of ", nb,
                   collapse = ", "), " ", what, ". They were refitted with ",
            "the class means held in the range of the outcome; a ",
            "coefficient of a class held at a bound is infinite there and ",
            "gets no standard error (NA). confint(type = \"inversion\") ",
            "uses the class means of all ", what,
            if (type == "bootstrap")
              ", and type = \"percentile\" all their coefficients",
            " (see $replicates$no_root).", call. = FALSE)
  }
  out
}

#' Coefficients of a replicate refitted at the bound
#'
#' A class held at a bound where its link is infinite sits 1e-12 inside the
#' bound in the bounded fit (\code{.mcglm_bound_fit()}); in a replicate its
#' coefficient \eqn{\gamma_\ell} is the limit, \eqn{\pm\infty}, so that the
#' floor enters neither percentile limits nor variances. When the reference
#' class is held, the intercept and every \eqn{\gamma_\ell} of a class not
#' held at the same bound are infinite, and a class held at the same bound
#' has an undefined contrast (\code{NA}).
#' @param psi Coefficients of the replicate (\eqn{\gamma_1, \ldots,
#'   \gamma_{K-1}, \alpha}, then any other covariates).
#' @param at_bound The bound of each held class, named by its level
#'   (\code{convergence[[method]]$at_bound}).
#' @param lv Levels of the classes in model order.
#' @param K Number of classes.
#' @param family Family of the outcome model.
#' @keywords internal
.mc_replicate_at_bound <- function(psi, at_bound, lv, K, family) {
  fam <- .normalize_family(family)
  cls <- match(names(at_bound), lv)
  inf <- !is.na(cls) & !is.finite(fam$linkfun(unname(at_bound)))
  if (!any(inf)) return(psi)
  bnd <- stats::setNames(unname(at_bound)[inf], cls[inf])
  to_inf <- function(v) ifelse(v == 0, NA_real_, sign(v) * Inf)
  if ("1" %in% names(bnd)) {
    psi[K] <- to_inf(psi[K])
    for (l in seq_len(K - 1L)) {
      same <- isTRUE(bnd[as.character(l + 1L)] == bnd[["1"]])
      psi[l] <- if (same) NA_real_ else to_inf(psi[l])
    }
  }
  for (c in setdiff(as.integer(names(bnd)), 1L))
    if (!is.na(psi[c - 1L])) psi[c - 1L] <- to_inf(psi[c - 1L])
  psi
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
#' variance. With \code{prevalence = "em"} or \code{"inverse"} the
#' prevalence comes from \eqn{\Pi} and the main-study proxy shares, which
#' are drawn from their Dirichlet posterior (counts, or frequency-weight
#' totals, plus 1/2).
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
    counts <- as.numeric(tapply(w, factor(zh, levels = 0:s), sum))
    counts[is.na(counts)] <- 0
    # the main-study proxy shares are an estimate too: draw them from
    # their posterior (Jeffreys prior), independently of the audit's Pi
    p <- .mc_rdirichlet(counts + 0.5)
    pi <- if (method == "em") .mc_prevalence_em(p, Pi)$pi else
      as.numeric(solve(Pi, p))
  }
  list(Pi = Pi, pi = pi)
}
