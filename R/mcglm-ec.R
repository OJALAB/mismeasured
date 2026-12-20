# ---------------------------------------------------------------------------
# Expectation correction ("ec") and induced likelihood ("il")
#
# Reference: Yi, G. Y., Yan, Y., Liao, X. and Spiegelman, D. (2019).
# Parametric regression analysis with covariate misclassification in main
# study/validation study designs. Int. J. Biostat., 15(1), 20170002,
# Sections 3.1, 3.3 and 4.
#
# With class densities f(y | Z = l, x; psi) and prior weights
# P(Z = l | Z_hat_i), the expectation-corrected score is the posterior mean
# of the complete-data score,
#   U_i = sum_l omega_il S_il,  omega_il propto P(Z = l | Z_hat_i) f_il,
# which is also the score of the induced (mixture) log-likelihood
#   log sum_l P(Z = l | Z_hat_i) f_il                      (Appendix A).
# With known misclassification probabilities the two estimators coincide.
# They differ when the probabilities are estimated: "ec" plugs in estimates
# from the validation sample (two-stage), "il" maximises the joint
# likelihood of the main study and the validation sample over (psi, Pi, pi).
#
# The Jacobian of U follows Louis' identity:
#   dU_i/dtheta' = sum_l omega_il dS_il/dtheta' + sum_l omega_il S_il S_il'
#                  - U_i U_i'.
# Rows with a known category (internal validation) use omega = indicator,
# which gives the complete-data score and derivative.
# Gaussian models carry tau = log(sigma) as an extra parameter because the
# posterior weights depend on sigma.
# ---------------------------------------------------------------------------

#' Response, covariates and family for the ec / il class densities
#' @keywords internal
.mcglm_ec_model <- function(y, x, K, family) {
  family <- .normalize_family(family)
  if (!family$family %in% c("poisson", "binomial", "gaussian"))
    stop("ec/il support the poisson, binomial and gaussian families.",
         call. = FALSE)
  if (family$family == "poisson" && (any(y < 0) || any(y != floor(y))))
    stop("ec/il with family = poisson need a count response.", call. = FALSE)
  if (family$family == "binomial" && any(!y %in% c(0, 1)))
    stop("ec/il with family = binomial need a 0/1 response (grouped ",
         "binomial responses are not supported).", call. = FALSE)
  list(family = family, has_sigma = family$family == "gaussian", y = y,
       x = x, K = K, n = length(y), n_x = ncol(x), p = K - 1L + ncol(x),
       lfactorial_y = if (family$family == "poisson") lfactorial(y) else 0)
}

#' Restrict an ec / il model to a subset of rows
#' @keywords internal
.mcglm_ec_subset <- function(model, idx) {
  model$y <- model$y[idx]
  model$x <- model$x[idx, , drop = FALSE]
  model$n <- length(idx)
  if (length(model$lfactorial_y) > 1L) model$lfactorial_y <- model$lfactorial_y[idx]
  model
}

#' Is an ec / il solution on the boundary of the parameter space?
#'
#' With a binomial or Poisson outcome the class contrasts \eqn{\gamma} are
#' log odds or log rate ratios. A contrast beyond \code{bound} (a ratio
#' above \eqn{e^{15} \approx 3 \times 10^6}) means that the estimating
#' equation has no finite root: the solver followed a class mean towards 0
#' or 1 (0 for counts) until the score fell below its tolerance, and the
#' sandwich at that point is meaningless (standard errors from 0 to
#' \eqn{10^{11}} in a simulation). Gaussian contrasts are on the outcome's
#' scale and are not checked.
#' @param coefficients Coefficients, the \eqn{K - 1} contrasts first.
#' @param K Number of categories.
#' @param family A family object.
#' @param bound Largest absolute contrast accepted as finite.
#' @return The largest absolute contrast if it exceeds \code{bound}, else
#'   \code{NULL}.
#' @keywords internal
.mcglm_ec_boundary <- function(coefficients, K, family, bound = 15) {
  if (!family$family %in% c("binomial", "poisson")) return(NULL)
  g <- abs(unname(coefficients[seq_len(K - 1L)]))
  if (!length(g) || all(is.finite(g) & g <= bound)) return(NULL)
  max(g, na.rm = TRUE)
}

#' Per-class linear predictors, means and log densities
#' @keywords internal
.mcglm_ec_classes <- function(theta, model) {
  s <- model$K - 1L
  gamma <- c(0, theta[seq_len(s)])
  eta0 <- drop(model$x %*% theta[s + seq_len(model$n_x)])
  eta <- outer(eta0, gamma, "+")
  mu <- eta
  mu[] <- model$family$linkinv(eta)
  mud <- eta
  mud[] <- model$family$mu.eta(eta)
  s2 <- 1
  if (model$family$family == "poisson") {
    logf <- model$y * eta - mu - model$lfactorial_y
  } else if (model$family$family == "binomial") {
    log1pexp <- ifelse(eta > 0, eta + log1p(exp(-eta)), log1p(exp(eta)))
    logf <- model$y * eta - log1pexp
  } else {
    tau <- theta[model$p + 1L]
    s2 <- exp(2 * tau)
    logf <- -0.5 * log(2 * pi) - tau - (model$y - mu)^2 / (2 * s2)
  }
  list(eta = eta, mu = mu, mud = mud, logf = logf, s2 = s2)
}

#' Posterior-weighted score, log-likelihood and Louis Jacobian
#'
#' @param theta \code{c(psi, tau)} (tau only for gaussian).
#' @param model List from \code{.mcglm_ec_model}.
#' @param logprior n x K matrix of log prior class weights (ignored when
#'   \code{omega} is given).
#' @param omega Optional n x K matrix of fixed class weights (indicators for
#'   rows with a known category).
#' @param prior Optional n x K matrix of prior class probabilities, used
#'   instead of \code{logprior}. Posterior weights are then linear in the
#'   prior, so derivatives with respect to a zero prior probability stay
#'   finite (empty cells of an estimated misclassification matrix).
#' @param w Row weights for the Jacobian.
#' @param jac Compute the sum-scale Jacobian of \code{colSums(w * U)}.
#' @return List with \code{U} (n x q rows), \code{omega}, \code{loglik}
#'   (per row) and optionally \code{J}.
#' @keywords internal
.mcglm_ec_parts <- function(theta, model, logprior = NULL, omega = NULL,
                            w = NULL, jac = FALSE, prior = NULL) {
  cl <- .mcglm_ec_classes(theta, model)
  K <- model$K
  s <- K - 1L
  n <- model$n
  p <- model$p
  q <- p + model$has_sigma
  if (is.null(omega) && !is.null(prior)) {
    lf <- cl$logf
    m <- lf[cbind(seq_len(n), max.col(lf, ties.method = "first"))]
    ex <- prior * exp(lf - m)
    tot <- rowSums(ex)
    omega <- ex / tot
    loglik <- m + log(tot)
  } else if (is.null(omega)) {
    lj <- logprior + cl$logf
    m <- lj[cbind(seq_len(n), max.col(lj, ties.method = "first"))]
    ex <- exp(lj - m)
    tot <- rowSums(ex)
    omega <- ex / tot
    loglik <- m + log(tot)
  } else {
    loglik <- rowSums(ifelse(omega > 0, omega * cl$logf, 0))
  }
  phi <- cl$s2
  resid <- model$y - cl$mu
  xi_of <- function(l) {
    xi <- cbind(matrix(0, n, s), model$x)
    if (l > 1L) xi[, l - 1L] <- 1
    xi
  }
  U <- matrix(0, n, q)
  S_list <- vector("list", K)
  for (l in seq_len(K)) {
    S <- matrix(0, n, q)
    S[, seq_len(p)] <- xi_of(l) * (resid[, l] / phi)
    if (model$has_sigma) S[, q] <- resid[, l]^2 / phi - 1
    S_list[[l]] <- S
    U <- U + omega[, l] * S
  }
  out <- list(U = U, omega = omega, loglik = loglik)
  if (jac) {
    w <- if (is.null(w)) rep(1, n) else w
    J <- -crossprod(U * w, U)
    for (l in seq_len(K)) {
      S <- S_list[[l]]
      wl <- w * omega[, l]
      J <- J + crossprod(S * wl, S)
      xi <- xi_of(l)
      J[seq_len(p), seq_len(p)] <- J[seq_len(p), seq_len(p)] -
        crossprod(xi * (wl * cl$mud[, l] / phi), xi)
      if (model$has_sigma) {
        cross <- -2 * colSums(xi * (wl * resid[, l] / phi))
        J[seq_len(p), q] <- J[seq_len(p), q] + cross
        J[q, seq_len(p)] <- J[q, seq_len(p)] + cross
        J[q, q] <- J[q, q] - 2 * sum(wl * resid[, l]^2 / phi)
      }
    }
    out$J <- J
  }
  out
}

#' M-step for (psi, tau) given class weights
#'
#' Weighted GLM on the data expanded over the K classes.
#' @keywords internal
.mcglm_ec_mstep <- function(theta, model, omega, w) {
  K <- model$K
  s <- K - 1L
  xi_big <- do.call(rbind, lapply(seq_len(K), function(l) {
    xi <- cbind(matrix(0, model$n, s), model$x)
    if (l > 1L) xi[, l - 1L] <- 1
    xi
  }))
  wt_big <- as.numeric(w * omega)
  keep <- wt_big > 0
  fit <- suppressWarnings(stats::glm.fit(
    xi_big[keep, , drop = FALSE], rep(model$y, K)[keep], weights = wt_big[keep],
    start = theta[seq_len(model$p)], family = model$family,
    control = stats::glm.control(epsilon = 1e-10, maxit = 50)))
  psi <- fit$coefficients
  psi[is.na(psi)] <- theta[seq_len(model$p)][is.na(psi)]
  if (!model$has_sigma) return(psi)
  cl <- .mcglm_ec_classes(c(psi, theta[model$p + 1L]), model)
  s2 <- sum(w * omega * (model$y - cl$mu)^2) / sum(w)
  c(psi, 0.5 * log(s2))
}

#' Starting values (psi, tau) from a naive fit
#' @keywords internal
.mcglm_ec_start <- function(psi_naive, model, xi_hat, wt) {
  if (!model$has_sigma) return(psi_naive)
  w <- if (is.null(wt)) rep(1, model$n) else wt
  res <- model$y - drop(xi_hat %*% psi_naive)
  c(psi_naive, 0.5 * log(sum(w * res^2) / sum(w)))
}

#' Expectation correction with known prior class weights
#'
#' Solves \eqn{\sum_i w_i U_i(\theta) = 0} with \eqn{U_i} the posterior
#' mean of the complete-data score under prior weights
#' \eqn{\Pr(Z = \ell \mid \hat Z_i)}: EM warm start, then Newton with the
#' Louis Jacobian. Identical to the induced-likelihood estimator when the
#' misclassification probabilities are known.
#' @param W Predictive matrix \eqn{\Pr(Z = \ell \mid \hat Z = j)}.
#' @param Wi Optional n x K row-specific prior weights (overrides
#'   \code{W}; used under a prevalence model).
#' @return List with \code{coefficients} (psi), \code{theta}, \code{vcov}
#'   (psi block), \code{sigma}, convergence fields.
#' @keywords internal
.mcglm_fit_ec <- function(psi_naive, y, xi_hat, z_hat, x, K, family, W,
                          wt = NULL, label = "EC", Wi = NULL, warn = TRUE) {
  model <- .mcglm_ec_model(y, x, K, family)
  w <- if (is.null(wt)) rep(1, length(y)) else wt
  if (is.null(Wi)) Wi <- W[z_hat + 1L, , drop = FALSE]
  theta <- .mcglm_ec_start(psi_naive, model, xi_hat, wt)
  sol <- .mcglm_ec_solve(theta, model, Wi, w)
  theta <- sol$x
  parts <- .mcglm_ec_parts(theta, model, prior = Wi, w = w, jac = TRUE)
  V <- .mc_sandwich_or_na(parts$J, crossprod(parts$U * w, parts$U), label)
  if (warn && sol$termcd > 2)
    warning(label, " solver did not converge (termcd = ", sol$termcd, ")")
  list(coefficients = theta[seq_len(model$p)], theta = theta,
       vcov = V[seq_len(model$p), seq_len(model$p), drop = FALSE],
       sigma = if (model$has_sigma) exp(theta[model$p + 1L]) else NULL,
       converged = sol$termcd <= 2, termcd = sol$termcd,
       iterations = sol$iter)
}

#' EM then Newton for the posterior-weighted score with fixed priors
#' @keywords internal
.mcglm_ec_solve <- function(theta, model, prior, w, em_maxit = 50L) {
  N <- sum(w)
  f <- function(th) colSums(w * .mcglm_ec_parts(th, model, prior = prior)$U) / N
  jf <- function(th)
    .mcglm_ec_parts(th, model, prior = prior, w = w, jac = TRUE)$J / N
  newton <- function(th)
    nleqslv::nleqslv(th, f, jac = jf,
                     control = list(maxit = 200, ftol = 1e-11))
  em <- function(th, maxit) {
    ll_old <- -Inf
    for (it in seq_len(maxit)) {
      omega <- .mcglm_ec_parts(th, model, prior = prior)$omega
      th <- .mcglm_ec_mstep(th, model, omega, w)
      ll <- sum(w * .mcglm_ec_parts(th, model, prior = prior)$loglik)
      if (abs(ll - ll_old) < 1e-10 * (1 + abs(ll))) break
      ll_old <- ll
    }
    th
  }
  theta <- em(theta, em_maxit)
  sol <- newton(theta)
  if (sol$termcd > 2) sol <- newton(em(theta, 2000L))
  sol
}

#' Expectation correction with a validation sample (two-stage)
#'
#' Plugs the predictive matrix of an \code{\link{estimate_mc}} object into
#' the posterior-weighted score and solves it with
#' \code{.mcglm_fit_validated} (true-category score on internal validation
#' rows; stacked sandwich).
#' @keywords internal
.mcglm_fit_ec_validated <- function(psi_naive, y, xi_hat, z_hat, x, K,
                                    family, est, wt = NULL,
                                    control = control_mc()) {
  model <- .mcglm_ec_model(y, x, K, family)
  vb <- est$validation
  p <- model$p
  # Warm start: the known-probability solution at the estimated W (its
  # convergence is reported by the validated fit, not here).
  par0 <- .mc_with_rows(est$map(est$eta), z_hat, est)
  start <- .mcglm_fit_ec(psi_naive, y, xi_hat, z_hat, x, K, family, NULL,
                         wt = wt, Wi = par0$Wi, warn = FALSE)$theta
  U_fun <- function(theta, par)
    .mcglm_ec_parts(theta, model, prior = par$Wi)$U
  J_fun <- function(theta, par, w)
    .mcglm_ec_parts(theta, model, prior = par$Wi, w = w, jac = TRUE)$J
  true_fun <- NULL
  if (vb$type == "internal") {
    model_v <- .mcglm_ec_subset(model, vb$index)
    omega_v <- outer(vb$z, seq_len(K) - 1L, "==") * 1
    true_fun <- list(
      U = function(theta) .mcglm_ec_parts(theta, model_v, omega = omega_v)$U,
      J = function(theta, w)
        .mcglm_ec_parts(theta, model_v, omega = omega_v, w = w, jac = TRUE)$J)
  }
  fit <- .mcglm_fit_validated(start, est, y, x, z_hat, K, model$family, U_fun,
                              J_fun, wt = wt, control = control,
                              label = "EC", true_fun = true_fun)
  theta <- fit$coefficients
  fit$coefficients <- theta[seq_len(p)]
  fit$vcov <- fit$vcov[seq_len(p), seq_len(p), drop = FALSE]
  fit$sigma <- if (model$has_sigma) exp(theta[p + 1L]) else NULL
  fit$nuisance$sigma <- fit$sigma
  fit
}

#' Induced likelihood with a validation sample (joint estimation)
#'
#' Maximises the joint (pseudo-)likelihood of the main study and the
#' validation sample over \eqn{(\psi, \tau, \Pi, \pi)}:
#' \itemize{
#'   \item main-study rows: \eqn{\log \sum_\ell \Pi_{\hat z_i \ell}
#'     \pi_\ell f(y_i \mid \ell, x_i)};
#'   \item internal validation rows: the complete-data
#'     \eqn{\log f(y_i \mid z_i, x_i) + \log \Pi_{\hat z_i z_i} +
#'     \log \pi_{z_i}} (valid whenever selection into the audit depends
#'     only on observed \eqn{(y, \hat z, x)}; design weights are not
#'     needed);
#'   \item external validation units: \eqn{\tilde d_v \{\log
#'     \Pi_{\hat z_v z_v} + \log \pi_{z_v}\}}, without the prevalence term
#'     for \code{prevalence = "em"} (only \eqn{\Pi} transported), with
#'     design weights normalised to sum to \eqn{n_V}.
#' }
#' With a misclassification model, \eqn{\Pi_{\hat z \ell}} becomes
#' \eqn{\Pr(\hat Z = \hat z \mid Z = \ell, v)} of the per-class logits
#' (same coefficients and slope constraint as the \code{estimate_mc()}
#' object); with a prevalence model, \eqn{\pi_\ell} becomes
#' \eqn{\Pr(Z = \ell \mid w)}. Fitted by EM (closed-form or weighted
#' logit M-steps for \eqn{\Pi, \pi}) followed by Newton steps; inference by
#' the sandwich over units in the logit parametrisation of
#' \eqn{(\Pi, \pi)} (the model coefficients with a model).
#'
#' With \code{control_mc(il_feedback = 0)} the equations of the
#' misclassification parameters keep only the audit: the external units,
#' or the complete-data score of the rows of an internal audit times
#' their design weights (normalised to sum to the audit size, as in
#' \code{estimate_mc()}), since the unweighted rows of an audit selected
#' on the proxy do not estimate \eqn{\Pi}. The transport test uses the
#' scores left out: those of the rows outside an equal-probability
#' internal audit (or of all rows for an external one), and the
#' observed-data scores of every row when the inclusion probabilities
#' differ, because the rows left out are then not a random part of the
#' main study.
#' @keywords internal
.mcglm_fit_il_validated <- function(psi_naive, y, xi_hat, z_hat, x, K,
                                    family, est, wt = NULL,
                                    control = control_mc()) {
  model  <- .mcglm_ec_model(y, x, K, family)
  .mcglm_check_estimate(est, z_hat, K, wt)
  vb <- est$validation
  n  <- model$n
  s  <- K - 1L
  p  <- model$p
  q  <- p + model$has_sigma
  w  <- if (is.null(wt)) rep(1, n) else wt
  internal <- vb$type == "internal"
  prev_mode <- est$prevalence$method
  if (!internal && prev_mode == "inverse")
    stop("method = 'il' estimates the prevalence by maximum likelihood; ",
         "use control_mc(prevalence = 'validation') or 'em'.", call. = FALSE)
  v_prev <- !internal && prev_mode == "validation"
  # With a misclassification or prevalence model the prevalence is the
  # multinomial logit of the estimate (intercept-only without a formula).
  has_model <- isTRUE(est$rowwise)
  has_mis <- !is.null(est$misclass$model)
  w_main <- est$designs$prev$main
  # Saturated prevalence designs (cell indicators, including ~ 1) have a
  # closed-form prevalence M-step: the weighted class shares in each cell.
  cells <- if (has_model) est$designs$prev$cells
  w_v <- if (has_model && v_prev) est$designs$prev$v else NULL
  q_w <- if (has_model) ncol(w_main) else 1L
  if (has_mis) {
    con <- est$misclass$model$constraint
    V_main <- est$designs$mis$main
    V_ext <- if (!internal) est$designs$mis$v
    q_m <- ncol(V_main)
  }

  # il_feedback = 0: the misclassification parameters come from the audit
  # alone (its rows keep their Pi score; the other main-study rows do not).
  # The complete-data Pi score of an audited row has mean zero only over
  # the whole main study, so the rows of an internal audit carry their
  # design weights in it (a_w, normalised as in estimate_mc()): an audit
  # selected on the proxy then still estimates Pi, and without a prior the
  # estimate equals estimate_mc()'s. (With il_feedback = 1 the joint
  # likelihood needs no weights.)
  fb0 <- identical(as.numeric(control$il_feedback), 0)
  keep_pi <- rep(!fb0, n)
  a_w <- as.numeric(keep_pi)
  # unequal inclusion probabilities: the rows left out of the audit are
  # then not a random part of the main study, and the transport test uses
  # the observed-data Pi scores of every row instead of theirs
  pi_all <- FALSE
  if (fb0 && internal) {
    keep_pi[vb$index] <- TRUE
    a_w[vb$index] <- vb$d * sum(vb$w_v) / sum(vb$d * vb$w_v)
    pi_all <- diff(range(vb$d)) > 1e-8 * max(vb$d)
  }

  Hm <- outer(z_hat, 0:s, "==") * 1
  omega_fix <- NULL
  if (internal) {
    omega_fix <- matrix(NA_real_, n, K)
    omega_fix[vb$index, ] <- outer(vb$z, 0:s, "==") * 1
  }
  if (!internal) {
    dt <- vb$d * vb$n / sum(vb$d)
    Zv <- outer(vb$z, 0:s, "==") * 1
    Hv <- outer(vb$proxy, 0:s, "==") * 1
  }

  # Dirichlet(c T) log-prior on the columns of Pi when the estimate uses
  # shrinkage (estimator = "eb" or "dirichlet"): sum_jl c T_jl log Pi_jl.
  cc <- if (is.null(est$shrinkage)) 0 else est$shrinkage$c
  Tm <- if (is.null(est$shrinkage)) matrix(0, K, K) else est$shrinkage$T
  n_a <- if (has_mis) sum(con$m) else s * K   # Pi logits or model
  # pseudo-units of control_mc(misclass_prior = c), each weighing as much
  # as an audited unit of its class in these equations
  mprior <- if (has_mis) est$misclass$model$prior
  u_il <- if (!is.null(mprior)) {
    if (internal) .mc_mis_prior_unit(vb$z, (w * a_w)[vb$index], vb$w_v, K) else
      .mc_mis_prior_unit(vb$z, dt, rep(1, vb$n), K)
  }
  n_b <- s * q_w                     # prevalence logits or model coefficients
  b_cols <- q + n_a + seq_len(n_b)
  softmax_rows <- function(eta) {
    eta <- eta - apply(eta, 1L, max)
    ex <- exp(eta)
    ex / rowSums(ex)
  }
  unpack <- function(th) {
    a <- th[q + seq_len(n_a)]
    if (has_mis) {
      beta <- .mc_mis_beta(a, con, K, q_m)
      Pi <- NULL
    } else {
      beta <- NULL
      Pi <- apply(rbind(0, matrix(a, s, K)), 2,
                  function(v) exp(v - max(v)) / sum(exp(v - max(v))))
    }
    b <- th[b_cols]
    if (has_model) {
      alpha <- matrix(b, s, q_w)
      list(theta = th[seq_len(q)], Pi = Pi, beta = beta, alpha = alpha,
           P = .mc_prev_probs(alpha, w_main),
           P_v = if (v_prev) .mc_prev_probs(alpha, w_v) else NULL)
    } else {
      pi <- softmax_rows(matrix(c(0, b), 1L))[1L, ]
      list(theta = th[seq_len(q)], Pi = Pi, pi = pi,
           P = matrix(pi, n, K, byrow = TRUE),
           P_v = if (v_prev) matrix(pi, vb$n, K, byrow = TRUE) else NULL)
    }
  }
  Pi_logits <- function(Pi) {
    Pi <- pmax(Pi, 1e-8)
    Pi <- sweep(Pi, 2, colSums(Pi), "/")
    as.numeric(log(Pi[-1L, , drop = FALSE]) - rep(log(Pi[1L, ]), each = s))
  }
  pi_logits <- function(pi) {
    pi <- pmax(pi, 1e-8)
    log(pi[-1L] / sum(pi)) - log(pi[1L] / sum(pi))
  }
  # Score rows of the prevalence parameters from residuals R (rows x s).
  prev_scores <- function(R, wmat) {
    if (!has_model) return(R)
    out <- matrix(0, nrow(R), n_b)
    for (k in seq_len(q_w)) out[, (k - 1L) * s + seq_len(s)] <- R * wmat[, k]
    out
  }

  # P(Z_hat = z_hat_i | Z = l, v_i) for the main-study rows
  proxy_lik <- function(u) {
    if (has_mis) .mc_mis_at(u$beta, V_main, z_hat, K)
    else u$Pi[z_hat + 1L, , drop = FALSE]
  }

  # Main-study rows (internal validation rows use their true category).
  main_parts <- function(th, jac = FALSE) {
    u <- unpack(th)
    L <- proxy_lik(u)
    logprior <- log(L) + log(u$P)
    pp <- .mcglm_ec_parts(u$theta, model, logprior, w = w, jac = jac)
    om_obs <- pp$omega                 # posterior classes given (y, z_hat)
    U_obs <- if (internal) pp$U[vb$index, , drop = FALSE]
    if (internal) {
      model_v <- .mcglm_ec_subset(model, vb$index)
      pv <- .mcglm_ec_parts(u$theta, model_v, omega = omega_fix[vb$index, ],
                            w = w[vb$index], jac = jac)
      pp$U[vb$index, ] <- pv$U
      pp$omega[vb$index, ] <- omega_fix[vb$index, ]
      pp$loglik[vb$index] <- pv$loglik +
        log(L[cbind(vb$index, vb$z + 1L)]) +
        log(u$P[cbind(vb$index, vb$z + 1L)])
      if (jac) {
        pn <- .mcglm_ec_parts(u$theta, model_v, logprior[vb$index, , drop = FALSE],
                              w = w[vb$index], jac = TRUE)
        pp$J <- pp$J - pn$J + pv$J
      }
    }
    G <- matrix(0, n, q + n_a + n_b)
    G[, seq_len(q)] <- pp$U
    om <- pp$omega
    if (has_mis) {
      G[, q + seq_len(n_a)] <- .mc_mis_scores(u$beta, V_main, z_hat, om,
                                              con, K)
    } else {
      for (l in seq_len(K))
        G[, q + (l - 1L) * s + seq_len(s)] <- om[, l] *
          (Hm[, -1L, drop = FALSE] - rep(u$Pi[-1L, l], each = n))
    }
    G[, b_cols] <- prev_scores((om - u$P)[, -1L, drop = FALSE], w_main)
    G_pi <- NULL
    if (fb0) {   # the Pi scores left out, for the transport test
      cols <- q + seq_len(n_a)
      G_pi <- G[, cols, drop = FALSE]
      if (pi_all) {
        i <- vb$index   # audited rows as if their class were not known
        G_pi[i, ] <- if (has_mis)
          .mc_mis_scores(u$beta, V_main[i, , drop = FALSE], z_hat[i],
                         om_obs[i, , drop = FALSE], con, K)
        else do.call(cbind, lapply(seq_len(K), function(l)
          om_obs[i, l] * (Hm[i, -1L, drop = FALSE] -
                            rep(u$Pi[-1L, l], each = length(i)))))
      } else {
        G_pi[keep_pi, ] <- 0
      }
      G[, cols] <- G[, cols] * a_w
    }
    # Rows of the audited units of an internal audit as if they had not
    # been audited (observed-data scores; no Pi score with il_feedback = 0,
    # where only audited rows carry one): what the audit adds to a unit's
    # row is G[index, ] - G_obs, for the two-phase meat.
    G_obs <- NULL
    if (internal) {
      i <- vb$index
      G_obs <- matrix(0, length(i), ncol(G))
      G_obs[, seq_len(q)] <- U_obs
      oi <- om_obs[i, , drop = FALSE]
      if (!fb0) {
        if (has_mis) {
          G_obs[, q + seq_len(n_a)] <- .mc_mis_scores(
            u$beta, V_main[i, , drop = FALSE], z_hat[i], oi, con, K)
        } else {
          for (l in seq_len(K))
            G_obs[, q + (l - 1L) * s + seq_len(s)] <- oi[, l] *
              (Hm[i, -1L, drop = FALSE] - rep(u$Pi[-1L, l], each = length(i)))
        }
      }
      G_obs[, b_cols] <- prev_scores(
        (oi - u$P[i, , drop = FALSE])[, -1L, drop = FALSE],
        if (has_model) w_main[i, , drop = FALSE] else w_main)
    }
    list(G = G, G_pi = G_pi, G_obs = G_obs, loglik = pp$loglik, omega = om,
         omega_obs = om_obs, J = pp$J, u = u)
  }
  ext_rows <- function(th) {
    if (internal) return(NULL)
    u <- unpack(th)
    G <- matrix(0, vb$n, q + n_a + n_b)
    if (has_mis) {
      G[, q + seq_len(n_a)] <- .mc_mis_scores(u$beta, V_ext, vb$proxy,
                                              dt * Zv, con, K)
    } else {
      for (l in seq_len(K))
        G[, q + (l - 1L) * s + seq_len(s)] <- dt * Zv[, l] *
          (Hv[, -1L, drop = FALSE] - rep(u$Pi[-1L, l], each = vb$n))
    }
    if (v_prev)
      G[, b_cols] <- prev_scores(dt * (Zv - u$P_v)[, -1L, drop = FALSE], w_v)
    G
  }
  total_score <- function(th) {
    out <- colSums(w * main_parts(th)$G)
    if (!internal) out <- out + colSums(ext_rows(th))
    if (cc > 0)
      out[q + seq_len(n_a)] <- out[q + seq_len(n_a)] +
        .mc_shrink_penalty(unpack(th)$Pi, cc, Tm)
    if (!is.null(mprior))
      out[q + seq_len(n_a)] <- out[q + seq_len(n_a)] +
        .mc_mis_prior_score(unpack(th)$beta, mprior, con, K, u_il)
    out
  }
  # Analytic Jacobian of the score (Louis' identity). For main-study row i
  # with posterior class weights omega_il and complete-data scores S_il:
  #   dG_i/dth' = sum_l omega_il dS_il/dth' + sum_l omega_il S~_il S_il'
  #               - G~_i G_i',
  # where S~ keeps only the equations in use (the Pi block of rows that do
  # not inform Pi is dropped with il_feedback = 0); the complete-data second
  # derivatives are block-diagonal over (psi, tau), Pi and the prevalence.
  # a_rows: weight of each main row's Pi scores in the equations (0 when
  # they are left out); ext: include the external audit and the prior;
  # obs: use the posterior class weights given (y, z_hat) on every row, as
  # if no row had been audited (the transport test of a design-weighted
  # internal audit).
  wm_prev <- if (has_model) w_main else matrix(1, n, 1L)
  logit_hess <- function(P, wts, D) {
    # -sum_i wts_i (diag(p_i) - p_i p_i') (x) d_i d_i' for the non-reference
    # categories, in the layout (k - 1) s + j of prev_scores()
    qd <- ncol(D)
    H <- matrix(0, s * qd, s * qd)
    Pn <- P[, -1L, drop = FALSE]
    for (j in seq_len(s)) for (jj in j:s) {
      v <- -wts * Pn[, j] * Pn[, jj]
      if (j == jj) v <- v + wts * Pn[, j]
      B <- crossprod(D * v, D)
      ij <- (seq_len(qd) - 1L) * s + j
      ijj <- (seq_len(qd) - 1L) * s + jj
      H[ij, ijj] <- -B
      H[ijj, ij] <- -t(B)
    }
    H
  }
  Pi_hess <- function(Pi_l, tot)       # logits of one column of Pi
    -tot * (diag(Pi_l, s) - tcrossprod(Pi_l))
  mis_hess <- function(u, V, omega) {  # misclassification-model block
    off <- c(0L, cumsum(con$m))
    H <- matrix(0, n_a, n_a)
    for (l in seq_len(K)) {
      C <- con$C[[l]]
      i <- which(omega[, l] != 0)
      if (!length(i) || !ncol(C)) next
      Pc <- .mc_prev_probs(u$beta[[l]], V[i, , drop = FALSE])
      Hf <- logit_hess(Pc, omega[i, l], V[i, , drop = FALSE])
      j <- off[l] + seq_len(ncol(C))
      H[j, j] <- crossprod(C, Hf %*% C)
    }
    H
  }
  louis_jac <- function(th, a_rows = a_w, ext = TRUE, obs = FALSE) {
    u <- unpack(th)
    mp <- main_parts(th)
    om <- if (obs) mp$omega_obs else mp$omega
    cl <- .mcglm_ec_classes(u$theta, model)
    phi <- cl$s2
    resid <- model$y - cl$mu
    Q <- q + n_a + n_b
    a_cols <- q + seq_len(n_a)
    a_rows <- as.numeric(a_rows)
    J <- matrix(0, Q, Q)
    G_full <- matrix(0, n, Q)
    G_use <- matrix(0, n, Q)
    S_use <- vector("list", K)
    S_full <- vector("list", K)
    for (l in seq_len(K)) {
      S <- matrix(0, n, Q)
      xi <- cbind(matrix(0, n, s), model$x)
      if (l > 1L) xi[, l - 1L] <- 1
      S[, seq_len(p)] <- xi * (resid[, l] / phi)
      if (model$has_sigma) S[, q] <- resid[, l]^2 / phi - 1
      if (has_mis) {
        e_l <- matrix(0, n, K)
        e_l[, l] <- 1
        S[, a_cols] <- .mc_mis_scores(u$beta, V_main, z_hat, e_l, con, K)
      } else {
        S[, q + (l - 1L) * s + seq_len(s)] <- Hm[, -1L, drop = FALSE] -
          rep(u$Pi[-1L, l], each = n)
      }
      E <- matrix(0, n, K)
      E[, l] <- 1
      S[, b_cols] <- prev_scores((E - u$P)[, -1L, drop = FALSE], w_main)
      Su <- S
      Su[, a_cols] <- Su[, a_cols] * a_rows
      S_full[[l]] <- S
      S_use[[l]] <- Su
      G_full <- G_full + om[, l] * S
      G_use <- G_use + om[, l] * Su
      wl <- w * om[, l]
      J <- J + crossprod(Su * wl, S)
      # (psi, tau): second derivatives of the class log density
      J[seq_len(p), seq_len(p)] <- J[seq_len(p), seq_len(p)] -
        crossprod(xi * (wl * cl$mud[, l] / phi), xi)
      if (model$has_sigma) {
        cross <- -2 * colSums(xi * (wl * resid[, l] / phi))
        J[seq_len(p), q] <- J[seq_len(p), q] + cross
        J[q, seq_len(p)] <- J[q, seq_len(p)] + cross
        J[q, q] <- J[q, q] - 2 * sum(wl * resid[, l]^2 / phi)
      }
      if (!has_mis) {
        j <- q + (l - 1L) * s + seq_len(s)
        J[j, j] <- J[j, j] + Pi_hess(u$Pi[-1L, l], sum(wl * a_rows))
      }
    }
    J <- J - crossprod(G_use * w, G_full)
    if (has_mis)
      J[a_cols, a_cols] <- J[a_cols, a_cols] +
        mis_hess(u, V_main, om * (w * a_rows))
    J[b_cols, b_cols] <- J[b_cols, b_cols] + logit_hess(u$P, w, wm_prev)
    if (ext && !internal) {
      if (has_mis) {
        J[a_cols, a_cols] <- J[a_cols, a_cols] + mis_hess(u, V_ext, dt * Zv)
      } else {
        for (l in seq_len(K)) {
          j <- q + (l - 1L) * s + seq_len(s)
          J[j, j] <- J[j, j] + Pi_hess(u$Pi[-1L, l], sum(dt * Zv[, l]))
        }
      }
      if (v_prev)
        J[b_cols, b_cols] <- J[b_cols, b_cols] +
          logit_hess(u$P_v, dt, if (has_model) w_v else matrix(1, vb$n, 1L))
    }
    if (ext && cc > 0 && !has_mis)
      for (l in seq_len(K)) {
        j <- q + (l - 1L) * s + seq_len(s)
        J[j, j] <- J[j, j] + Pi_hess(u$Pi[-1L, l], cc * sum(Tm[, l]))
      }
    if (ext && !is.null(mprior))
      J[a_cols, a_cols] <- J[a_cols, a_cols] -
        .mc_mis_prior_info(u$beta, mprior, con, K, u_il)
    J
  }
  total_jac <- function(th) {
    J <- tryCatch(louis_jac(th), error = function(e) NULL)
    if (is.null(J) || !all(is.finite(J))) J <- .mc_num_jacobian(total_score, th)
    J
  }

  total_loglik <- function(mp, u) {
    ll <- sum(w * mp$loglik) + if (cc > 0) sum(cc * Tm * log(u$Pi)) else 0
    if (!is.null(mprior))
      ll <- ll + .mc_mis_prior_loglik(u$beta, mprior, K, u_il)
    if (!internal) {
      L_v <- if (has_mis)
        .mc_mis_at(u$beta, V_ext, vb$proxy, K)[cbind(seq_len(vb$n),
                                                     vb$z + 1L)]
      else u$Pi[cbind(vb$proxy + 1L, vb$z + 1L)]
      ll <- ll + sum(dt * log(L_v))
      if (v_prev) ll <- ll + sum(dt * log(u$P_v[cbind(seq_len(vb$n), vb$z + 1L)]))
    }
    ll
  }

  # EM: closed-form M-step for Pi (weighted logits per true class with a
  # misclassification model), closed form (constant) or weighted
  # nnet::multinom (prevalence model) for the prevalence, weighted GLM for
  # (psi, tau).
  par_est <- est$map(est$eta)
  cell_logits <- function(Pc)          # K x q class shares -> (K - 1) x q
    as.numeric(apply(Pc, 2L, pi_logits))
  b_start <- if (!has_model) pi_logits(unname(est$pi)) else
    if (is.null(cells)) as.numeric(par_est$alpha) else
      cell_logits(unclass(par_est$alpha))
  th <- c(.mcglm_ec_start(psi_naive, model, xi_hat, wt),
          if (has_mis) unname(est$eta[est$blocks$Pi]) else
            Pi_logits(unname(est$Pi)),
          b_start)
  mis_mstep <- function(om) {
    unlist(lapply(seq_len(K) - 1L, function(l) {
      code <- ((z_hat - l) %% K)[keep_pi]
      V <- V_main[keep_pi, , drop = FALSE]
      wts <- (w * a_w * om[, l + 1L])[keep_pi]
      if (!internal) {
        j <- vb$z == l
        code <- c(code, (vb$proxy[j] - l) %% K)
        V <- rbind(V, V_ext[j, , drop = FALSE])
        wts <- c(wts, dt[j])
      }
      .mc_mis_fit(code, V, wts, K, con, l,
                  prior = .mc_mis_prior_data(mprior, l, u_il))
    }))
  }
  em_run <- function(th, tol, maxit = 500L) {
    ll_old <- -Inf
    for (it in seq_len(maxit)) {
      mp <- main_parts(th)
      om <- mp$omega
      if (has_mis) {
        a_new <- mis_mstep(om)
      } else {
        cnt <- crossprod((Hm * (w * a_w))[keep_pi, , drop = FALSE],
                         om[keep_pi, , drop = FALSE]) + cc * Tm  # K x K: [j, l]
        if (!internal) cnt <- cnt + crossprod(Hv * dt, Zv)
        a_new <- Pi_logits(sweep(cnt, 2, colSums(cnt), "/"))
      }
      if (!is.null(cells)) {
        pc <- crossprod(w_main, w * om)
        if (v_prev) pc <- pc + crossprod(w_v, dt * Zv)
        b_new <- cell_logits(t(pc / rowSums(pc)))
      } else if (has_model) {
        codes <- rep(0:s, each = n)
        design <- w_main[rep(seq_len(n), K), , drop = FALSE]
        wts <- as.numeric(w * om)
        if (v_prev) {
          codes <- c(codes, vb$z)
          design <- rbind(design, w_v)
          wts <- c(wts, dt)
        }
        b_new <- as.numeric(.mc_multinom(codes, design, wts, K))
      } else {
        pc <- colSums(w * om)
        if (v_prev) pc <- pc + colSums(dt * Zv)
        b_new <- pi_logits(pc / sum(pc))
      }
      th_psi <- .mcglm_ec_mstep(th[seq_len(q)], model, om, w)
      th <- c(th_psi, a_new, b_new)
      ll <- total_loglik(main_parts(th), unpack(th))
      if (abs(ll - ll_old) < tol * (1 + abs(ll))) break
      ll_old <- ll
    }
    list(th = th, it = it)
  }
  newton <- function(th)
    nleqslv::nleqslv(th, function(t) total_score(t) / sum(w),
                     jac = function(t) total_jac(t) / sum(w),
                     control = list(maxit = 100, ftol = 1e-10))
  # With an error cell that the audit did not see, Pi sits near the
  # boundary and nleqslv can stop on its step criterion (termcd 4 or 5) at
  # a root, with max |score| / N just above ftol. Such a fit is accepted
  # when the score is small and a further Newton step would move no
  # regression coefficient by more than 0.1% of its standard error (from
  # the inverse information): at such roots the step is 1e-12 to 2e-4
  # standard errors, while on a likelihood ridge towards a boundary
  # solution, where the score is small too, it is 0.4 to 1.
  solved <- function(sol) {
    if (sol$termcd <= 2) return(TRUE)
    if (!all(is.finite(sol$x)) || !all(is.finite(sol$fvec)) ||
        max(abs(sol$fvec)) >= 1e-6)
      return(FALSE)
    Ji <- tryCatch(solve(total_jac(sol$x)), error = function(e) NULL)
    if (is.null(Ji)) return(FALSE)
    cf <- seq_len(p)
    step <- drop(Ji %*% total_score(sol$x))[cf]
    v <- -diag(Ji)[cf]
    all(is.finite(step)) && all(is.finite(v) & v > 0) &&
      max(abs(step) / sqrt(v)) < 1e-3
  }
  # EM to a moderate tolerance, then Newton with the analytic Jacobian; if
  # Newton fails, EM to a tight tolerance and Newton again
  em <- em_run(th, 1e-6)
  sol <- newton(em$th)
  it <- em$it
  if (!solved(sol)) {
    em <- em_run(em$th, 1e-11)
    it <- it + em$it
    sol <- newton(em$th)
  }
  il_converged <- solved(sol)
  if (!il_converged)
    warning("IL solver did not converge (termcd = ", sol$termcd,
            ", max |score| / N = ", signif(max(abs(sol$fvec)), 2), ")",
            call. = FALSE)
  th <- sol$x

  A <- total_jac(th)
  # Meat: for an internal audit the rows are split into what a unit
  # contributes whether audited or not and what its audit adds, so that an
  # audit of fixed size per stratum gets its two-phase variance
  # (.mc_meat(phase2 = TRUE)); G_m and G_v are the merged rows and zeros
  # for the transport test, which uses the unit-level meat.
  mp_fit <- main_parts(th)
  G_m <- mp_fit$G
  G_v <- if (internal) matrix(0, vb$n, ncol(G_m)) else ext_rows(th)
  vb_meat <- vb
  if (!internal) vb_meat$w_v <- rep(1, vb$n)
  # estimator = "eb": the prior's target and concentration are estimated
  # from the audit (and the main study's proxies for target = "main");
  # their rows sum to zero and enter the meat only (.mc_shrink_penalty_rows)
  sh_rows <- if (cc > 0 && !has_mis)
    .mc_shrink_penalty_rows(est, unpack(th)$Pi, z_hat, w)
  a_cols <- q + seq_len(n_a)
  G_main <- G_m
  if (!is.null(sh_rows$m)) G_main[, a_cols] <- G_main[, a_cols] + sh_rows$m
  if (internal) {
    G_add <- G_m[vb$index, , drop = FALSE] - mp_fit$G_obs
    if (!is.null(sh_rows))
      G_add[, a_cols] <- G_add[, a_cols] + sh_rows$v
    G_main[vb$index, ] <- G_main[vb$index, , drop = FALSE] -
      G_m[vb$index, , drop = FALSE] + mp_fit$G_obs
    B <- .mc_meat(G_main, G_add, vb_meat, w, n, phase2 = TRUE)
  } else {
    G_ext <- G_v
    if (!is.null(sh_rows))
      G_ext[, a_cols] <- G_ext[, a_cols] + vb$w_v * sh_rows$v
    B <- .mc_meat(G_main, G_ext, vb_meat, w, n)
  }
  Q <- length(th)
  B_prior <- NULL
  if (!is.null(mprior)) {
    B_prior <- matrix(0, Q, Q)
    B_prior[q + seq_len(n_a), q + seq_len(n_a)] <-
      .mc_mis_prior_info(unpack(th)$beta, mprior, con, K, u_il^2)
    B <- B + B_prior
  }
  # A given target matrix with the concentration at its upper bound: Pi is
  # the target, and the prior's curvature (1e6 pseudo-units) would report
  # it as known. The covariance leaves that curvature out of the bread,
  # i.e. it is the one of the fit without the prior, at the target
  # (.mc_shrink_at_target).
  A_v <- A
  if (cc > 0 && !has_mis && .mc_shrink_at_target(est$shrinkage)) {
    Pi_fit <- unpack(th)$Pi
    for (l in seq_len(K)) {
      j <- q + (l - 1L) * s + seq_len(s)
      A_v[j, j] <- A_v[j, j] - Pi_hess(Pi_fit[-1L, l], cc * sum(Tm[, l]))
    }
  }
  if (control$variance == "conditional") {
    V <- matrix(NA_real_, Q, Q)
    V[seq_len(q), seq_len(q)] <- .mc_sandwich_or_na(
      A_v[seq_len(q), seq_len(q), drop = FALSE],
      B[seq_len(q), seq_len(q), drop = FALSE], "IL")
  } else {
    V <- .mc_sandwich_or_na(A_v, B, "IL")
  }

  # Jacobian of the sum of the left-out Pi scores (main_parts()$G_pi)
  left_out_jac <- function(th)
    louis_jac(th, a_rows = if (pi_all) rep(1, n) else 1 - keep_pi,
              ext = FALSE, obs = pi_all)[q + seq_len(n_a), , drop = FALSE]
  # testing hook: compare the analytic and numerical Jacobians
  hook <- getOption("mismeasured.check_il_jacobian")
  if (is.function(hook))
    hook(list(analytic = louis_jac(th),
                numeric = .mc_num_jacobian(total_score, th),
                pi_rows = if (fb0) list(
                  analytic = left_out_jac(th),
                  numeric = .mc_num_jacobian(function(t)
                    colSums(w * main_parts(t)$G_pi), th))))
  transport <- NULL
  if (fb0) {
    G_th <- tryCatch(left_out_jac(th), error = function(e) NULL)
    if (is.null(G_th) || !all(is.finite(G_th)))
      G_th <- .mc_num_jacobian(function(t) colSums(w * main_parts(t)$G_pi),
                               th)
    # Evaluate the score test at the fit under the null hypothesis (the
    # main study shares the audit's Pi: every row informs Pi, with no
    # design weights, as with il_feedback = 1), so that its variance does
    # not use the audit's own noisy Pi; at the restricted fit only if that
    # fit fails (see mc-transport.R). The closures above read keep_pi, a_w,
    # fb0 and u_il, which are switched to the joint fit and back.
    a_cols <- q + seq_len(n_a)
    binary_y <- model$family$family == "binomial"
    restricted <- list(keep_pi = keep_pi, a_w = a_w, u_il = u_il)
    keep_pi <- rep(TRUE, n)
    a_w <- rep(1, n)
    fb0 <- FALSE
    if (!is.null(mprior) && internal)
      u_il <- .mc_mis_prior_unit(vb$z, w[vb$index], vb$w_v, K)
    null_fit <- tryCatch({
      # The restricted fit can sit at a zero of Pi (an error type that the
      # audit did not see), where the joint likelihood's EM and Newton
      # steps do not move: restart from a Pi pulled away from the boundary.
      # A fit whose score is zero to solver precision is accepted whatever
      # the solver's exit code (an estimate on the boundary of Pi ends with
      # a step, not a function, criterion).
      solved <- function(sol) sol$termcd <= 2 ||
        (all(is.finite(sol$x)) &&
           max(abs(total_score(sol$x))) < 1e-6 * sum(w))
      sol0 <- newton(th)
      if (!solved(sol0)) sol0 <- newton(em_run(th, 1e-9)$th)
      if (!solved(sol0) && !has_mis) {
        th_s <- th
        Pi_s <- unpack(th)$Pi + 0.01
        th_s[a_cols] <- Pi_logits(sweep(Pi_s, 2, colSums(Pi_s), "/"))
        sol0 <- newton(em_run(th_s, 1e-9)$th)
      }
      if (!solved(sol0)) stop("no convergence")
      th0 <- sol0$x
      G0 <- main_parts(th0)$G
      A0 <- total_jac(th0)
      if (!all(is.finite(A0))) stop("not finite")
      B0 <- NULL
      if (!is.null(mprior)) {
        B0 <- matrix(0, Q, Q)
        B0[a_cols, a_cols] <- .mc_mis_prior_info(unpack(th0)$beta, mprior,
                                                 con, K, u_il^2)
      }
      list(th = th0, A = A0, G_m = G0,
           G_v = if (internal) matrix(0, vb$n, ncol(G0)) else ext_rows(th0),
           B_prior = B0)
    }, error = function(e) NULL)
    keep_pi <- restricted$keep_pi
    a_w <- restricted$a_w
    u_il <- restricted$u_il
    fb0 <- TRUE
    # the Pi scores tested, at the null fit: those of the rows left out of
    # the audit or, with unequal inclusion probabilities (pi_all), the
    # observed-data scores of every row
    if (!is.null(null_fit)) null_fit <- tryCatch({
      null_fit$S <- main_parts(null_fit$th)$G_pi
      null_fit$G_th <- left_out_jac(null_fit$th)
      if (!all(is.finite(null_fit$G_th)) || !all(is.finite(null_fit$S)))
        stop("not finite")
      null_fit
    }, error = function(e) NULL)
    if (!is.null(null_fit))
      transport <- .mcglm_il_transport_test(
        null_fit$A, null_fit$G_m, null_fit$G_v, vb_meat, w, n, null_fit$S,
        null_fit$G_th, n_a, K, s, has_mis, est, null_fit$B_prior,
        evaluated = "null",
        binary = binary_y)
    if (is.null(transport))
      transport <- .mcglm_il_transport_test(A, G_m, G_v, vb_meat, w, n,
                                            main_parts(th)$G_pi, G_th, n_a,
                                            K, s, has_mis, est, B_prior,
                                            binary = binary_y)
  }
  u <- unpack(th)
  # Delta method from the logits to the reported nuisance parameters (free
  # entries of Pi or the misclassification-model coefficients, then pi or
  # the prevalence-model coefficients).
  # (saturated prevalence designs: the class shares of each cell, as in
  # estimate_mc(), but all of them)
  to_eta <- function(lg) {
    uu <- unpack(c(th[seq_len(q)], lg))
    c(if (has_mis) lg[seq_len(n_a)] else as.numeric(uu$Pi[-1L, , drop = FALSE]),
      if (!has_model) uu$pi[-1L] else if (is.null(cells))
        as.numeric(uu$alpha) else
          as.numeric(apply(rbind(0, uu$alpha), 2L, function(v)
            exp(v - max(v)) / sum(exp(v - max(v))))[-1L, , drop = FALSE]))
  }
  Jp <- .mc_num_jacobian(to_eta, th[-seq_len(q)])
  V_eta <- Jp %*% V[-seq_len(q), -seq_len(q), drop = FALSE] %*% t(Jp)
  eta_names <- names(est$eta)
  if (!has_model && est$prevalence$method == "inverse")
    eta_names <- NULL
  if (!is.null(cells))
    eta_names <- c(eta_names[est$blocks$Pi],
                   if (q_w == 1L) sprintf("pi[%d]", seq_len(s)) else
                     as.vector(outer(seq_len(s), cells$labels,
                                     function(l, k) sprintf("pi[%d,%s]", l, k))))
  if (is.null(eta_names) || length(eta_names) != nrow(V_eta))
    eta_names <- c(as.vector(outer(seq_len(s), 0:s,
                                   function(j, l) sprintf("Pi[%d,%d]", j, l))),
                   sprintf("pi[%d]", seq_len(s)))
  dimnames(V_eta) <- list(eta_names, eta_names)
  lev <- est$levels
  Pi <- u$Pi
  if (has_mis)   # average over the main-study rows, as in estimate_mc()
    Pi <- .mc_average_par(list(alpha = u$alpha, beta = u$beta),
                          list(prev = list(main = w_main),
                               mis = list(main = V_main)), K,
                          w_main = w)$Pi
  dimnames(Pi) <- list(z_hat = lev, z = lev)
  pi <- stats::setNames(if (has_model) colSums(w * u$P) / sum(w) else u$pi,
                        lev)
  W <- NULL
  if (!has_model) {
    W <- .mcglm_predictive_matrix(u$Pi, u$pi)
    dimnames(W) <- list(z_hat = lev, z = lev)
  }
  list(coefficients = th[seq_len(p)],
       vcov = V[seq_len(p), seq_len(p), drop = FALSE],
       sigma = if (model$has_sigma) exp(th[p + 1L]) else NULL,
       converged = il_converged, termcd = sol$termcd,
       iterations = sol$iter, em_iterations = it,
       transport_test = transport,
       nuisance = list(Pi = Pi, pi_z = pi, W = W,
                       alpha = if (has_model) u$alpha else NULL,
                       beta = u$beta,
                       eta = stats::setNames(to_eta(th[-seq_len(q)]),
                                             eta_names),
                       vcov = V_eta,
                       sigma = if (model$has_sigma) exp(th[p + 1L]) else NULL,
                       prevalence = if (internal) "joint" else prev_mode,
                       variance = control$variance))
}
