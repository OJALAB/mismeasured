# =========================================================================
# Shared extrapolation and variance estimation utilities
# =========================================================================

#' Extrapolate SIMEX estimates to lambda = -1
#' @keywords internal
extrapolate_simex <- function(lambda, estimates, method) {
  p <- ncol(estimates)
  nms <- colnames(estimates)
  coefs <- numeric(p)
  models <- vector("list", p)

  for (j in seq_len(p)) {
    y_j <- estimates[, j]
    dat <- data.frame(lambda = lambda, y = y_j)

    if (method == "linear") {
      fit <- lm(y ~ lambda, data = dat)
    } else if (method == "quadratic") {
      fit <- lm(y ~ lambda + I(lambda^2), data = dat)
    } else {
      # loglinear: log(y + offset) ~ lambda
      offset <- 0
      if (min(y_j) <= 0) offset <- abs(min(y_j)) + 1
      dat$y_adj <- log(y_j + offset)
      fit <- lm(y_adj ~ lambda, data = dat)
      attr(fit, "loglinear_offset") <- offset
    }

    models[[j]] <- fit
    coefs[j] <- predict_at_minus1(fit, method)
  }

  names(coefs) <- nms
  names(models) <- nms
  list(coefficients = coefs, model = models)
}


#' Predict extrapolation model at lambda = -1
#' @keywords internal
predict_at_minus1 <- function(fit, method) {
  nd <- data.frame(lambda = -1)
  if (method == "loglinear") {
    offset <- attr(fit, "loglinear_offset")
    if (is.null(offset)) offset <- 0
    exp(stats::predict(fit, newdata = nd)) - offset
  } else {
    stats::predict(fit, newdata = nd)
  }
}


#' Scale of the simulation variance under frequency weights
#'
#' The simulated refits draw one error (or one resampled category) per
#' row. A row with frequency weight \eqn{w} stands for \eqn{w} units, each
#' of which would get its own draw, so the between-replicate covariance of
#' the weighted refits, of order \eqn{\sum w_i^2 v_i}, is larger than that
#' of the expanded data, \eqn{\sum w_i v_i}. Whole-number weights are
#' expanded before fitting (\code{.simex_expand}) and need no correction;
#' for weights that are left to the weighted algorithm the covariance is
#' multiplied by \eqn{\sum w / \sum w^2}, which is the ratio of the two when
#' the weights are unrelated to the per-row simulation variances
#' \eqn{v_i}.
#' @param freq frequency weights or \code{NULL}.
#' @keywords internal
.simex_sim_scale <- function(freq) {
  if (is.null(freq)) return(1)
  freq <- as.numeric(freq)
  sum(freq) / sum(freq^2)
}

#' Jackknife variance estimation for MC-SIMEX
#'
#' Computes Var_jk = Var_model - Var_sim at each lambda, then extrapolates
#' each variance element to lambda = -1.
#'
#' The model variance is a sandwich whose middle matrix sums the squared
#' scores of the independent units. \code{wt} are the prior weights of the
#' naive fit, \code{wt = freq * trials}: \code{freq} are the user's
#' frequency weights (a row stands for \code{freq} independent units) and
#' \code{trials} the binomial denominators of a \code{cbind()} response,
#' for which \code{y} is the success proportion. The score of one unit is
#' then \code{trials * (y - mu) * x}, so its square carries
#' \code{trials^2}; weighting the squared proportion residual by \code{wt}
#' alone understated the variance by the factor \code{trials}.
#' @keywords internal
jackknife_variance_mcsimex <- function(theta_list, psi_naive, naive_fit,
                                       lambda, jk_method, fam, xi_hat, y, wt,
                                       freq = NULL) {
  sim_scale <- .simex_sim_scale(freq)
  p <- length(psi_naive)
  n_lambda <- length(lambda)
  N <- sum(wt)
  n <- length(y)
  if (is.null(freq)) freq <- rep(1, n)
  # weight of the squared residual: freq * trials^2 = wt * trials
  wt2 <- wt * (wt / freq)

  # Naive (lambda = 0): sandwich variance
  eta0 <- as.numeric(xi_hat %*% psi_naive)
  w0 <- fam$mu.eta(eta0)
  eps0 <- y - fam$linkinv(eta0)
  A0 <- crossprod(xi_hat * (wt * w0), xi_hat) / N
  C0 <- crossprod(xi_hat * (wt2 * eps0), xi_hat * eps0) / N
  A0_inv <- tryCatch(solve(A0), error = function(e) MASS::ginv(A0))
  Var_naive <- A0_inv %*% C0 %*% A0_inv / N

  Var_jk_list <- vector("list", n_lambda)

  for (l in seq_len(n_lambda)) {
    theta_mat <- theta_list[[l]]
    B_l <- nrow(theta_mat)

    # Empirical covariance of B estimates (sample, matching
    # jackknife_variance_simex), on the scale of one draw per unit
    Var_sim <- cov(theta_mat) * sim_scale

    # Approximate model variance at mean estimate via sandwich
    psi_mean <- colMeans(theta_mat)
    eta_m <- as.numeric(xi_hat %*% psi_mean)
    w_m <- fam$mu.eta(eta_m)
    eps_m <- y - fam$linkinv(eta_m)
    A_m <- crossprod(xi_hat * (wt * w_m), xi_hat) / N
    C_m <- crossprod(xi_hat * (wt2 * eps_m), xi_hat * eps_m) / N
    A_m_inv <- tryCatch(solve(A_m), error = function(e) MASS::ginv(A_m))
    Var_model <- A_m_inv %*% C_m %*% A_m_inv / N

    Var_jk_list[[l]] <- Var_model - Var_sim
  }

  # Extrapolate each p*p variance element to lambda = -1
  all_lambda <- c(0, lambda)
  n_elem <- p * p
  var_matrix <- matrix(0, n_lambda + 1, n_elem)
  var_matrix[1, ] <- as.numeric(Var_naive)
  for (l in seq_len(n_lambda)) {
    var_matrix[l + 1, ] <- as.numeric(Var_jk_list[[l]])
  }

  var_simex <- numeric(n_elem)
  for (j in seq_len(n_elem)) {
    dat <- data.frame(lambda = all_lambda, y = var_matrix[, j])
    if (jk_method == "linear") {
      fit <- lm(y ~ lambda, data = dat)
    } else if (jk_method == "quadratic") {
      fit <- lm(y ~ lambda + I(lambda^2), data = dat)
    } else {
      offset <- 0
      if (min(dat$y) <= 0) offset <- abs(min(dat$y)) + 1
      dat$y <- log(dat$y + offset)
      fit <- lm(y ~ lambda, data = dat)
      attr(fit, "loglinear_offset") <- offset
    }
    var_simex[j] <- predict_at_minus1(fit, jk_method)
  }

  matrix(var_simex, p, p)
}


#' Jackknife variance estimation for SIMEX (continuous measurement error)
#'
#' Computes Var_model (mean of model-based vcov across B refits) minus Var_sim
#' (empirical covariance of B coefficient estimates) at each lambda, then
#' extrapolates to lambda = -1.
#'
#' This follows the Stefanski & Cook (1995) measurement-error jackknife,
#' where Var_model at each
#' lambda is the average of vcov(glm_b) across the B simulation replicates.
#' The per-lambda model vcov averages are computed in C++ and passed in via
#' \code{vcov_model_list}.
#'
#' With frequency weights the gaussian dispersion divides by the sum of the
#' weights minus the number of coefficients, as for the expanded data;
#' \code{Var_naive} carries the naive covariance on that scale
#' (\code{glm()} divides by the number of rows minus the number of
#' coefficients).
#' @keywords internal
jackknife_variance_simex <- function(theta_list, naive_fit, lambda,
                                     jk_method, vcov_model_list = NULL,
                                     Var_naive = NULL, sim_scale = 1) {
  p <- length(coef(naive_fit))
  n_lambda <- length(lambda)

  # Naive model variance (lambda = 0); the caller supplies it when the
  # glm() covariance needs the frequency-weight degrees of freedom
  if (is.null(Var_naive)) Var_naive <- vcov(naive_fit)

  Var_jk_list <- vector("list", n_lambda)

  for (l in seq_len(n_lambda)) {
    theta_mat <- theta_list[[l]]

    # Empirical covariance of B estimates, on the scale of one simulated
    # error per unit (see .simex_sim_scale)
    Var_sim <- cov(theta_mat) * sim_scale

    # Average model-based variance across B refits (from C++)
    Var_model <- vcov_model_list[[l]]

    Var_jk_list[[l]] <- Var_model - Var_sim
  }

  # Extrapolate
  all_lambda <- c(0, lambda)
  n_elem <- p * p
  var_matrix <- matrix(0, n_lambda + 1, n_elem)
  var_matrix[1, ] <- as.numeric(Var_naive)
  for (l in seq_len(n_lambda)) {
    var_matrix[l + 1, ] <- as.numeric(Var_jk_list[[l]])
  }

  var_simex <- numeric(n_elem)
  for (j in seq_len(n_elem)) {
    dat <- data.frame(lambda = all_lambda, y = var_matrix[, j])
    if (jk_method == "linear") {
      fit <- lm(y ~ lambda, data = dat)
    } else if (jk_method == "quadratic") {
      fit <- lm(y ~ lambda + I(lambda^2), data = dat)
    } else {
      offset <- 0
      if (min(dat$y) <= 0) offset <- abs(min(dat$y)) + 1
      dat$y <- log(dat$y + offset)
      fit <- lm(y ~ lambda, data = dat)
      attr(fit, "loglinear_offset") <- offset
    }
    var_simex[j] <- predict_at_minus1(fit, jk_method)
  }

  matrix(var_simex, p, p)
}


#' Distribution code from family object
#' @keywords internal
family_to_dist_code <- function(family_obj) {
  fam_name <- family_obj$family
  code <- switch(fam_name,
    gaussian = 1L,
    poisson  = 2L,
    binomial = 3L,
    stop("Unsupported family: ", fam_name,
         ". Supported: gaussian, poisson, binomial.")
  )
  # The C++ refits receive only this code and always use the canonical
  # link, so a non-canonical link (e.g. probit) would silently be fitted
  # as the canonical one.
  .check_canonical_link(family_obj)
  code
}

#' Reject non-canonical links (fitting code assumes the canonical score)
#' @keywords internal
.check_canonical_link <- function(family_obj) {
  canonical <- switch(family_obj$family,
    gaussian = "identity", poisson = "log", binomial = "logit",
    NULL)
  if (!is.null(canonical) && !identical(family_obj$link, canonical))
    stop("Non-canonical link '", family_obj$link, "' for family '",
         family_obj$family, "' is not supported; the correction methods ",
         "assume the canonical link ('", canonical, "') and would ",
         "silently fit it instead.", call. = FALSE)
  invisible(TRUE)
}
