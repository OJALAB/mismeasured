# Tests for blockwise standard-proportion fallback when any block of H_eta
# (rho, p01, p10) is singular, degenerate, separated, or rank-deficient.

.hybrid_fd_stacked_vcov <- function(fit, method_name, y, z_hat, x, w_main,
                                    val_z, val_zh, w_val, index = NULL) {
  fam    <- mismeasured:::.normalize_family(fit$family)
  n      <- length(y)
  nv     <- length(val_z)
  psi    <- unname(stats::coef(fit, method = method_name))
  p      <- length(psi)
  xi_hat <- cbind(z_hat, x)
  bt     <- fit$validation$block_type

  theta_list <- list()
  s_list     <- list()
  idx0 <- which(val_z == 0L)
  idx1 <- which(val_z == 1L)

  if (bt[["rho"]] == "logit") {
    eta_r <- fit$validation$eta$rho
    rho_v <- as.numeric(stats::plogis(w_val %*% eta_r))
    H_r   <- crossprod(w_val * (rho_v * (1 - rho_v)), w_val) / nv
    theta_list$rho <- eta_r
    s_list$rho     <- (w_val * (val_z - rho_v)) %*% solve(H_r)
  } else {
    p_r <- mean(val_z)
    theta_list$rho <- p_r
    s_list$rho     <- matrix(val_z - p_r, nv, 1L)
  }

  if (bt[["p01"]] == "logit") {
    eta_01 <- fit$validation$eta$p01
    p01_v  <- as.numeric(stats::plogis(w_val %*% eta_01))
    H_01   <- crossprod(w_val * ((1 - val_z) * p01_v * (1 - p01_v)), w_val) / nv
    theta_list$p01 <- eta_01
    s_list$p01     <- (w_val * ((1 - val_z) * (val_zh - p01_v))) %*% solve(H_01)
  } else {
    p_01 <- mean(val_zh[idx0])
    theta_list$p01 <- p_01
    s_list$p01     <- matrix((1 - val_z) * (val_zh - p_01) / (length(idx0) / nv), nv, 1L)
  }

  if (bt[["p10"]] == "logit") {
    eta_10 <- fit$validation$eta$p10
    p10_v  <- as.numeric(stats::plogis(w_val %*% eta_10))
    H_10   <- crossprod(w_val * (val_z * p10_v * (1 - p10_v)), w_val) / nv
    theta_list$p10 <- eta_10
    s_list$p10     <- (w_val * (val_z * (1L - val_zh - p10_v))) %*% solve(H_10)
  } else {
    p_10 <- mean(1L - val_zh[idx1])
    theta_list$p10 <- p_10
    s_list$p10     <- matrix(val_z * (1L - val_zh - p_10) / (length(idx1) / nv), nv, 1L)
  }

  theta0  <- unlist(theta_list, use.names = FALSE)
  s_ref   <- do.call(cbind, s_list)
  lens    <- vapply(theta_list, length, integer(1L))
  offs    <- c(0L, cumsum(lens))
  is_pvec <- rep(bt == "proportion", lens)

  unpack_probs <- function(th) {
    t_rho <- th[(offs[1] + 1L):offs[2]]
    t_01  <- th[(offs[2] + 1L):offs[3]]
    t_10  <- th[(offs[3] + 1L):offs[4]]
    list(
      rho = if (bt[["rho"]] == "logit") as.numeric(stats::plogis(w_main %*% t_rho)) else rep(t_rho, n),
      p01 = if (bt[["p01"]] == "logit") as.numeric(stats::plogis(w_main %*% t_01))  else rep(t_01, n),
      p10 = if (bt[["p10"]] == "logit") as.numeric(stats::plogis(w_main %*% t_10))  else rep(t_10, n)
    )
  }

  eval_phi <- function(psi_v, th) {
    pr <- unpack_probs(th)
    if (method_name == "cs") {
      c1 <- pr$p01 * (1 - pr$rho)
      c2 <- c1 - pr$p10 * pr$rho
      resid <- y - fam$linkinv(as.numeric(xi_hat %*% psi_v))
      xi_hat * resid - mismeasured:::.mcglm_compute_m_bin(psi_v, x, fam$linkinv, c1, c2)
    } else if (method_name == "sub") {
      pi_s <- mismeasured:::.sub_posterior_bin(z_hat, pr$p01, pr$p10, pr$rho)
      mismeasured:::.sub_phi_bin(psi_v, y, xi_hat, x, pi_s, fam)
    } else {
      x_akn <- as.matrix((z_hat - pr$p01) / (1 - pr$p01 - pr$p10))
      mismeasured:::.akn_phi(psi_v, y, x_akn, x, 2L, fam)
    }
  }

  Phi0 <- eval_phi(psi, theta0)
  eps  <- 1e-6

  J_num <- matrix(0, p, p)
  for (j in seq_len(p)) {
    dp <- numeric(p); dp[j] <- eps
    J_num[, j] <- (colMeans(eval_phi(psi + dp, theta0)) -
                   colMeans(eval_phi(psi - dp, theta0))) / (2 * eps)
  }

  d_th  <- length(theta0)
  D_num <- matrix(0, p, d_th)
  for (k in seq_len(d_th)) {
    dt <- numeric(d_th); dt[k] <- eps
    if (is_pvec[k] && theta0[k] - eps < 0) {
      D_num[, k] <- (colMeans(eval_phi(psi, theta0 + dt)) - colMeans(Phi0)) / eps
    } else if (is_pvec[k] && theta0[k] + eps > 1) {
      D_num[, k] <- (colMeans(Phi0) - colMeans(eval_phi(psi, theta0 - dt))) / eps
    } else {
      D_num[, k] <- (colMeans(eval_phi(psi, theta0 + dt)) -
                     colMeans(eval_phi(psi, theta0 - dt))) / (2 * eps)
    }
  }

  S <- crossprod(Phi0) / n
  U <- s_ref %*% t(D_num)
  S <- S + (n / nv) * crossprod(U) / nv
  if (!is.null(index)) {
    phi_v <- Phi0[index, , drop = FALSE]
    phi_v <- sweep(phi_v, 2L, colMeans(phi_v))
    cross <- crossprod(phi_v, U) / nv
    S <- S + cross + t(cross)
  }
  Ji <- solve(J_num)
  Ji %*% S %*% t(Ji) / n
}


test_that("exact classification (p01 = p10 = 0) falls back cleanly and matches oracle GLM", {
  set.seed(20261)
  n  <- 500L
  nv <- 180L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.6 * x1))

  for (fam in c("gaussian", "poisson", "binomial")) {
    lp <- 0.8 * z - 0.5 + 0.6 * x1
    y <- switch(
      fam,
      gaussian = lp + stats::rnorm(n, 0, 0.5),
      poisson  = stats::rpois(n, exp(lp)),
      binomial = stats::rbinom(n, 1L, stats::plogis(lp))
    )

    # Internal validation
    val_int <- list(z = z[seq_len(nv)], index = seq_len(nv))
    warns <- character()
    fit_int <- withCallingHandlers(
      mcglm(y, z_hat = z, x = x, family = fam,
            method = c("naive", "cs", "cs_akn", "sub"),
            validation = val_int),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_true(any(grepl("p01.*proportion estimator", warns)))
    expect_true(any(grepl("p10.*proportion estimator", warns)))
    expect_false(any(grepl("glm\\.fit", warns)))
    expect_identical(unname(fit_int$validation$block_type),
                     c("logit", "proportion", "proportion"))
    expect_null(fit_int$validation$eta$p01)
    expect_null(fit_int$validation$eta$p10)
    expect_true(all(fit_int$validation$p01 == 0))
    expect_true(all(fit_int$validation$p10 == 0))

    for (m in c("cs", "cs_akn", "sub")) {
      expect_equal(stats::coef(fit_int, method = m),
                   stats::coef(fit_int, method = "naive"), tolerance = 1e-8)
      expect_equal(stats::vcov(fit_int, method = m),
                   stats::vcov(fit_int, method = "naive"), tolerance = 1e-8)
    }

    # External validation
    x1_v <- stats::rnorm(nv)
    z_v  <- stats::rbinom(nv, 1L, stats::plogis(0.2 + 0.6 * x1_v))
    val_ext <- list(z = z_v, z_hat = z_v, w = cbind(1, x1_v))
    fit_ext <- suppressWarnings(
      mcglm(y, z_hat = z, x = x, family = fam,
            method = c("naive", "cs", "cs_akn", "sub"),
            validation = val_ext)
    )
    expect_identical(unname(fit_ext$validation$block_type),
                     c("logit", "proportion", "proportion"))
    for (m in c("cs", "cs_akn", "sub")) {
      expect_equal(stats::coef(fit_ext, method = m),
                   stats::coef(fit_ext, method = "naive"), tolerance = 1e-8)
      expect_equal(stats::vcov(fit_ext, method = m),
                   stats::vcov(fit_ext, method = "naive"), tolerance = 1e-8)
    }
  }
})


test_that("formula interface and mclm work cleanly under exact classification", {
  set.seed(20262)
  n  <- 400L
  nv <- 150L
  x1 <- stats::rnorm(n)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.1 + 0.5 * x1))
  y  <- 0.7 * z - 0.3 + 0.5 * x1 + stats::rnorm(n, 0, 0.4)
  df <- data.frame(y = y, z = factor(z), x1 = x1)
  val <- list(z = z[seq_len(nv)], index = seq_len(nv))

  fit <- suppressWarnings(
    mclm(y ~ mc(z) + x1, data = df, method = c("naive", "cs", "cs_akn", "sub"),
         validation = val)
  )
  for (m in c("cs", "cs_akn", "sub")) {
    expect_equal(stats::coef(fit, method = m),
                 stats::coef(fit, method = "naive"), tolerance = 1e-10)
    expect_equal(stats::vcov(fit, method = m),
                 stats::vcov(fit, method = "naive"), tolerance = 1e-10)
  }
})


test_that("one-sided exact classification (p01 = 0 or p10 = 0) matches stacked sandwich", {
  set.seed(20263)
  n  <- 600L
  nv <- 220L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.5 * x1))
  y  <- stats::rpois(n, exp(0.8 * z - 0.4 + 0.5 * x1))

  # Case A: p01 = 0, p10 > 0 (both internal and external)
  zh_a <- z
  i1 <- which(z == 1L)
  zh_a[i1] <- ifelse(stats::runif(length(i1)) < stats::plogis(-1.3 - 0.5 * x1[i1]), 0L, 1L)

  for (type in c("internal", "external")) {
    if (type == "internal") {
      val <- list(z = z[seq_len(nv)], index = seq_len(nv))
      vz <- z[seq_len(nv)]; vzh <- zh_a[seq_len(nv)]
      wv <- x[seq_len(nv), , drop = FALSE]; idx <- seq_len(nv)
    } else {
      x1_v <- stats::rnorm(nv); wv <- cbind(1, x1_v)
      vz   <- stats::rbinom(nv, 1L, stats::plogis(0.2 + 0.5 * x1_v))
      vzh  <- vz
      i1_v <- which(vz == 1L)
      vzh[i1_v] <- ifelse(stats::runif(length(i1_v)) < stats::plogis(-1.3 - 0.5 * x1_v[i1_v]), 0L, 1L)
      val <- list(z = vz, z_hat = vzh, w = wv); idx <- NULL
    }
    fit_a <- suppressWarnings(
      mcglm(y, z_hat = zh_a, x = x, family = "poisson",
            method = c("cs", "cs_akn", "sub"), validation = val)
    )
    expect_identical(unname(fit_a$validation$block_type),
                     c("logit", "proportion", "logit"))
    for (m in c("cs", "cs_akn", "sub")) {
      V_ref <- .hybrid_fd_stacked_vcov(fit_a, m, y, zh_a, x, x, vz, vzh, wv, index = idx)
      expect_equal(unname(stats::vcov(fit_a, method = m)), V_ref, tolerance = 1e-8)
    }
  }

  # Case B: p01 > 0, p10 = 0 (internal, with unit weights to exercise wt branch in cs_akn)
  zh_b <- z
  i0 <- which(z == 0L)
  zh_b[i0] <- stats::rbinom(length(i0), 1L, stats::plogis(-1.3 + 0.6 * x1[i0]))
  val_b <- list(z = z[seq_len(nv)], index = seq_len(nv))
  fit_b <- suppressWarnings(
    mcglm(y, z_hat = zh_b, x = x, family = "poisson",
          method = c("cs", "cs_akn", "sub"),
          weights = rep(1, n), validation = val_b)
  )
  expect_identical(unname(fit_b$validation$block_type),
                   c("logit", "logit", "proportion"))
  for (m in c("cs", "cs_akn", "sub")) {
    V_ref <- .hybrid_fd_stacked_vcov(
      fit_b, m, y, zh_b, x, x, z[seq_len(nv)], zh_b[seq_len(nv)],
      x[seq_len(nv), , drop = FALSE], index = seq_len(nv)
    )
    expect_equal(unname(stats::vcov(fit_b, method = m)), V_ref, tolerance = 1e-8)
  }
})


test_that("quasi-complete and complete separation trigger blockwise proportion fallback", {
  set.seed(20264)
  n  <- 600L
  nv <- 220L
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1L, 0.5)
  x  <- cbind(1, x1)
  w2 <- cbind(1, x1, x2)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.6 * x1))
  y  <- stats::rpois(n, exp(0.8 * z - 0.5 + 0.6 * x1))

  # Quasi-complete separation in p01 (x2 == 0 never flips, x2 == 1 flips with prob 0.25)
  # -> p_bar > 0, glm.fit reports converged = TRUE, yet H_01 is near-singular!
  zh_q <- z
  i0 <- which(z == 0L)
  zh_q[i0] <- ifelse(x2[i0] == 0L, 0L, stats::rbinom(length(i0), 1L, 0.25))
  i1 <- which(z == 1L)
  zh_q[i1] <- 1L - stats::rbinom(length(i1), 1L, stats::plogis(-1.3 + 0.5 * x1[i1] - 0.4 * x2[i1]))

  val_q <- list(z = z[seq_len(nv)], index = seq_len(nv))
  fit_q <- suppressWarnings(
    mcglm(y, z_hat = zh_q, x = x, w = w2, family = "poisson",
          method = c("cs", "cs_akn", "sub"),
          weights = rep(1, n), validation = val_q)
  )
  expect_identical(unname(fit_q$validation$block_type),
                   c("logit", "proportion", "logit"))
  expect_true(fit_q$validation$p01[1] > 0 && fit_q$validation$p01[1] < 1)
  for (m in c("cs", "cs_akn", "sub")) {
    V_ref <- .hybrid_fd_stacked_vcov(
      fit_q, m, y, zh_q, x, w2, z[seq_len(nv)], zh_q[seq_len(nv)],
      w2[seq_len(nv), , drop = FALSE], index = seq_len(nv)
    )
    expect_equal(unname(stats::vcov(fit_q, method = m)), V_ref, tolerance = 1e-8)
  }

  # Complete separation in rho and p10; well-conditioned logit in p01
  z_sep <- as.integer(x1 > 0)
  zh_s  <- z_sep
  i0_s  <- which(z_sep == 0L)
  zh_s[i0_s] <- stats::rbinom(length(i0_s), 1L, stats::plogis(-1.4 + 0.6 * x1[i0_s]))
  i1_sv <- which(z_sep[seq_len(nv)] == 1L)
  zh_s[i1_sv[which.max(x1[i1_sv])]] <- 0L
  y_s   <- stats::rpois(n, exp(0.8 * z_sep - 0.5 + 0.6 * x1))
  val_s <- list(z = z_sep[seq_len(nv)], index = seq_len(nv))

  fit_s <- suppressWarnings(
    mcglm(y_s, z_hat = zh_s, x = x, family = "poisson",
          method = c("cs", "cs_akn", "sub"), validation = val_s)
  )
  expect_identical(unname(fit_s$validation$block_type),
                   c("proportion", "logit", "proportion"))
  for (m in c("cs", "cs_akn", "sub")) {
    V_ref <- .hybrid_fd_stacked_vcov(
      fit_s, m, y_s, zh_s, x, x, z_sep[seq_len(nv)], zh_s[seq_len(nv)],
      x[seq_len(nv), , drop = FALSE], index = seq_len(nv)
    )
    expect_equal(unname(stats::vcov(fit_s, method = m)), V_ref, tolerance = 1e-8)
  }
})


test_that("all three blocks falling back to proportion matches constant-cell B validation", {
  set.seed(20265)
  n  <- 500L
  nv <- 200L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  w_rankdef <- cbind(1, rep(0, n)) # rank-deficient for all 3 blocks
  z  <- stats::rbinom(n, 1L, 0.45)
  zh <- z
  zh[z == 0L] <- stats::rbinom(sum(z == 0L), 1L, 0.15)
  zh[z == 1L] <- 1L - stats::rbinom(sum(z == 1L), 1L, 0.20)
  y  <- stats::rpois(n, exp(0.8 * z - 0.5 + 0.6 * x1))

  val <- list(z = z[seq_len(nv)], index = seq_len(nv))
  fit_fb <- suppressWarnings(
    mcglm(y, z_hat = zh, x = x, w = w_rankdef, family = "poisson",
          method = c("cs", "sub"), validation = val)
  )
  expect_identical(unname(fit_fb$validation$block_type),
                   c("proportion", "proportion", "proportion"))

  B <- matrix(tabulate(zh[seq_len(nv)] + 1L + 2L * z[seq_len(nv)], nbins = 4L), 2L, 2L) / nv
  pi_c  <- B[1, 2] + B[2, 2]
  p01_c <- B[2, 1] / (1 - pi_c)
  p10_c <- B[1, 2] / pi_c
  fit_const <- mcglm(y, z_hat = zh, x = x, family = "poisson",
                     method = c("cs", "sub"),
                     p01 = p01_c, p10 = p10_c, pi_z = pi_c,
                     validation = val)

  for (m in c("cs", "sub")) {
    expect_equal(stats::coef(fit_fb, method = m),
                 stats::coef(fit_const, method = m), tolerance = 1e-12)
    expect_equal(stats::vcov(fit_fb, method = m),
                 stats::vcov(fit_const, method = m), tolerance = 1e-12)
  }
})


test_that("supplied eta with singular H_eta or rank-deficient w falls back safely", {
  set.seed(20266)
  n  <- 400L
  nv <- 150L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.5 * x1))
  y  <- stats::rpois(n, exp(0.8 * z - 0.5 + 0.5 * x1))
  val <- list(z = z[seq_len(nv)], index = seq_len(nv))

  # User supplies eta with p01 = p10 = 0 (extreme logits -> H_01 = H_10 = 0)
  eta_zero <- list(rho = c(0.2, 0.5), p01 = c(-1000, 0), p10 = c(-1000, 0))
  fit_zero <- suppressWarnings(
    mcglm(y, z_hat = z, x = x, family = "poisson",
          method = c("naive", "cs", "cs_akn", "sub"),
          eta = eta_zero, validation = val)
  )
  expect_identical(unname(fit_zero$validation$block_type),
                   c("logit", "proportion", "proportion"))
  for (m in c("cs", "cs_akn", "sub")) {
    expect_equal(stats::coef(fit_zero, method = m),
                 stats::coef(fit_zero, method = "naive"), tolerance = 1e-8)
    expect_equal(stats::vcov(fit_zero, method = m),
                 stats::vcov(fit_zero, method = "naive"), tolerance = 1e-8)
  }

  # Fewer observations in idx0 than columns in w (n_sub = 4 < q = 5)
  z_few <- stats::rbinom(n, 1L, 0.75)
  z_few[1:4] <- 0L
  z_few[5:18] <- 1L
  zh_few <- z_few
  zh_few[z_few == 0L] <- stats::rbinom(sum(z_few == 0L), 1L, 0.2)
  zh_few[z_few == 1L] <- 1L - stats::rbinom(sum(z_few == 1L), 1L, 0.15)
  zh_few[1] <- 1L; zh_few[2:4] <- 0L  # non-boundary p_bar = 0.25 on idx0
  y_few <- stats::rpois(n, exp(0.6 * z_few - 0.4 + 0.4 * x1))
  w_5 <- cbind(1, x1, stats::rnorm(n), stats::rnorm(n), stats::rnorm(n))
  val_few <- list(z = z_few[1:18], index = 1:18)
  fit_few <- suppressWarnings(
    mcglm(y_few, z_hat = zh_few, x = x, w = w_5, family = "poisson",
          method = c("cs", "sub"), validation = val_few)
  )
  expect_identical(unname(fit_few$validation$block_type[["p01"]]), "proportion")
  expect_true(all(is.finite(stats::coef(fit_few, method = "sub"))))
  expect_true(all(is.finite(stats::vcov(fit_few, method = "sub"))))

  # Same when eta is supplied alongside n_sub < q
  eta_5 <- list(rho = c(1.1, 0.2, 0, 0, 0),
                p01 = c(-1.4, 0.2, 0, 0, 0),
                p10 = c(-1.7, -0.2, 0, 0, 0))
  fit_few_eta <- suppressWarnings(
    mcglm(y_few, z_hat = zh_few, x = x, w = w_5, family = "poisson",
          method = c("cs", "sub"), eta = eta_5, validation = val_few)
  )
  expect_identical(unname(fit_few_eta$validation$block_type[["p01"]]), "proportion")
  expect_true(all(is.finite(stats::vcov(fit_few_eta, method = "sub"))))

  # Rank-deficient w with supplied eta
  w_col <- cbind(1, rep(0, n))
  fit_col_eta <- suppressWarnings(
    mcglm(y_few, z_hat = zh_few, x = x, w = w_col, family = "poisson",
          method = c("cs", "sub"),
          eta = list(rho = c(1.1, 0), p01 = c(-1.4, 0), p10 = c(-1.7, 0)),
          validation = val_few)
  )
  expect_identical(unname(fit_col_eta$validation$block_type),
                   c("proportion", "proportion", "proportion"))
})


test_that("well-conditioned shifted or rescaled w does not falsely trigger fallback", {
  set.seed(20267)
  n  <- 500L
  nv <- 200L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.5 * x1))
  zh <- z
  zh[z == 0L] <- stats::rbinom(sum(z == 0L), 1L, stats::plogis(-1.4 + 0.6 * x1[z == 0L]))
  zh[z == 1L] <- 1L - stats::rbinom(sum(z == 1L), 1L, stats::plogis(-1.3 - 0.5 * x1[z == 1L]))
  y  <- stats::rpois(n, exp(0.8 * z - 0.5 + 0.6 * x1))
  val <- list(z = z[seq_len(nv)], index = seq_len(nv))

  fit_orig  <- mcglm(y, z_hat = zh, x = x, w = cbind(1, x1),
                     family = "poisson", method = c("cs", "sub"), validation = val)
  fit_shift <- mcglm(y, z_hat = zh, x = x, w = cbind(1, x1 + 1000),
                     family = "poisson", method = c("cs", "sub"), validation = val)
  fit_scale <- mcglm(y, z_hat = zh, x = x, w = cbind(1, x1 * 1e4),
                     family = "poisson", method = c("cs", "sub"), validation = val)

  expect_identical(unname(fit_shift$validation$block_type), c("logit", "logit", "logit"))
  expect_identical(unname(fit_scale$validation$block_type), c("logit", "logit", "logit"))
  for (m in c("cs", "sub")) {
    expect_equal(stats::coef(fit_shift, method = m), stats::coef(fit_orig, method = m), tolerance = 1e-8)
    expect_equal(stats::vcov(fit_shift, method = m), stats::vcov(fit_orig, method = m), tolerance = 1e-7)
    expect_equal(stats::coef(fit_scale, method = m), stats::coef(fit_orig, method = m), tolerance = 1e-8)
    expect_equal(stats::vcov(fit_scale, method = m), stats::vcov(fit_orig, method = m), tolerance = 1e-7)
  }
})


test_that("perfect label swap (p01 = p10 = 1) and computationally singular H_blk fall back cleanly", {
  set.seed(20268)
  n  <- 400L
  nv <- 150L
  x1 <- stats::rnorm(n)
  x  <- cbind(1, x1)
  z  <- stats::rbinom(n, 1L, stats::plogis(0.2 + 0.5 * x1))
  zh_swap <- 1L - z
  y  <- stats::rpois(n, exp(0.8 * z - 0.5 + 0.6 * x1))

  fit_oracle <- mcglm(y, z_hat = z, x = x, family = "poisson", method = "naive")
  val_swap   <- list(z = z[seq_len(nv)], index = seq_len(nv))
  fit_swap   <- suppressWarnings(
    mcglm(y, z_hat = zh_swap, x = x, family = "poisson",
          method = c("cs", "cs_akn", "sub"), validation = val_swap)
  )
  expect_identical(unname(fit_swap$validation$block_type),
                   c("logit", "proportion", "proportion"))
  expect_true(all(fit_swap$validation$p01 == 1))
  expect_true(all(fit_swap$validation$p10 == 1))
  # For cs_akn and sub, perfect label swap recovers the exact oracle GLM.
  for (m in c("cs_akn", "sub")) {
    expect_equal(stats::coef(fit_swap, method = m),
                 stats::coef(fit_oracle, method = "naive"), tolerance = 1e-8)
    expect_equal(stats::vcov(fit_swap, method = m),
                 stats::vcov(fit_oracle, method = "naive"), tolerance = 1e-8)
  }
  # For cs, drift depends on rho(x) even at p01 = p10 = 1; check exact stacked sandwich.
  V_cs_swap_ref <- .hybrid_fd_stacked_vcov(
    fit_swap, "cs", y, zh_swap, x, x, z[seq_len(nv)], zh_swap[seq_len(nv)],
    x[seq_len(nv), , drop = FALSE], index = seq_len(nv)
  )
  expect_equal(unname(stats::vcov(fit_swap, method = "cs")), V_cs_swap_ref, tolerance = 1e-8)

  # Extreme collinearity in unscaled H_blk (x1 + 1e9) triggers solve(H_blk) fallback
  w_huge <- cbind(1, x1 + 1e9)
  zh_ok  <- z
  zh_ok[z == 0L] <- stats::rbinom(sum(z == 0L), 1L, 0.15)
  zh_ok[z == 1L] <- 1L - stats::rbinom(sum(z == 1L), 1L, 0.15)
  fit_huge <- suppressWarnings(
    mcglm(y, z_hat = zh_ok, x = x, w = w_huge, family = "poisson",
          method = c("cs", "sub"),
          eta = list(rho = c(0, 0), p01 = c(-1.7, 0), p10 = c(-1.7, 0)),
          validation = val_swap)
  )
  expect_identical(unname(fit_huge$validation$block_type),
                   c("proportion", "proportion", "proportion"))
  expect_true(all(is.finite(stats::vcov(fit_huge, method = "sub"))))
})

