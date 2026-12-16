# Tests for the Yi et al. (2019) subtraction-correction method (sub).

# ---- helpers ----

gen_sub_binary <- function(n = 3000, gamma = 0.8, alpha = c(-0.5, 0.7),
                           p01 = 0.12, p10 = 0.15, prev = 0.4, family,
                           seed = 42) {
  set.seed(seed)
  Pi <- matrix(c(1 - p01, p01, p10, 1 - p10), 2, 2)
  z  <- rbinom(n, 1, prev)
  z_hat <- z
  z_hat[z == 0] <- rbinom(sum(z == 0), 1, p01)
  z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, p10)
  x1  <- rnorm(n)
  eta <- gamma * z + alpha[1] + alpha[2] * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = eta + rnorm(n, 0, 0.4))
  list(df = data.frame(y = y, z = factor(z_hat), x1 = x1),
       y = y, z = z, z_hat = z_hat, x = cbind(1, x1),
       Pi = Pi, p01 = p01, p10 = p10, pi_z = prev,
       truth = c(gamma, alpha))
}

gen_sub_multi <- function(n = 3000, K = 3,
                          gamma = c(1.0, -0.8), alpha = c(0.4, -0.6),
                          family = "poisson", seed = 7) {
  set.seed(seed)
  Pi <- matrix(0.1, K, K); diag(Pi) <- 0.8
  pi_z <- c(0.5, 0.3, 0.2)
  Z  <- sample(0:(K - 1), n, replace = TRUE, prob = pi_z)
  Zh <- vapply(Z, function(z) sample(0:(K - 1), 1, prob = Pi[, z + 1]), 0L)
  x1 <- rnorm(n)
  eta <- c(0, gamma)[Z + 1] + alpha[1] + alpha[2] * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = eta + rnorm(n, 0, 0.4))
  list(y = y, z = Z, z_hat = Zh, x = cbind(1, x1),
       df = data.frame(y = y, z = factor(Zh), x1 = x1),
       Pi = Pi, pi_z = pi_z, truth = c(gamma, alpha))
}

gen_sub_regressed <- function(n = 800, nv = 300, family = "poisson",
                              type = "internal", seed = 101) {
  set.seed(seed)
  x1 <- rnorm(n)
  x  <- cbind(1, x1)
  eta_true <- list(rho = c(0.2, 0.6), p01 = c(-1.5, 0.8), p10 = c(-1.2, -0.6))
  rho <- plogis(as.numeric(x %*% eta_true$rho))
  z   <- rbinom(n, 1, rho)
  p01 <- plogis(as.numeric(x %*% eta_true$p01))
  p10 <- plogis(as.numeric(x %*% eta_true$p10))
  zh  <- ifelse(z == 0L, rbinom(n, 1, p01), 1L - rbinom(n, 1, p10))
  psi_true <- c(0.8, -0.5, 0.7)
  lin <- psi_true[1] * z + psi_true[2] + psi_true[3] * x1
  y <- switch(family,
              poisson  = rpois(n, exp(lin)),
              binomial = rbinom(n, 1, plogis(lin)),
              gaussian = rnorm(n, lin, 0.5))
  if (type == "internal") {
    idx <- sample.int(n, nv)
    v <- list(z = z[idx], index = idx)
  } else {
    w_v <- cbind(1, rnorm(nv))
    z_v <- rbinom(nv, 1, plogis(as.numeric(w_v %*% eta_true$rho)))
    p01_v <- plogis(as.numeric(w_v %*% eta_true$p01))
    p10_v <- plogis(as.numeric(w_v %*% eta_true$p10))
    zh_v <- ifelse(z_v == 0L, rbinom(nv, 1, p01_v), 1L - rbinom(nv, 1, p10_v))
    v <- list(z = z_v, z_hat = zh_v, w = w_v)
  }
  list(y = y, z = z, zh = zh, x = x, eta_true = eta_true,
       psi_true = psi_true, v = v, n = n, nv = nv, family = family)
}

# ---- basic correctness (binary and multicategory) ----

test_that("sub recovers true parameters across binary GLM families", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_sub_binary(n = 4000, family = fam, seed = 42)
    fit <- mcglm(y ~ mc(z, d$Pi) + x1, data = d$df, family = fam,
                 method = c("naive", "cs", "sub"), pi_z = d$pi_z)
    cf <- coef(fit, method = "sub")
    tol <- if (fam == "binomial") 0.15 else 0.08
    expect_true(all(abs(cf - d$truth) < tol), info = fam)

    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)), info = fam)
    expect_true(all(diag(V) > 0), info = fam)
    ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
    expect_true(min(ev) > -1e-10, info = fam)
  }
})

test_that("sub has smaller variance than cs under substantial binary misclassification", {
  d <- gen_sub_binary(n = 5000, gamma = 1.2, alpha = c(-0.4, 0.7),
                      p01 = 0.20, p10 = 0.20, prev = 0.4,
                      family = "poisson", seed = 77)
  fit <- mcglm(y ~ mc(z, d$Pi) + x1, data = d$df, family = "poisson",
               method = c("cs", "sub"), pi_z = d$pi_z)
  expect_lt(vcov(fit, method = "sub")["gamma", "gamma"],
            vcov(fit, method = "cs")["gamma", "gamma"])
})

test_that("sub reduces exactly to naive GLM under zero misclassification", {
  d <- gen_sub_binary(n = 500, p01 = 0, p10 = 0, prev = 0.4,
                      family = "poisson", seed = 13)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
               method = c("naive", "sub"), p01 = 0, p10 = 0, pi_z = 0.4)
  expect_equal(coef(fit, method = "sub"), coef(fit, method = "naive"),
               tolerance = 1e-8)
  expect_equal(vcov(fit, method = "sub"), vcov(fit, method = "naive"),
               tolerance = 1e-8)
})

test_that("sub works for multicategory (K = 3) across GLM families", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_sub_multi(n = 4000, K = 3, family = fam, seed = 7)
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = fam,
                 method = c("naive", "cs", "sub"),
                 Pi = d$Pi, pi_z = d$pi_z)
    cf <- coef(fit, method = "sub")
    expect_named(cf, c("gamma1", "gamma2", "alpha0", "alpha1"))
    tol <- if (fam == "binomial") 0.25 else 0.15
    expect_true(all(abs(cf - d$truth) < tol), info = fam)
    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)) && all(diag(V) > 0), info = fam)
  }
})

# ---- weights ----

test_that("sub handles frequency weights (binary and multicategory, all families)", {
  for (fam in c("poisson", "gaussian")) {
    d  <- gen_sub_binary(n = 1500, family = fam, seed = 9)
    wt <- runif(nrow(d$df), 0.5, 1.5)
    fit <- mcglm(y ~ mc(z, d$Pi) + x1, data = d$df, family = fam,
                 method = "sub", pi_z = d$pi_z, weights = wt)
    expect_true(all(is.finite(coef(fit, method = "sub"))), info = fam)
    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)) && all(diag(V) > 0), info = fam)

    dm <- gen_sub_multi(n = 1500, K = 3, family = fam, seed = 10)
    wtm <- runif(length(dm$y), 0.5, 1.5)
    fitm <- mcglm(dm$y, z_hat = dm$z_hat, x = dm$x, family = fam,
                  method = "sub", Pi = dm$Pi, pi_z = dm$pi_z, weights = wtm)
    expect_true(all(is.finite(coef(fitm, method = "sub"))), info = fam)
    Vm <- vcov(fitm, method = "sub")
    expect_true(all(is.finite(Vm)) && all(diag(Vm) > 0), info = fam)
  }
})

# ---- validation variance: regressed eta (internal and external) ----

test_that("sub regressed validation variance matches finite-difference stacked sandwich", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    for (type in c("internal", "external")) {
      d <- gen_sub_regressed(n = 800, nv = 300, family = fam, type = type, seed = 42)
      fit <- mcglm(d$y, z_hat = d$zh, x = d$x, family = fam,
                   method = "sub", validation = d$v)
      V_pkg <- unname(vcov(fit, method = "sub"))
      expect_true(all(is.finite(V_pkg)) && all(diag(V_pkg) > 0), info = paste(fam, type))

      fam_obj <- switch(fam, poisson = poisson(), binomial = binomial(), gaussian = gaussian())
      psi <- unname(coef(fit, method = "sub"))
      pi_star <- mismeasured:::.sub_posterior_bin(d$zh, fit$misclass$p01,
                                                  fit$misclass$p10, fit$misclass$pi_z)
      Phi <- mismeasured:::.sub_phi_bin(psi, d$y, fit$xi_hat, d$x, pi_star, fam_obj)
      J   <- mismeasured:::.sub_jacobian_bin(psi, fit$xi_hat, d$x, pi_star, fam_obj)
      Ji  <- solve(J)

      eta_hat <- unlist(fit$validation$eta)
      phi_mean_eta <- function(e_vec) {
        cp <- mismeasured:::.mcglm_compute_c_bin(e_vec, d$x)
        ps <- mismeasured:::.sub_posterior_bin(d$zh, cp$p01, cp$p10, cp$rho)
        colMeans(mismeasured:::.sub_phi_bin(psi, d$y, fit$xi_hat, d$x, ps, fam_obj))
      }
      D_num <- matrix(0, length(psi), length(eta_hat))
      eps <- 1e-6
      for (k in seq_along(eta_hat)) {
        ep <- eta_hat; ep[k] <- ep[k] + eps
        em <- eta_hat; em[k] <- em[k] - eps
        D_num[, k] <- (phi_mean_eta(ep) - phi_mean_eta(em)) / (2 * eps)
      }
      U <- fit$validation$s %*% t(D_num)
      S <- crossprod(Phi) / d$n + (d$n / d$nv) * crossprod(U) / d$nv
      if (type == "internal") {
        pv <- sweep(Phi[d$v$index, , drop = FALSE], 2,
                    colMeans(Phi[d$v$index, , drop = FALSE]))
        cr <- crossprod(pv, U) / d$nv
        S <- S + cr + t(cr)
      }
      V_ref <- unname(Ji %*% S %*% t(Ji) / d$n)
      expect_equal(V_pkg, V_ref, tolerance = 1e-7, info = paste(fam, type))
    }
  }
})

test_that("sub intercept-only regressed validation matches constant-cell validation exactly", {
  d <- gen_sub_regressed(n = 800, nv = 300, family = "poisson", type = "internal", seed = 55)
  w1 <- matrix(1, d$n, 1)
  v_reg1 <- list(z = d$v$z, index = d$v$index, w = matrix(1, d$nv, 1))
  fit_reg1 <- mcglm(d$y, z_hat = d$zh, x = d$x, family = "poisson",
                    method = "sub", w = w1, validation = v_reg1)

  B <- matrix(tabulate(d$zh[d$v$index] + 1L + 2L * d$v$z, nbins = 4L), 2, 2) / d$nv
  pi_c  <- B[1, 2] + B[2, 2]
  p01_c <- B[2, 1] / (1 - pi_c)
  p10_c <- B[1, 2] / pi_c
  fit_const <- mcglm(d$y, z_hat = d$zh, x = d$x, family = "poisson",
                     method = "sub", p01 = p01_c, p10 = p10_c, pi_z = pi_c,
                     validation = d$v)

  expect_equal(coef(fit_reg1, method = "sub"), coef(fit_const, method = "sub"),
               tolerance = 1e-8)
  expect_equal(vcov(fit_reg1, method = "sub"), vcov(fit_const, method = "sub"),
               tolerance = 1e-8)
})

test_that("sub multicategory (K = 3) constant validation matches finite-difference sandwich", {
  for (type in c("internal", "external")) {
    d <- gen_sub_multi(n = 900, K = 3, family = "poisson", seed = 123)
    nv <- 300L
    if (type == "internal") {
      idx <- sample.int(length(d$y), nv)
      z_v <- d$z[idx]; zh_v <- d$z_hat[idx]
      v <- list(z = z_v, index = idx)
    } else {
      z_v <- sample(0:2, nv, TRUE, d$pi_z)
      zh_v <- vapply(z_v, function(zz) sample(0:2, 1, prob = d$Pi[, zz + 1]), 0L)
      v <- list(z = z_v, z_hat = zh_v)
    }
    B3 <- matrix(tabulate(zh_v + 1L + 3L * z_v, nbins = 9L), 3, 3) / nv
    pi3_e <- colSums(B3)
    Pi3_e <- sweep(B3, 2, pi3_e, "/")
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                 method = "sub", Pi = Pi3_e, pi_z = pi3_e, validation = v)
    V_pkg <- unname(vcov(fit, method = "sub"))

    psi <- unname(coef(fit, method = "sub"))
    post <- mismeasured:::.sub_posterior_multi(d$z_hat, Pi3_e, pi3_e)
    Phi <- mismeasured:::.sub_phi_multi(psi, d$y, fit$xi_hat, d$x, 3L, post$P_post, poisson())
    J   <- mismeasured:::.sub_jacobian_multi(psi, fit$xi_hat, d$x, 3L, post$P_post, poisson())
    Ji  <- solve(J)
    b_vec <- as.numeric(B3)
    phi_b <- function(bv) {
      Bm <- matrix(bv, 3, 3)
      Rm <- sweep(Bm, 1, rowSums(Bm), "/")
      Pp <- Rm[d$z_hat + 1L, , drop = FALSE]
      colMeans(mismeasured:::.sub_phi_multi(psi, d$y, fit$xi_hat, d$x, 3L, Pp, poisson()))
    }
    D_num <- matrix(0, length(psi), 9L)
    eps <- 1e-6
    for (k in 1:9) {
      bp <- b_vec; bp[k] <- bp[k] + eps
      bm <- b_vec; bm[k] <- bm[k] - eps
      D_num[, k] <- (phi_b(bp) - phi_b(bm)) / (2 * eps)
    }
    cells <- zh_v + 1L + 3L * z_v
    inf <- sweep(t(D_num[, cells, drop = FALSE]), 2, as.numeric(D_num %*% b_vec))
    n <- length(d$y)
    S <- crossprod(Phi) / n + (n / nv) * crossprod(inf) / nv
    if (type == "internal") {
      pv <- sweep(Phi[idx, , drop = FALSE], 2, colMeans(Phi[idx, , drop = FALSE]))
      cr <- crossprod(pv, inf) / nv
      S <- S + cr + t(cr)
    }
    V_ref <- unname(Ji %*% S %*% t(Ji) / n)
    expect_equal(V_pkg, V_ref, tolerance = 1e-7, info = type)
  }
})

test_that("sub with zero empirical misclassification adds zero validation uncertainty", {
  d <- gen_sub_binary(n = 600, p01 = 0, p10 = 0, prev = 0.4,
                      family = "poisson", seed = 88)
  idx <- sample.int(600, 200)
  pi_e <- mean(d$z[idx] == 1)
  v <- list(z = d$z[idx], index = idx)
  fit_noval <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                     method = "sub", p01 = 0, p10 = 0, pi_z = pi_e)
  fit_val   <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                     method = "sub", p01 = 0, p10 = 0, pi_z = pi_e, validation = v)
  expect_equal(vcov(fit_val, method = "sub"), vcov(fit_noval, method = "sub"),
               tolerance = 1e-10)
})

# ---- formula, mclm, eta, and sandwich integration ----

test_that("sub works with formula interface, eta, and mclm", {
  d <- gen_sub_regressed(n = 600, nv = 200, family = "poisson", type = "internal", seed = 66)
  df <- data.frame(y = d$y, z = factor(d$zh), x1 = d$x[, 2])

  fit_form <- mcglm(y ~ mc(z) + x1, data = df, family = "poisson",
                    method = "sub", validation = d$v)
  fit_mat  <- mcglm(d$y, z_hat = d$zh, x = d$x, family = "poisson",
                    method = "sub", validation = d$v)
  expect_equal(unname(coef(fit_form, method = "sub")),
               unname(coef(fit_mat, method = "sub")), tolerance = 1e-8)
  expect_equal(unname(vcov(fit_form, method = "sub")),
               unname(vcov(fit_mat, method = "sub")), tolerance = 1e-8)

  fit_eta <- mcglm(y ~ mc(z) + x1, data = df, family = "poisson",
                   method = "sub", eta = d$eta_true)
  expect_true(all(is.finite(coef(fit_eta, method = "sub"))))
  expect_true(all(is.finite(vcov(fit_eta, method = "sub"))))

  fit_lm <- mclm(y ~ mc(z) + x1, data = df, method = "sub", validation = d$v)
  expect_equal(length(coef(fit_lm, method = "sub")), 3L)
  expect_true(all(is.finite(vcov(fit_lm, method = "sub"))))
})

test_that("sandwich::estfun and bread match vcov for sub (binary and K = 3)", {
  skip_if_not_installed("sandwich")
  d2 <- gen_sub_binary(n = 1000, family = "poisson", seed = 19)
  fit2 <- mcglm(d2$y, z_hat = d2$z_hat, x = d2$x, family = "poisson",
                method = c("cs", "sub"), p01 = d2$p01, p10 = d2$p10, pi_z = d2$pi_z)
  expect_equal(colMeans(sandwich::estfun(fit2, method = "sub")),
               rep(0, 3), ignore_attr = TRUE, tolerance = 1e-6)
  B2 <- sandwich::bread(fit2, method = "sub")
  S2 <- sandwich::meat(fit2, method = "sub")
  expect_equal(unname(B2 %*% S2 %*% t(B2) / nobs(fit2)),
               unname(vcov(fit2, method = "sub")), tolerance = 1e-10)

  d3 <- gen_sub_multi(n = 1000, K = 3, family = "poisson", seed = 23)
  fit3 <- mcglm(d3$y, z_hat = d3$z_hat, x = d3$x, family = "poisson",
                method = c("cs", "sub"), Pi = d3$Pi, pi_z = d3$pi_z)
  expect_equal(colMeans(sandwich::estfun(fit3, method = "sub")),
               rep(0, 4), ignore_attr = TRUE, tolerance = 1e-6)
  B3 <- sandwich::bread(fit3, method = "sub")
  S3 <- sandwich::meat(fit3, method = "sub")
  expect_equal(unname(B3 %*% S3 %*% t(B3) / nobs(fit3)),
               unname(vcov(fit3, method = "sub")), tolerance = 1e-10)
})

# ---- input validation and edge-case guards ----

test_that("sub validates missing inputs, multinomial rejection, and full-B match", {
  d <- gen_sub_binary(n = 400, family = "poisson", seed = 31)
  expect_error(
    mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson", method = "sub"),
    "For binary sub, supply"
  )
  dm <- gen_sub_multi(n = 400, K = 3, family = "poisson", seed = 32)
  expect_error(
    mcglm(dm$y, z_hat = dm$z_hat, x = dm$x, family = "poisson", method = "sub"),
    "For multicategory bca/bcm/cs/sub, supply"
  )
  # Rejects multinomial response
  y_mn <- sample(0:2, length(d$y), replace = TRUE)
  expect_error(
    mcglm(y_mn, z_hat = d$z_hat, x = d$x, family = "multinomial",
          method = "sub", Pi = d$Pi, pi_z = d$pi_z),
    "multinomial"
  )

  # Full-B validation check catches p01/p10/pi_z matching (c1, c2) but not B
  idx <- sample.int(length(d$y), 150)
  B <- matrix(tabulate(d$z_hat[idx] + 1L + 2L * d$z[idx], nbins = 4L), 2, 2) / 150
  c1_emp <- B[2, 1]; b12_emp <- B[1, 2]
  pi_alt <- min(0.95, (B[1, 2] + B[2, 2]) + 0.1)
  p01_alt <- c1_emp / (1 - pi_alt)
  p10_alt <- b12_emp / pi_alt
  if (p01_alt > 0 && p01_alt < 1 && p10_alt > 0 && p10_alt < 1) {
    expect_error(
      mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson", method = "sub",
            p01 = p01_alt, p10 = p10_alt, pi_z = pi_alt,
            validation = list(z = d$z[idx], index = idx)),
      "empirical estimates"
    )
  }
})

test_that("sub guards against zero proxy probability and singular/non-convergent systems", {
  # Binary zero denominator
  expect_error(
    mismeasured:::.sub_posterior_bin(c(0L, 1L), p01 = 0, p10 = 1, pi_z = 0.5),
    "implied proxy probability"
  )
  # Multicategory zero marginal proxy probability
  Pi_zero <- matrix(c(1, 0, 0, 1, 0, 0, 1, 0, 0), 3, 3)
  expect_error(
    mismeasured:::.sub_posterior_multi(c(0L, 1L, 2L), Pi_zero, c(0.4, 0.3, 0.3)),
    "implied marginal proxy probability"
  )

  # Unidentified (p01 = 0.5, p10 = 0.5 -> pi_star constant -> singular Jacobian)
  set.seed(99)
  n <- 100
  x <- cbind(1, rnorm(n))
  zh <- rbinom(n, 1, 0.5)
  xi_hat <- cbind(zh, x)
  y_g <- rnorm(n)
  expect_warning(
    res_g <- mismeasured:::.mcglm_fit_sub_bin(c(0, 0, 0), y_g, xi_hat, zh, x,
                                              "gaussian", 0.5, 0.5, 0.5),
    "singular"
  )
  expect_true(all(is.na(res_g)))
  expect_null(
    mismeasured:::.mcglm_vcov_sub_bin(res_g, y_g, xi_hat, zh, x,
                                      "gaussian", 0.5, 0.5, 0.5)
  )

  # Unidentified multicategory Gaussian & Poisson non-convergence
  zh3 <- sample(0:2, n, replace = TRUE)
  xi3 <- mismeasured:::.mcglm_build_xi_hat(zh3, x, 3L)
  Pi_unid <- matrix(1 / 3, 3, 3)
  pi3 <- c(1 / 3, 1 / 3, 1 / 3)
  expect_warning(
    res_gm <- mismeasured:::.mcglm_fit_sub_multi(rep(0, 4), y_g, xi3, zh3, x,
                                                 3L, "gaussian", Pi_unid, pi3),
    "singular"
  )
  expect_true(all(is.na(res_gm)))
  expect_null(
    mismeasured:::.mcglm_vcov_sub_multi(res_gm, y_g, xi3, zh3, x,
                                        3L, "gaussian", Pi_unid, pi3)
  )

  # Non-convergent Poisson binary & multicategory with unidentified Pi
  y_p <- rpois(n, exp(0.5 + 0.3 * x[, 2]))
  expect_warning(
    res_p <- mismeasured:::.mcglm_fit_sub_bin(c(1, 0, 0), y_p, xi_hat, zh, x,
                                              "poisson", 0.5, 0.5, 0.5),
    "did not converge"
  )
  expect_true(all(is.na(res_p)))

  expect_warning(
    res_pm <- mismeasured:::.mcglm_fit_sub_multi(c(1, -1, 0, 0), y_p, xi3, zh3, x,
                                                 3L, "poisson", Pi_unid, pi3),
    "did not converge"
  )
  expect_true(all(is.na(res_pm)))
})
