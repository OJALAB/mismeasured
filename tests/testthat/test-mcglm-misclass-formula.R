# misclass_formula / prevalence_formula: misclassification and prevalence
# that depend on covariates, estimated from a validation sample (K = 2).

.mf_gen <- function(n, a = c(-0.4, 0.9), b01 = c(-2.2, 0.8),
                    b10 = c(-1.6, -0.7)) {
  x1 <- rnorm(n)
  z <- rbinom(n, 1L, plogis(a[1] + a[2] * x1))
  zh <- ifelse(z == 1L, 1L - rbinom(n, 1L, plogis(b10[1] + b10[2] * x1)),
               rbinom(n, 1L, plogis(b01[1] + b01[2] * x1)))
  data.frame(x1 = x1, z = z, zh = zh)
}

.mf_data <- function(n = 1500L, nv = 400L, seed = 1L, family = "poisson",
                     type = "internal", ...) {
  set.seed(seed)
  m <- .mf_gen(n, ...)
  eta <- -0.2 + 0.6 * m$z + 0.4 * m$x1
  m$y <- switch(family, poisson = rpois(n, exp(eta)),
                binomial = rbinom(n, 1L, plogis(eta)),
                gaussian = rnorm(n, eta, 0.5))
  if (type == "internal") {
    idx <- sort(sample.int(n, nv))
    val <- validation_sample(m$z[idx], index = idx)
    audit <- m[idx, ]
  } else {
    audit <- .mf_gen(nv, ...)
    val <- validation_sample(audit$z, audit$zh, data = audit["x1"])
  }
  list(df = m, val = val, audit = audit, family = family, type = type,
       n = n, nv = nv)
}

.mf_quiet <- control_mc(covariate_check = "none")

.mf_fit <- function(d, method, ...) {
  mcglm(y ~ mc(zh) + x1, data = d$df, family = d$family, method = method,
        validation = d$val, misclass_formula = ~ x1,
        prevalence_formula = ~ x1, ...)
}

# Root of the sum of an estimating function (numerical Jacobian).
.mf_solve <- function(start, f) {
  unname(nleqslv::nleqslv(unname(start), f,
                          control = list(ftol = 1e-13))$x)
}

test_that("estimate_mc() fits the misclassification and prevalence logits", {
  for (type in c("internal", "external")) {
    d <- .mf_data(type = type, seed = 11L)
    est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df,
                       misclass_formula = ~ x1, prevalence_formula = ~ x1)
    a <- d$audit
    V <- cbind(1, a$x1)
    b01 <- suppressWarnings(glm(zh ~ x1, binomial, data = a, subset = z == 0))
    b10 <- suppressWarnings(glm(I(1 - zh) ~ x1, binomial, data = a,
                                subset = z == 1))
    al <- suppressWarnings(glm(z ~ x1, binomial, data = a))
    expect_equal(unname(est$eta), unname(c(coef(b01), coef(b10), coef(al))),
                 tolerance = 1e-6, label = type)
    expect_named(est$eta, c("Pi[1,0]:(Intercept)", "Pi[1,0]:x1",
                            "Pi[0,1]:(Intercept)", "Pi[0,1]:x1",
                            "alpha[1,(Intercept)]", "alpha[1,x1]"))
    # sandwich of the logit for p01 (rows with Z = 0)
    i0 <- a$z == 0
    p <- plogis(drop(V[i0, ] %*% coef(b01)))
    A <- crossprod(V[i0, ] * (p * (1 - p)), V[i0, ])
    B <- crossprod(V[i0, ] * (a$zh[i0] - p))
    expect_equal(unname(vcov(est)[1:2, 1:2]), solve(A) %*% B %*% solve(A),
                 tolerance = 1e-5, label = type)
    expect_true(est$rowwise)
    expect_null(est$W)
    expect_equal(colSums(est$Pi), c(1, 1), ignore_attr = TRUE)
  }
  expect_output(print(est), "Misclassification model ~x1; average Pi")
  expect_output(print(est), "Prevalence model ~x1")
})

test_that("~ 1 formulas reproduce the constant-probability fits", {
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "cs_akn")
  for (type in c("internal", "external")) {
    for (prev in c("validation", "em")) {
      d <- .mf_data(n = 900L, nv = 300L, type = type, seed = 21L)
      ctrl <- control_mc(prevalence = prev, covariate_check = "none")
      f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m,
                  validation = d$val, mc_control = ctrl)
      f1 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m,
                  validation = d$val, misclass_formula = ~ 1,
                  prevalence_formula = ~ 1, mc_control = ctrl)
      for (mm in m) {
        lab <- paste(type, prev, mm)
        expect_equal(coef(f1, method = mm), coef(f0, method = mm),
                     tolerance = 1e-7, label = lab)
        # bca/bcm: numerical Jacobians on the logit vs probability scale
        expect_equal(vcov(f1, method = mm), vcov(f0, method = mm),
                     tolerance = 1e-5, label = lab)
      }
    }
  }
  # il with an intercept-only prevalence model
  d <- .mf_data(n = 700L, nv = 250L, seed = 22L)
  f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "il",
              validation = d$val, mc_control = .mf_quiet)
  f1 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "il",
              validation = d$val, prevalence_formula = ~ 1,
              mc_control = .mf_quiet)
  expect_equal(coef(f1, method = "il"), coef(f0, method = "il"),
               tolerance = 1e-6)
  expect_equal(vcov(f1, method = "il"), vcov(f0, method = "il"),
               tolerance = 1e-4)
})

# Analytic reference for "cs" with logit models of rho, p01 and p10 on the
# validation rows (ported from the regressed-eta tests of PR #24).
.mf_cs_reference <- function(fit, d) {
  psi <- unname(coef(fit, method = "cs"))
  p <- length(psi)
  n <- d$n
  nv <- d$nv
  X <- cbind(1, d$df$x1)
  q <- ncol(X)
  fam <- fit$family
  mu_fun <- fam$linkinv
  mu_dot_fun <- fam$mu.eta
  z_v <- d$audit$z
  zh_v <- d$audit$zh
  w_v <- cbind(1, d$audit$x1)
  fit_rho <- glm.fit(w_v, z_v, family = binomial())
  fit_01  <- glm.fit(w_v[z_v == 0, , drop = FALSE], zh_v[z_v == 0],
                     family = binomial())
  fit_10  <- glm.fit(w_v[z_v == 1, , drop = FALSE], 1 - zh_v[z_v == 1],
                     family = binomial())
  e_rho <- unname(coef(fit_rho))
  e_01 <- unname(coef(fit_01))
  e_10 <- unname(coef(fit_10))
  rho_v <- plogis(drop(w_v %*% e_rho))
  p01_v <- plogis(drop(w_v %*% e_01))
  p10_v <- plogis(drop(w_v %*% e_10))
  H_rho <- crossprod(w_v * (rho_v * (1 - rho_v)), w_v) / nv
  H_01  <- crossprod(w_v * ((1 - z_v) * p01_v * (1 - p01_v)), w_v) / nv
  H_10  <- crossprod(w_v * (z_v * p10_v * (1 - p10_v)), w_v) / nv
  s_mat <- cbind((w_v * (z_v - rho_v)) %*% solve(H_rho),
                 (w_v * ((1 - z_v) * (zh_v - p01_v))) %*% solve(H_01),
                 (w_v * (z_v * (1 - zh_v - p10_v))) %*% solve(H_10))
  rho_m <- plogis(drop(X %*% e_rho))
  p01_m <- plogis(drop(X %*% e_01))
  p10_m <- plogis(drop(X %*% e_10))
  c1_m  <- p01_m * (1 - rho_m)
  c2_m  <- c1_m - p10_m * rho_m
  xi_hat <- cbind(d$df$zh, X)
  resid <- d$df$y - mu_fun(drop(xi_hat %*% psi))
  eta0 <- drop(X %*% psi[-1])
  delta <- mu_fun(psi[1] + eta0) - mu_fun(eta0)
  phi <- xi_hat * resid + cbind(c1_m * delta, c2_m * delta * X)
  I_hat <- crossprod(xi_hat * mu_dot_fun(drop(xi_hat %*% psi)), xi_hat) / n
  mu_dot1 <- mu_dot_fun(psi[1] + eta0)
  d_mu_dot <- mu_dot1 - mu_dot_fun(eta0)
  M_hat <- matrix(0, p, p)
  M_hat[1, 1]     <- -mean(c1_m * mu_dot1)
  M_hat[1, 2:p]   <- -colMeans(c1_m * d_mu_dot * X)
  M_hat[2:p, 1]   <- -colMeans(c2_m * mu_dot1 * X)
  M_hat[2:p, 2:p] <- -crossprod(c2_m * d_mu_dot * X, X) / n
  Ji <- solve(-(I_hat + M_hat))
  v_rho <- rho_m * (1 - rho_m)
  v_01 <- p01_m * (1 - p01_m)
  v_10 <- p10_m * (1 - p10_m)
  D_rho <- rbind(-colMeans(delta * p01_m * v_rho * X),
                 -crossprod(X * (delta * (p01_m + p10_m) * v_rho), X) / n)
  D_01 <- rbind(colMeans(delta * (1 - rho_m) * v_01 * X),
                crossprod(X * (delta * (1 - rho_m) * v_01), X) / n)
  D_10 <- rbind(0, -crossprod(X * (delta * rho_m * v_10), X) / n)
  U <- s_mat %*% t(cbind(D_rho, D_01, D_10))
  meat <- crossprod(phi) / n + (n / nv) * crossprod(U) / nv
  if (d$type == "internal") {
    phi_v <- phi[d$val$index, , drop = FALSE]
    phi_v <- sweep(phi_v, 2, colMeans(phi_v))
    cross <- crossprod(phi_v, U) / nv
    meat <- meat + cross + t(cross)
  }
  Ji %*% meat %*% t(Ji) / n
}

test_that("cs sandwich matches the analytic reference for all families", {
  for (type in c("internal", "external")) {
    for (fam in c("poisson", "gaussian", "binomial")) {
      d <- .mf_data(n = 600L, nv = 250L, type = type, family = fam,
                    seed = 42L)
      fit <- .mf_fit(d, "cs", mc_control = .mf_quiet)
      expect_equal(unname(vcov(fit, method = "cs")), .mf_cs_reference(fit, d),
                   tolerance = 1e-6, label = paste(type, fam))
    }
  }
})

test_that("cs, sub and cs_akn match an independent stacked sandwich", {
  for (type in c("internal", "external")) {
    d <- .mf_data(n = 1200L, nv = 350L, type = type, seed = 31L)
    meths <- c("cs", "sub", "cs_akn")
    fit <- .mf_fit(d, c("naive", meths), mc_control = .mf_quiet)
    y <- d$df$y
    n <- d$n
    X <- cbind(1, d$df$x1)
    xh <- cbind(d$df$zh, X)
    a <- d$audit
    V <- cbind(1, a$x1)
    g_rows <- function(th) {
      p01 <- plogis(drop(V %*% th[1:2]))
      p10 <- plogis(drop(V %*% th[3:4]))
      r <- plogis(drop(V %*% th[5:6]))
      cbind((a$z == 0) * (a$zh - p01) * V,
            (a$z == 1) * ((1 - a$zh) - p10) * V, (a$z - r) * V)
    }
    U_rows <- function(meth, psi, th, audited = TRUE) {
      p01 <- plogis(drop(X %*% th[1:2]))
      p10 <- plogis(drop(X %*% th[3:4]))
      rho <- plogis(drop(X %*% th[5:6]))
      eta <- drop(X %*% psi[-1])
      g <- psi[1]
      U <- switch(meth,
        cs = {
          c1 <- p01 * (1 - rho)
          c2 <- c1 - p10 * rho
          dl <- exp(g + eta) - exp(eta)
          xh * (y - exp(drop(xh %*% psi))) + cbind(c1 * dl, c2 * dl * X)
        },
        sub = {
          a1 <- ifelse(d$df$zh == 1, 1 - p10, p10) * rho
          a0 <- ifelse(d$df$zh == 1, p01, 1 - p01) * (1 - rho)
          w1 <- a1 / (a0 + a1)
          xh * (y - ((1 - w1) * exp(eta) + w1 * exp(g + eta)))
        },
        cs_akn = {
          zs <- (d$df$zh - p01) / (1 - p01 - p10)
          s0 <- cbind(0, X) * (y - exp(eta))
          s1 <- cbind(1, X) * (y - exp(g + eta))
          s0 + zs * (s1 - s0)
        })
      # internal validation: the score at the true category ("yi")
      if (type == "internal" && meth != "cs" && audited) {
        idx <- d$val$index
        xt <- cbind(a$z, X[idx, ])
        U[idx, ] <- xt * (y[idx] - exp(drop(xt %*% psi)))
      }
      U
    }
    th <- unname(fit$mc_estimate$eta)
    for (meth in meths) {
      total <- function(theta)
        c(colSums(U_rows(meth, theta[1:3], theta[4:9])),
          colSums(g_rows(theta[4:9])))
      psi <- .mf_solve(coef(fit, method = "naive"),
                       function(p) total(c(p, th))[1:3] / n)
      expect_equal(unname(coef(fit, method = meth)), psi, tolerance = 1e-7,
                   label = paste(type, meth))
      theta <- c(psi, th)
      A <- numDeriv::jacobian(total, theta)
      G <- cbind(U_rows(meth, psi, th), matrix(0, n, 6))
      if (type == "internal") {
        G[d$val$index, 4:9] <- g_rows(th)
        # a simple random subsample of fixed size (two-phase meat)
        B <- .ref_two_phase_meat(
          G, cbind(U_rows(meth, psi, th, audited = FALSE), matrix(0, n, 6)),
          d$val$index)
      } else {
        B <- crossprod(G) + crossprod(cbind(matrix(0, d$nv, 3), g_rows(th)))
      }
      Vt <- solve(A) %*% B %*% t(solve(A))
      expect_equal(unname(vcov(fit, method = meth)), Vt[1:3, 1:3],
                   tolerance = 1e-6, label = paste(type, meth))
    }
  }
})

test_that("point estimates equal the known-rate fit at the estimated rates", {
  d <- .mf_data(n = 1000L, nv = 400L, type = "external", seed = 41L)
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "cs_akn")
  fit <- .mf_fit(d, m, mc_control = .mf_quiet)
  est <- fit$mc_estimate
  par <- mismeasured:::.mc_with_rows(est$map(est$eta), d$df$zh, est)
  known <- suppressWarnings(
    mcglm(y ~ mc(zh) + x1, data = d$df, method = m, p01 = par$p01_i,
          p10 = par$p10_i, pi_z = par$rho_i))
  for (mm in m)
    expect_equal(coef(fit, method = mm), coef(known, method = mm),
                 tolerance = 1e-7, label = mm)
  expect_equal(fit$misclass$p01, par$p01_i)
  # the stacked variance adds the estimation of the probabilities
  for (mm in c("cs", "sub", "cs_akn"))
    expect_true(all(diag(vcov(fit, method = mm)) >
                      diag(vcov(known, method = mm))), label = mm)
})

test_that("an estimate without main-study data is completed by mcglm()", {
  d <- .mf_data(n = 800L, nv = 300L, type = "external", seed = 51L)
  est <- estimate_mc(d$val, misclass_formula = ~ x1, prevalence_formula = ~ x1)
  expect_null(est$designs$mis$main)
  expect_output(print(est), "Misclassification model")
  m <- c("naive", "cs", "sub", "cs_akn")
  f_est <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, validation = est)
  f_val <- .mf_fit(d, m)
  f_mc <- mcglm(y ~ mc(zh, est) + x1, data = d$df, method = m)
  for (mm in m) {
    expect_equal(coef(f_est, method = mm), coef(f_val, method = mm),
                 tolerance = 1e-8, label = mm)
    expect_equal(vcov(f_est, method = mm), vcov(f_val, method = mm),
                 tolerance = 1e-8, label = mm)
    expect_equal(coef(f_mc, method = mm), coef(f_val, method = mm),
                 tolerance = 1e-8, label = mm)
  }
  # the matrix interface has no data for the main-study covariates
  expect_error(mcglm(d$df$y, z_hat = d$df$zh, x = cbind(1, d$df$x1),
                     method = "cs", validation = est), "needs the data")
})

test_that("frequency weights equal the expanded data with the formulas", {
  set.seed(61)
  n <- 500L
  m0 <- .mf_gen(n)
  m0$y <- rpois(n, exp(-0.2 + 0.6 * m0$z + 0.4 * m0$x1))
  w <- sample(1:3, n, TRUE)
  idx <- sort(sample.int(n, 180))
  rep_i <- rep(seq_len(n), w)
  idx_e <- which(rep_i %in% idx)
  meths <- c("naive", "bca", "bcm", "cs", "sub", "ec", "cs_akn")
  fw <- mcglm(y ~ mc(zh) + x1, data = m0, method = meths, weights = w,
              validation = validation_sample(m0$z[idx], index = idx),
              misclass_formula = ~ x1, prevalence_formula = ~ x1,
              mc_control = .mf_quiet)
  fe <- mcglm(y ~ mc(zh) + x1, data = m0[rep_i, ], method = meths,
              validation = validation_sample(m0$z[rep_i][idx_e], index = idx_e),
              misclass_formula = ~ x1, prevalence_formula = ~ x1,
              mc_control = .mf_quiet)
  expect_equal(unname(fw$mc_estimate$eta), unname(fe$mc_estimate$eta),
               tolerance = 1e-6)
  # the reported averages weight the main rows by their frequency weights
  expect_equal(fw$mc_estimate$Pi, fe$mc_estimate$Pi, tolerance = 1e-8)
  expect_equal(fw$mc_estimate$pi, fe$mc_estimate$pi, tolerance = 1e-8)
  for (mm in meths) {
    expect_equal(coef(fw, method = mm), coef(fe, method = mm),
                 tolerance = 1e-6, label = mm)
    # bcm's delta-method variance differentiates a finite difference
    expect_equal(vcov(fw, method = mm), vcov(fe, method = mm),
                 tolerance = if (mm == "bcm") 1e-3 else 1e-5, label = mm)
  }
})

test_that("design weights of a z_hat-stratified external audit are used", {
  set.seed(71)
  pool <- .mf_gen(30000L)
  pick <- c(sample(which(pool$zh == 0), 300), sample(which(pool$zh == 1), 300))
  a <- pool[pick, ]
  Nh <- c(`0` = sum(pool$zh == 0), `1` = sum(pool$zh == 1))
  val <- validation_sample(a$z, a$zh, strata = "z_hat", N_strata = Nh,
                           data = a["x1"])
  est <- estimate_mc(val, misclass_formula = ~ x1, prevalence_formula = ~ x1)
  d <- Nh[as.character(a$zh)] / 300
  b01 <- suppressWarnings(glm(zh ~ x1, binomial, data = a, weights = d,
                              subset = z == 0))
  al <- suppressWarnings(glm(z ~ x1, binomial, data = a, weights = d))
  expect_equal(unname(est$eta[c(1:2, 5:6)]),
               unname(c(coef(b01), coef(al))), tolerance = 1e-6)
  # the population logits are recovered; the unweighted prevalence is not
  expect_lt(abs(est$eta[6] - 0.9), 0.25)
  un <- estimate_mc(validation_sample(a$z, a$zh, data = a["x1"]),
                    misclass_formula = ~ x1, prevalence_formula = ~ x1)
  expect_gt(abs(un$eta[5] - est$eta[5]), 0.15)
})

test_that("mclm, the matrix interface and bootstrap accept the formulas", {
  d <- .mf_data(n = 600L, nv = 250L, seed = 81L, family = "gaussian")
  f1 <- mclm(y ~ mc(zh) + x1, data = d$df, method = c("cs", "sub"),
             validation = d$val, misclass_formula = ~ x1,
             prevalence_formula = ~ x1, mc_control = .mf_quiet)
  f2 <- .mf_fit(d, c("naive", "cs", "sub"), mc_control = .mf_quiet)
  expect_equal(coef(f1, method = "sub"), coef(f2, method = "sub"))
  f3 <- mcglm(d$df$y, z_hat = d$df$zh, x = cbind(1, d$df$x1), data = d$df,
              family = "gaussian", method = c("cs", "sub"),
              validation = d$val, misclass_formula = ~ x1,
              prevalence_formula = ~ x1, mc_control = .mf_quiet)
  expect_equal(unname(coef(f3, method = "cs")), unname(coef(f2, method = "cs")))
  fb <- .mf_fit(d, c("naive", "cs", "sub"),
                mc_control = control_mc(variance = "bootstrap", B = 15L,
                                        seed = 1L, covariate_check = "none"))
  expect_identical(fb$replicates$type, "bootstrap")
  expect_true(all(is.finite(fb$se$cs)))
  expect_false(isTRUE(all.equal(fb$se$cs, f2$se$cs)))
})

test_that("misclass_formula and prevalence_formula input errors", {
  d <- .mf_data(n = 400L, nv = 150L, seed = 91L)
  fit <- function(..., prevalence_formula = ~ x1)
    mcglm(y ~ mc(zh) + x1, data = d$df, prevalence_formula = prevalence_formula,
          ...)
  expect_error(fit(method = "cs", misclass_formula = ~ x1),
               "estimated from a validation sample")
  expect_error(fit(method = "cs", validation = d$val, misclass_formula = y ~ x1),
               "one-sided")
  expect_error(fit(method = "cs", validation = d$val, misclass_formula = ~ x1,
                   p01 = 0.1), "remove p01")
  est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df)
  expect_error(fit(method = "cs", validation = est, misclass_formula = ~ x1),
               "already fixes")
  expect_error(fit(method = c("cs", "onestep"), validation = d$val,
                   misclass_formula = ~ x1, fix_omega = TRUE), "onestep")
  expect_error(fit(method = "cs", validation = d$val, misclass_formula = ~ x9),
               "x9")
  expect_error(estimate_mc(d$val, z_hat = d$df$zh, data = d$df,
                           misclass_formula = ~ x1,
                           control = control_mc(estimator = "eb")),
               "estimator = 'mle'")
  expect_error(fit(method = "cs", validation = d$val, misclass_formula = ~ x1,
                   mc_control = control_mc(variance = "posterior",
                                           covariate_check = "none")),
               "posterior")
  # an audit without misclassification: both error rates are fixed at 0
  v0 <- validation_sample(d$df$zh[1:100], index = 1:100)
  expect_warning(
    f0 <- fit(method = c("naive", "cs"), validation = v0,
              misclass_formula = ~ x1, mc_control = .mf_quiet),
    "'0' -> '1', '1' -> '0' \\(true -> proxy\\)")
  expect_equal(coef(f0, method = "cs"), coef(f0, method = "naive"),
               tolerance = 1e-8)
  # external audit without the covariates
  e <- .mf_data(n = 400L, nv = 150L, seed = 92L, type = "external")
  bare <- validation_sample(e$audit$z, e$audit$zh)
  expect_error(mcglm(y ~ mc(zh) + x1, data = e$df, method = "cs",
                     validation = bare, misclass_formula = ~ x1),
               "needs the data")
  wrong <- validation_sample(e$audit$z, e$audit$zh,
                             data = data.frame(x2 = e$audit$x1))
  expect_error(mcglm(y ~ mc(zh) + x1, data = e$df, method = "cs",
                     validation = wrong, misclass_formula = ~ x1),
               "not found")
  # K = 3: shared slopes need an intercept
  set.seed(93)
  k3 <- data.frame(x1 = rnorm(300))
  z3 <- sample(c("a", "b", "c"), 300, TRUE)
  k3$zh <- factor(ifelse(runif(300) < 0.2, sample(c("a", "b", "c"), 300, TRUE),
                         z3))
  k3$y <- rpois(300, 1)
  v3 <- validation_sample(z3[1:200], index = 1:200)
  expect_error(mcglm(y ~ mc(zh) + x1, data = k3, method = "sub",
                     validation = v3, misclass_formula = ~ x1 - 1,
                     mc_control = .mf_quiet), "needs an intercept")
})

test_that("simex() refuses an estimate with a misclassification model", {
  d <- .mf_data(n = 400L, nv = 200L, seed = 94L)
  est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df,
                     misclass_formula = ~ x1)
  d$df$zf <- factor(d$df$zh)
  expect_error(simex(y ~ mc(zf, est) + x1, data = d$df, family = poisson(),
                     B = 2),
               "misclassification model")
})

test_that("the covariate checks test the misclassification within classes", {
  d <- .mf_data(n = 3000L, nv = 800L, seed = 101L)
  expect_warning(
    expect_warning(
      fit <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "sub"),
                   validation = d$val),
      "misclassification of zh depends on the covariates"),
    "prevalence_formula = ~ x1")
  ct <- fit$covariate_tests
  expect_identical(ct$part, c("Z ~ x", "p01", "p10", "all"))
  a <- d$audit
  lr <- function(sub, resp) {
    f1 <- glm(resp ~ x1, binomial, data = sub)
    f1$null.deviance - f1$deviance
  }
  s0 <- lr(a[a$z == 0, ], a$zh[a$z == 0])
  s1 <- lr(a[a$z == 1, ], a$zh[a$z == 1])
  expect_equal(ct$statistic[2:4], c(s0, s1, s0 + s1), tolerance = 1e-5)
  expect_identical(ct$df, c(1L, 1L, 1L, 2L))
  expect_equal(ct$n, c(800, sum(a$z == 0), sum(a$z == 1), 800))
  expect_output(print(summary(fit)), "Validation checks")
  expect_output(print(summary(fit)), "Misclassification: p01, z_hat ~ x")
  # the warning suggests the formula of the tested covariates
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df, method = "cs_akn",
                     validation = d$val,
                     mc_control = control_mc(covariate_check = "error")),
               "misclass_formula = ~ x1")
  # cs_akn needs no prevalence: only the misclassification check
  f2 <- suppressWarnings(mcglm(y ~ mc(zh) + x1, data = d$df,
                               method = "cs_akn", validation = d$val))
  expect_identical(unique(f2$covariate_tests$check), "misclassification")
  # a model removes its check
  f3 <- .mf_fit(d, c("naive", "sub"))
  expect_null(f3$covariate_tests)
  f4 <- suppressWarnings(mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                               validation = d$val, misclass_formula = ~ x1))
  expect_identical(f4$covariate_tests$check, "prevalence")
  # none: silent, still reported
  expect_silent(f5 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                            validation = d$val, mc_control = .mf_quiet))
  expect_equal(f5$covariate_tests, ct, ignore_attr = TRUE)
})

test_that("covariate checks: design weights, z_hat strata and sparse classes", {
  d <- .mf_data(n = 3000L, nv = 600L, seed = 111L)
  idx <- d$val$index
  wv <- validation_sample(d$df$z[idx], index = idx, weights = rep(5, 600))
  f <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub", validation = wv)
  expect_true(all(is.na(f$covariate_tests$statistic)))
  expect_match(f$covariate_tests$note, "design weights")
  # z_hat-stratified audit: misclassification flagged, prevalence withheld
  zs <- c(sample(which(d$df$zh == 0), 300), sample(which(d$df$zh == 1), 300))
  vs <- validation_sample(d$df$z[zs], index = zs, strata = "z_hat")
  expect_warning(f2 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                             validation = vs),
                 "misclassification")
  ct <- f2$covariate_tests
  expect_lt(ct$p.value[ct$part == "all"], 0.01)
  if (ct$p.value[ct$check == "prevalence"] < 0.01)
    expect_match(ct$note[ct$check == "prevalence"], "not interpretable")
  # a class with too few rows is skipped and excluded from the total
  f3 <- suppressWarnings(
    mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub", validation = d$val,
          mc_control = control_mc(min_class_n = 400,
                                  covariate_check = "none")))
  ct3 <- f3$covariate_tests
  small <- ct3$n[ct3$part %in% c("p01", "p10")] < 400
  expect_true(any(small))
  expect_match(ct3$note[ct3$part %in% c("p01", "p10")][small], "fewer than")
  # no covariate: no check
  f4 <- mcglm(y ~ mc(zh), data = d$df, method = "sub", validation = d$val)
  expect_null(f4$covariate_tests)
})

test_that("formulas remove the bias when the probabilities depend on x", {
  skip_on_cran()
  d <- .mf_data(n = 20000L, nv = 3000L, seed = 121L)
  m <- c("bcm", "cs", "sub", "ec", "cs_akn")
  f <- .mf_fit(d, c("naive", m), mc_control = .mf_quiet)
  f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", m),
              validation = d$val, mc_control = .mf_quiet)
  truth <- c(0.6, -0.2, 0.4)
  for (mm in m)
    expect_lt(max(abs(coef(f, method = mm) - truth) / f$se[[mm]]), 3.5,
              label = mm)
  # without the models cs_akn's surrogate is off (x1 about -5.6 SE here)
  expect_gt(max(abs(coef(f0, method = "cs_akn") - truth) / f0$se$cs_akn), 4)
})

test_that("Hajek and Horvitz-Thompson audits give the same model fit", {
  d <- .mf_data(n = 1500L, nv = 400L, seed = 131L)
  idx <- d$val$index
  p_incl <- rep(400 / 1500, 400)
  fits <- lapply(c("hajek", "ht"), function(e)
    mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "cs", "sub"),
          validation = validation_sample(d$df$z[idx], index = idx,
                                         weights = 1 / p_incl, estimator = e),
          misclass_formula = ~ x1, prevalence_formula = ~ x1))
  expect_equal(fits[[1]]$mc_estimate$eta, fits[[2]]$mc_estimate$eta)
  for (m in c("cs", "sub"))
    expect_equal(vcov(fits[[1]], method = m), vcov(fits[[2]], method = m),
                 label = m)
})

test_that("cs_akn stops when estimated 1 - p01(x) - p10(x) nears zero", {
  # error rates that reach 0.5 + 0.5 at large x
  set.seed(141)
  n <- 3000
  x1 <- rnorm(n)
  z <- rbinom(n, 1, 0.5)
  p01 <- plogis(-2 + 1.6 * x1)
  p10 <- plogis(-2 + 1.6 * x1)
  zh <- ifelse(z == 1, 1 - rbinom(n, 1, p10), rbinom(n, 1, p01))
  df <- data.frame(y = rpois(n, exp(0.5 * z + 0.2 * x1)), zh = zh, x1 = x1)
  val <- validation_sample(z[1:1000], index = 1:1000)
  fit <- function(...) mcglm(y ~ mc(zh) + x1, data = df, validation = val,
                             misclass_formula = ~ x1, ...)
  expect_error(fit(method = "cs_akn",
                   mc_control = control_mc(covariate_check = "none")),
               "or a simpler misclass_formula")
  f <- fit(method = c("naive", "cs_akn"),
           mc_control = control_mc(on_ill = "none", covariate_check = "none"))
  expect_true(is.finite(coef(f, method = "cs_akn")[1]))
  # the other methods are unaffected
  expect_silent(fit(method = c("naive", "sub"), prevalence_formula = ~ x1,
                    mc_control = control_mc(covariate_check = "none")))
})
