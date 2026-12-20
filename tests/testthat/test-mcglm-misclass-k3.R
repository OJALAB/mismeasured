# misclass_formula for K > 2 (shared and separate slopes), per-row
# probabilities in the K > 2 drift of bca/bcm/cs, cs_akn with per-row Q,
# and il with misclass_formula.

# Errors from true class l occur with P = plogis(b0 + b1 x1) and go to
# (l + 1) mod 3 with probability p_next (0.6), so the shared-slopes model
# holds; p_next = 1 never shows the errors l -> (l + 2) mod 3.
.k3_gen <- function(n, b = c(-2, 0.6), prev_x = TRUE, p_next = 0.6) {
  x1 <- rnorm(n)
  P <- if (prev_x) {
    e <- cbind(0, -0.4 + 0.5 * x1, -0.9 - 0.4 * x1)
    exp(e) / rowSums(exp(e))
  } else {
    matrix(c(0.5, 0.3, 0.2), n, 3L, byrow = TRUE)
  }
  z <- vapply(seq_len(n), function(i) sample.int(3L, 1L, prob = P[i, ]),
              integer(1)) - 1L
  err <- rbinom(n, 1L, plogis(b[1] + b[2] * x1))
  dest <- ifelse(runif(n) < p_next, (z + 1L) %% 3L, (z + 2L) %% 3L)
  data.frame(x1 = x1, z = z, zh = ifelse(err == 1L, dest, z))
}

.k3_data <- function(n = 1500L, nv = 600L, seed = 1L, type = "internal",
                     ...) {
  set.seed(seed)
  m <- .k3_gen(n, ...)
  m$y <- rpois(n, exp(0.3 + 0.5 * (m$z == 1) - 0.4 * (m$z == 2) +
                        0.3 * m$x1))
  if (type == "internal") {
    idx <- sort(sample.int(n, nv))
    val <- validation_sample(m$z[idx], index = idx)
    audit <- m[idx, ]
  } else {
    audit <- .k3_gen(nv, ...)
    val <- validation_sample(audit$z, audit$zh, data = audit["x1"])
  }
  list(df = m, val = val, audit = audit, n = n, nv = nv, type = type)
}

.k3_quiet <- control_mc(covariate_check = "none")

# Root of the sum of an estimating function (numerical Jacobian).
.k3_solve <- function(start, f) {
  unname(nleqslv::nleqslv(unname(start), f,
                          control = list(ftol = 1e-13))$x)
}

.k3_fit <- function(d, method, ...) {
  mcglm(y ~ mc(zh) + x1, data = d$df, method = method, K = 3L,
        validation = d$val, misclass_formula = ~ x1,
        prevalence_formula = ~ x1, ...)
}

# P(Z_hat = j | Z = l, x), columns j = 0, 1, 2, under shared slopes with
# theta = (intercept of code 1, intercept of code 2, slope).
.k3_mis <- function(th, x, l) {
  e <- cbind(0, th[1] + th[3] * x, th[2] + th[3] * x)
  P <- exp(e) / rowSums(exp(e))
  P[, ((0:2) - l) %% 3L + 1L, drop = FALSE]
}

test_that("estimate_mc() fits shared and separate slopes for K = 3", {
  d <- .k3_data(n = 2000L, nv = 1200L, seed = 1L)
  est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df, K = 3L,
                     misclass_formula = ~ x1)
  expect_identical(est$misclass$model$slopes, "shared")
  expect_length(est$eta, 3L * 3L + 2L)
  expect_true("Pi[err,1]:x1" %in% names(est$eta))
  expect_output(print(est), "slopes shared within each true class")
  # the constrained maximum likelihood, by optim()
  a <- d$audit
  for (l in 0:2) {
    j <- a$z == l
    nll <- function(th)
      -sum(log(.k3_mis(th, a$x1[j], l)[cbind(seq_len(sum(j)),
                                              a$zh[j] + 1L)]))
    o <- optim(c(-2, -2, 0), nll, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 1000))
    expect_equal(unname(est$eta[l * 3L + 1:3]), o$par, tolerance = 1e-5)
  }
  # separate slopes: nnet::multinom of the proxy code within each class
  sep <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df, K = 3L,
                     misclass_formula = ~ x1,
                     control = control_mc(misclass_slopes = "separate"))
  expect_identical(sep$misclass$model$slopes, "separate")
  expect_length(sep$eta, 3L * 2L * 2L + 2L)
  for (l in 0:2) {
    j <- a$z == l
    code <- factor((a$zh[j] - l) %% 3L, levels = 0:2)
    mn <- nnet::multinom(code ~ a$x1[j], trace = FALSE, reltol = 1e-14,
                         maxit = 1000)
    expect_equal(unname(sep$eta[l * 4L + 1:4]), as.numeric(coef(mn)),
                 tolerance = 1e-5)
  }
  # both are the same model for K = 2
  d2 <- .k3_data(n = 1000L, nv = 500L, seed = 2L)
  d2$df$zh <- pmin(d2$df$zh, 1L)
  v2 <- validation_sample(pmin(d2$audit$z, 1L), index = d2$val$index)
  e_sh <- estimate_mc(v2, z_hat = d2$df$zh, data = d2$df,
                      misclass_formula = ~ x1)
  e_se <- estimate_mc(v2, z_hat = d2$df$zh, data = d2$df,
                      misclass_formula = ~ x1,
                      control = control_mc(misclass_slopes = "separate"))
  expect_identical(e_sh$eta, e_se$eta)
})

test_that("~ 1 for K = 3 reproduces the constant-probability fits", {
  d <- .k3_data(n = 1500L, nv = 600L, seed = 3L, prev_x = FALSE)
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
  f1 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, K = 3L,
              validation = d$val, misclass_formula = ~ 1,
              mc_control = .k3_quiet)
  f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, K = 3L,
              validation = d$val, mc_control = .k3_quiet)
  expect_equal(unname(f1$mc_estimate$Pi), unname(f0$mc_estimate$Pi),
               tolerance = 1e-8)
  for (mm in m) {
    expect_equal(coef(f1, method = mm), coef(f0, method = mm),
                 tolerance = 1e-6, label = mm)
    # bcm's delta-method variance differentiates a finite difference
    expect_equal(vcov(f1, method = mm), vcov(f0, method = mm),
                 tolerance = if (mm == "bcm") 1e-3 else 1e-5, label = mm)
  }
})

test_that("errors missing from the audit are structural zeros (K = 3)", {
  d <- .k3_data(n = 1500L, nv = 600L, seed = 21L, prev_x = FALSE,
                p_next = 1)
  expect_warning(
    est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df, K = 3L,
                       misclass_formula = ~ x1),
    "'0' -> '2', '1' -> '0', '2' -> '1' \\(true -> proxy\\); their")
  expect_length(est$eta, 3L * 2L + 2L)
  expect_identical(names(est$eta)[1:2],
                   c("Pi[1,0]:(Intercept)", "Pi[err,0]:x1"))
  expect_identical(unname(est$Pi[cbind(c(3L, 1L, 2L), 1:3)]), c(0, 0, 0))
  expect_output(print(est), paste0("Fixed at 0 \\(not seen in the audit; ",
                                   "true -> proxy\\): 0 -> 2, 1 -> 0, 2 -> 1"))
  # one error type per class: a binary logit of being misclassified
  a <- d$audit
  for (l in 0:2) {
    j <- a$z == l
    g <- glm(I(a$zh[j] != l) ~ a$x1[j], family = binomial,
             control = glm.control(epsilon = 1e-12))
    expect_equal(unname(est$eta[l * 2L + 1:2]), unname(coef(g)),
                 tolerance = 1e-6)
  }
  sep <- suppressWarnings(estimate_mc(
    d$val, z_hat = d$df$zh, data = d$df, K = 3L, misclass_formula = ~ x1,
    control = control_mc(misclass_slopes = "separate")))
  expect_equal(unname(sep$eta), unname(est$eta), tolerance = 1e-6)
  # ~ 1 with zeros reproduces the constant-probability fits
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
  f1 <- suppressWarnings(mcglm(y ~ mc(zh) + x1, data = d$df, method = m,
                               K = 3L, validation = d$val,
                               misclass_formula = ~ 1,
                               mc_control = .k3_quiet))
  f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, K = 3L,
              validation = d$val, mc_control = .k3_quiet)
  expect_equal(unname(f1$mc_estimate$Pi), unname(f0$mc_estimate$Pi),
               tolerance = 1e-8)
  for (mm in m) {
    expect_equal(coef(f1, method = mm), coef(f0, method = mm),
                 tolerance = 1e-6, label = mm)
    expect_equal(vcov(f1, method = mm), vcov(f0, method = mm),
                 tolerance = if (mm == "bcm") 1e-3 else 1e-5, label = mm)
  }
  # a class without correctly classified units still stops
  a$zh[a$z == 1L] <- 2L
  expect_error(
    estimate_mc(validation_sample(a$z, a$zh, data = a["x1"]),
                z_hat = d$df$zh, data = d$df, K = 3L,
                misclass_formula = ~ x1),
    "no validation unit with true category '1' is classified correctly")
})

test_that("structural zeros with shared and separate slopes (K = 4)", {
  skip_on_cran()
  set.seed(22)
  gen <- function(n) {
    x1 <- rnorm(n)
    z <- sample(0:3, n, TRUE)
    err <- rbinom(n, 1L, plogis(-1.2 + 0.6 * x1))
    # class 0 never errs to proxy 3, class 2 never to proxy 0
    shift <- vapply(z, function(l)
      if (l == 0L) sample(1:2, 1L) else if (l == 2L) sample(c(1L, 3L), 1L)
      else sample(1:3, 1L), integer(1))
    data.frame(x1 = x1, z = z, zh = ifelse(err == 1L, (z + shift) %% 4L, z))
  }
  a <- gen(900L)
  df <- gen(1500L)
  df$y <- rpois(1500L, exp(0.3 + 0.4 * (df$z == 1) - 0.3 * (df$z == 3) +
                             0.3 * df$x1))
  val <- validation_sample(a$z, a$zh, data = a["x1"])
  expect_warning(
    est <- estimate_mc(val, z_hat = df$zh, data = df, K = 4L,
                       misclass_formula = ~ x1),
    "'0' -> '3', '2' -> '0' \\(true -> proxy\\)")
  m_l <- c(3L, 4L, 3L, 4L)
  expect_length(est$eta, sum(m_l) + 3L)
  off <- c(0L, cumsum(m_l))
  obs <- list(1:2, 1:3, c(1L, 3L), 1:3)
  sep <- suppressWarnings(estimate_mc(
    val, z_hat = df$zh, data = df, K = 4L, misclass_formula = ~ x1,
    control = control_mc(misclass_slopes = "separate")))
  off_s <- c(0L, cumsum(2L * lengths(obs)))
  for (l in 0:3) {
    j <- a$z == l
    code <- match((a$zh[j] - l) %% 4L, c(0L, obs[[l + 1L]]))
    s <- length(obs[[l + 1L]])
    nll <- function(th) {
      e <- cbind(0, outer(a$x1[j], rep(th[s + 1L], s)) +
                   rep(th[seq_len(s)], each = sum(j)))
      -sum(e[cbind(seq_len(sum(j)), code)] - log(rowSums(exp(e))))
    }
    o <- optim(rep(-2, s + 1L), nll, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 1000))
    expect_equal(unname(est$eta[off[l + 1L] + seq_len(m_l[l + 1L])]), o$par,
                 tolerance = 1e-5)
    mn <- nnet::multinom(factor(code) ~ a$x1[j], trace = FALSE,
                         reltol = 1e-14, maxit = 1000)
    expect_equal(unname(sep$eta[off_s[l + 1L] + seq_len(2L * s)]),
                 as.numeric(coef(mn)), tolerance = 1e-5)
  }
  # (cs_akn stops here: error rates reach 0.65 at extreme x1)
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il")
  f <- suppressWarnings(mcglm(y ~ mc(zh) + x1, data = df, method = m,
                              K = 4L, validation = val,
                              misclass_formula = ~ x1))
  for (mm in m)
    expect_true(all(is.finite(c(coef(f, method = mm),
                                vcov(f, method = mm)))), label = mm)
  expect_lt(max(abs(coef(f, method = "il") -
                      c(0.4, 0, -0.3, 0.3, 0.3)) /
                  sqrt(diag(vcov(f, method = "il")))), 4)
})

test_that("the K > 2 drift takes per-row probabilities", {
  set.seed(4)
  n <- 200
  x <- cbind(1, rnorm(n))
  psi <- c(0.4, -0.3, 0.2, 0.5)
  Pi <- matrix(c(0.8, 0.1, 0.1, 0.15, 0.75, 0.1, 0.05, 0.15, 0.8), 3L)
  pz <- c(0.5, 0.3, 0.2)
  drift <- function(P, p)
    mismeasured:::.mcglm_compute_m_multi(psi, x, 3L, exp, P, p)
  Pa <- array(rep(as.numeric(Pi), each = n), c(n, 3L, 3L))
  Pm <- matrix(pz, n, 3L, byrow = TRUE)
  expect_equal(drift(Pa, Pm), drift(Pi, pz), tolerance = 1e-14)
  expect_equal(drift(Pi, Pm), drift(Pi, pz), tolerance = 1e-14)
  expect_equal(drift(Pa, pz), drift(Pi, pz), tolerance = 1e-14)
  # varying rows: brute-force E[xi_hat {mu(Z) - mu(Z_hat)} | x]
  for (i in seq_len(n)) {
    e <- matrix(runif(9L), 3L)
    Pa[i, , ] <- sweep(e, 2L, colSums(e), "/")
  }
  Pm <- Pm * runif(3L * n, 0.5, 1.5)
  Pm <- Pm / rowSums(Pm)
  ref <- matrix(0, n, 4L)
  for (i in seq_len(n)) for (l in 1:3) for (j in 1:3) {
    mu <- function(k) exp(sum(x[i, ] * psi[3:4]) + c(0, psi[1:2])[k])
    ref[i, ] <- ref[i, ] + Pa[i, j, l] * Pm[i, l] *
      c(j == 2, j == 3, x[i, ]) * (mu(l) - mu(j))
  }
  expect_equal(drift(Pa, Pm), ref, tolerance = 1e-12)
  wt <- runif(n, 1, 3)
  Ma <- mismeasured:::.mcglm_compute_Mhat_multi_analytical(
    psi, x, 3L, exp, Pa, Pm, wt = wt)
  Mn <- mismeasured:::.mcglm_compute_Mhat_multi_numerical(
    psi, x, 3L, exp, Pa, Pm, wt = wt)
  expect_equal(Ma, Mn, tolerance = 1e-6)
})

test_that("misclassification scores skip classes without weight", {
  V <- cbind(1, c(-1, 0, 1))
  beta <- rep(list(matrix(c(-2, -2, 0.5, 0.5), 2L)), 3L)
  con <- mismeasured:::.mc_mis_constraint(c("(Intercept)", "x1"), 3L,
                                          "shared")
  om <- cbind(c(1, 0, 1), 0, c(0, 1, 0))
  sc <- mismeasured:::.mc_mis_scores(beta, V, c(0L, 2L, 1L), om, con, 3L)
  expect_equal(dim(sc), c(3L, 9L))
  expect_true(all(sc[, 4:6] == 0))
})

test_that("K = 3 cs, sub and cs_akn match an independent stacked sandwich", {
  skip_on_cran()
  d <- .k3_data(n = 1200L, nv = 700L, seed = 5L, type = "external")
  fit <- .k3_fit(d, c("naive", "cs", "sub", "cs_akn"),
                 mc_control = .k3_quiet)
  n <- d$n
  y <- d$df$y
  X <- cbind(1, d$df$x1)
  zh <- d$df$zh
  xh <- cbind(zh == 1, zh == 2, X)
  a <- d$audit
  Va <- cbind(1, a$x1)
  prev <- function(al, V) {
    e <- cbind(0, V %*% al[c(1, 3)], V %*% al[c(2, 4)])
    exp(e) / rowSums(exp(e))
  }
  # audit estimating functions: shared-slope logits, then the prevalence
  g_rows <- function(th) {
    out <- matrix(0, d$nv, 13L)
    for (l in 0:2) {
      j <- a$z == l
      code <- (a$zh - l) %% 3L
      Pc <- .k3_mis(th[l * 3L + 1:3], a$x1, l)[, ((0:2) + l) %% 3L + 1L]
      r1 <- (code == 1) - Pc[, 2]
      r2 <- (code == 2) - Pc[, 3]
      out[, l * 3L + 1:3] <- j * cbind(r1, r2, (r1 + r2) * a$x1)
    }
    R <- outer(a$z, 1:2, "==") - prev(th[10:13], Va)[, 2:3]
    out[, 10:13] <- cbind(R, R * a$x1)
    out
  }
  U_rows <- function(meth, psi, th) {
    Pi_i <- array(0, c(n, 3L, 3L))
    for (l in 0:2) Pi_i[, , l + 1L] <- .k3_mis(th[l * 3L + 1:3], d$df$x1, l)
    P <- prev(th[10:13], X)
    mu <- sapply(1:3, function(k)
      exp(drop(X %*% psi[3:4]) + c(0, psi[1:2])[k]))
    switch(meth,
      cs = {
        m <- matrix(0, n, 4L)
        for (l in 1:3) for (j in 1:3)
          m <- m + Pi_i[, j, l] * P[, l] *
            cbind(j == 2, j == 3, X) * (mu[, l] - mu[, j])
        xh * (y - exp(drop(xh %*% psi))) - m
      },
      sub = {
        L <- t(vapply(seq_len(n), function(i) Pi_i[i, zh[i] + 1L, ],
                      numeric(3)))
        W <- L * P / rowSums(L * P)
        xh * (y - rowSums(W * mu))
      },
      cs_akn = {
        s <- t(vapply(seq_len(n), function(i) {
          Q <- Pi_i[i, 2:3, 2:3] - Pi_i[i, 2:3, 1]
          solve(Q, c(zh[i] == 1, zh[i] == 2) - Pi_i[i, 2:3, 1])
        }, numeric(2)))
        cbind((y - mu[, 2:3]) * s,
              (y - (mu[, 1] * (1 - rowSums(s)) + rowSums(mu[, 2:3] * s))) * X)
      })
  }
  th <- unname(fit$mc_estimate$eta)
  for (meth in c("cs", "sub", "cs_akn")) {
    total <- function(theta)
      c(colSums(U_rows(meth, theta[1:4], theta[5:17])),
        colSums(g_rows(theta[5:17])))
    psi <- .k3_solve(coef(fit, method = "naive"),
                     function(p) total(c(p, th))[1:4] / n)
    expect_equal(unname(coef(fit, method = meth)), psi, tolerance = 1e-7,
                 label = meth)
    theta <- c(psi, th)
    A <- numDeriv::jacobian(total, theta)
    B <- crossprod(cbind(U_rows(meth, psi, th), matrix(0, n, 13L))) +
      crossprod(cbind(matrix(0, d$nv, 4L), g_rows(th)))
    Vt <- solve(A) %*% B %*% t(solve(A))
    expect_equal(unname(vcov(fit, method = meth)), Vt[1:4, 1:4],
                 tolerance = 1e-6, label = meth)
  }
})

test_that("K = 3 bca and bcm use the per-row drift", {
  d <- .k3_data(n = 1500L, nv = 600L, seed = 6L, type = "external")
  m <- c("naive", "bca", "bcm", "cs")
  fit <- .k3_fit(d, m, mc_control = .k3_quiet)
  est <- fit$mc_estimate
  par <- mismeasured:::.mc_with_rows(est$map(est$eta), d$df$zh, est)
  expect_equal(dim(par$Pi_i), c(d$n, 3L, 3L))
  xh <- mismeasured:::.mcglm_build_xi_hat(d$df$zh, cbind(1, d$df$x1), 3L)
  for (mm in c("bca", "bcm")) {
    f <- if (mm == "bca") mismeasured:::.mcglm_fit_bca_multi else
      mismeasured:::.mcglm_fit_bcm_multi
    psi <- f(unname(coef(fit, method = "naive")), d$df$y, xh, d$df$zh,
             cbind(1, d$df$x1), 3L, "poisson", par$Pi_i, par$P)
    expect_equal(unname(coef(fit, method = mm)), as.numeric(psi),
                 tolerance = 1e-10, label = mm)
  }
  # the averages of Pi and pi would give a different (biased) estimate
  avg <- mcglm(y ~ mc(zh) + x1, data = d$df, method = "cs", K = 3L,
               Pi = unname(est$Pi), pi_z = unname(est$pi))
  expect_false(isTRUE(all.equal(coef(avg, method = "cs"),
                                coef(fit, method = "cs"), tolerance = 1e-4)))
  expect_true(all(is.finite(unlist(fit$se))))
})

test_that("cs_akn with K = 3 uses per-row Q and stops when it is singular", {
  zh <- c(0L, 1L, 2L, 1L)
  Pi <- matrix(c(0.8, 0.1, 0.1, 0.15, 0.75, 0.1, 0.05, 0.15, 0.8), 3L)
  Pa <- array(rep(as.numeric(Pi), each = 4L), c(4L, 3L, 3L))
  Q <- mismeasured:::.akn_build_Q(Pi, 3L)
  expect_equal(mismeasured:::.akn_surrogate_rows(zh, Pa, 3L),
               mismeasured:::.akn_unbiased_surrogate(zh, Q$Q_inv, Q$p0, 3L),
               tolerance = 1e-14)
  # error rates reaching 0.7 at large x1 make Q(x) near singular
  d <- .k3_data(n = 3000L, nv = 1500L, seed = 7L, b = c(-1.5, 0.9))
  fit <- function(...) .k3_fit(d, c("naive", "cs_akn"), ...)
  expect_error(fit(mc_control = .k3_quiet), "Q\\(x\\) is near singular")
  # without the stop the solver finds no root (it used to return a
  # non-converged iterate with standard errors in the thousands)
  expect_warning(f <- fit(mc_control = control_mc(
    on_ill = "none", covariate_check = "none")), "'cs_akn' found no root")
  expect_true(all(is.na(coef(f, method = "cs_akn"))))
  rows <- array(0, c(2L, 3L, 3L))
  rows[1L, , ] <- Pi
  rows[2L, , ] <- matrix(1 / 3, 3L, 3L)
  expect_error(mismeasured:::.akn_check_Q_rows(rows, 3L), "1 of 2 rows")
  expect_silent(mismeasured:::.akn_check_Q_rows(rows[1L, , , drop = FALSE],
                                                 3L))
})

test_that("il with misclass_formula maximises the joint likelihood (K = 2)", {
  set.seed(11)
  n <- 1500
  nv <- 500
  x1 <- rnorm(n)
  z <- rbinom(n, 1, plogis(-0.3 + 0.6 * x1))
  zh <- ifelse(z == 1, 1 - rbinom(n, 1, plogis(-1.6 - 0.5 * x1)),
               rbinom(n, 1, plogis(-2 + 0.7 * x1)))
  y <- rpois(n, exp(0.2 + 0.6 * z + 0.3 * x1))
  df <- data.frame(y = y, zh = zh, x1 = x1)
  val <- validation_sample(z[1:nv], index = 1:nv)
  f <- mcglm(y ~ mc(zh) + x1, data = df, validation = val,
             misclass_formula = ~ x1, prevalence_formula = ~ x1,
             method = c("naive", "il"), mc_control = .k3_quiet)
  V <- cbind(1, x1)
  nll <- function(th) {
    psi <- th[1:3]
    f0 <- dpois(y, exp(psi[2] + psi[3] * x1))
    f1 <- dpois(y, exp(psi[1] + psi[2] + psi[3] * x1))
    q01 <- plogis(drop(V %*% th[4:5]))
    q10 <- plogis(drop(V %*% th[6:7]))
    r <- plogis(drop(V %*% th[8:9]))
    j0 <- ifelse(zh == 1, q01, 1 - q01) * (1 - r) * f0
    j1 <- ifelse(zh == 1, 1 - q10, q10) * r * f1
    -sum(ifelse(seq_len(n) <= nv, log(ifelse(z == 1, j1, j0)), log(j0 + j1)))
  }
  th0 <- c(coef(f, method = "il"), f$nuisance$il$eta)
  o <- optim(th0 + 0.05, nll, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 5000))
  expect_equal(unname(th0), unname(o$par), tolerance = 1e-5)
  # the sandwich is close to the inverse information under the true model
  se_h <- unname(sqrt(diag(solve(optimHess(th0, nll))))[1:3])
  expect_equal(unname(f$se$il), se_h, tolerance = 0.05)
  expect_named(f$nuisance$il$eta, names(f$mc_estimate$eta))
  # ~ 1 reproduces il with constant probabilities
  f1 <- mcglm(y ~ mc(zh) + x1, data = df, validation = val,
              misclass_formula = ~ 1, method = c("naive", "il"),
              mc_control = .k3_quiet)
  f0 <- mcglm(y ~ mc(zh) + x1, data = df, validation = val,
              method = c("naive", "il"), mc_control = .k3_quiet)
  expect_equal(coef(f1, method = "il"), coef(f0, method = "il"),
               tolerance = 1e-8)
  expect_equal(vcov(f1, method = "il"), vcov(f0, method = "il"),
               tolerance = 1e-6)
})

test_that("il with shared slopes and an external audit (K = 3)", {
  skip_on_cran()
  d <- .k3_data(n = 1500L, nv = 800L, seed = 8L, type = "external",
                prev_x = FALSE)
  # Z does not depend on x1 here, so the constant prevalence is right, but
  # mcglm() cannot know that and warns
  expect_warning(
    f <- mcglm(y ~ mc(zh) + x1, data = d$df, validation = d$val, K = 3L,
               misclass_formula = ~ x1, method = c("naive", "il")),
    "prevalence_formula")
  X <- cbind(1, d$df$x1)
  a <- d$audit
  nll <- function(th) {
    # the prevalence is reported as the class shares pi[1], pi[2]
    pz <- c(1 - sum(th[14:15]), th[14:15])
    if (any(pz <= 0)) return(Inf)
    dens <- 0
    ll <- 0
    for (l in 0:2) {
      Pm <- .k3_mis(th[4L + l * 3L + 1:3], d$df$x1, l)
      mu <- exp(drop(X %*% th[3:4]) + c(0, th[1:2])[l + 1L])
      dens <- dens + Pm[cbind(seq_len(d$n), d$df$zh + 1L)] * pz[l + 1L] *
        dpois(d$df$y, mu)
      j <- a$z == l
      Pa <- .k3_mis(th[4L + l * 3L + 1:3], a$x1[j], l)
      ll <- ll + sum(log(Pa[cbind(seq_len(sum(j)), a$zh[j] + 1L)])) +
        sum(j) * log(pz[l + 1L])
    }
    -(ll + sum(log(dens)))
  }
  th0 <- c(coef(f, method = "il"), f$nuisance$il$eta)
  o <- optim(th0 + 0.03, nll, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 10000))
  expect_equal(unname(th0), unname(o$par), tolerance = 1e-5)
  expect_equal(dim(f$nuisance$il$Pi), c(3L, 3L))
  expect_equal(unname(colSums(f$nuisance$il$Pi)), rep(1, 3))
})

test_that("K = 3 formulas remove the bias when the probabilities depend on x", {
  skip_on_cran()
  d <- .k3_data(n = 12000L, nv = 4000L, seed = 9L)
  m <- c("bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
  f <- .k3_fit(d, c("naive", m), mc_control = .k3_quiet)
  truth <- c(0.5, -0.4, 0.3, 0.3)
  for (mm in setdiff(m, "bca"))
    expect_lt(max(abs(coef(f, method = mm) - truth) / f$se[[mm]]), 3.5,
              label = mm)
  expect_gt(max(abs(coef(f, method = "naive") - truth) / f$se$naive), 5)
})

test_that("estfun() and bread() of cs use the per-row probabilities", {
  d <- .k3_data(type = "external", seed = 21L)
  f <- suppressWarnings(mcglm(
    y ~ mc(zh) + x1, data = d$df, family = poisson(), method = "cs",
    validation = d$val, misclass_formula = ~ x1, prevalence_formula = ~ x1,
    mc_control = .k3_quiet))
  ef <- sandwich::estfun(f, method = "cs")
  expect_lt(max(abs(colMeans(ef))), 1e-8)
  # bread = inverse of the Jacobian of the mean estimating function
  psi <- coef(f, method = "cs")
  g <- function(b) {
    f2 <- f
    f2$coefficients$cs <- stats::setNames(b, names(psi))
    colMeans(sandwich::estfun(f2, method = "cs"))
  }
  J <- vapply(seq_along(psi), function(k) {
    h <- 1e-6 * max(1, abs(psi[k]))
    e <- replace(numeric(length(psi)), k, h)
    (g(psi + e) - g(psi - e)) / (2 * h)
  }, numeric(length(psi)))
  expect_equal(unname(solve(-J)), unname(sandwich::bread(f, method = "cs")),
               tolerance = 1e-5)
})
