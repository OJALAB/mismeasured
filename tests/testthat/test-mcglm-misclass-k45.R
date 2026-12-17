# misclass_formula with K = 4 and K = 5: independent references written for
# any K (shared-slope logits, stacked sandwich, joint likelihood of "il").

# Errors from true class l occur with P = plogis(b0 + b1 x1) and go to
# (l + c) mod K with probability proportional to dest[c], so the
# shared-slopes model holds.
.kk_gen <- function(n, K, b = c(-1.6, 0.5), prev_x = TRUE) {
  x1 <- rnorm(n)
  lin <- cbind(0, sapply(seq_len(K - 1L), function(l)
    prev_x * 0.3 * (-1)^l * x1 - 0.2 * l))
  P <- exp(lin) / rowSums(exp(lin))
  z <- vapply(seq_len(n), function(i) sample.int(K, 1L, prob = P[i, ]),
              integer(1)) - 1L
  err <- rbinom(n, 1L, plogis(b[1] + b[2] * x1))
  dest <- rev(seq_len(K - 1L)) + 2
  shift <- sample.int(K - 1L, n, TRUE, prob = dest)
  data.frame(x1 = x1, z = z, zh = ifelse(err == 1L, (z + shift) %% K, z))
}

.kk_data <- function(K, n = 1500L, nv = 1000L, seed = 1L, type = "internal",
                     ...) {
  set.seed(seed)
  m <- .kk_gen(n, K, ...)
  gam <- c(0, seq(0.5, -0.5, length.out = K - 1L))
  m$y <- rpois(n, exp(0.3 + gam[m$z + 1L] + 0.3 * m$x1))
  if (type == "internal") {
    idx <- sort(sample.int(n, nv))
    val <- validation_sample(m$z[idx], index = idx)
    audit <- m[idx, ]
  } else {
    audit <- .kk_gen(nv, K, ...)
    val <- validation_sample(audit$z, audit$zh, data = audit["x1"])
  }
  list(df = m, val = val, audit = audit, n = n, nv = nv, K = K,
       truth = c(gam[-1L], 0.3, 0.3))
}

.kk_quiet <- control_mc(covariate_check = "none")

.kk_solve <- function(start, f) {
  unname(nleqslv::nleqslv(unname(start), f,
                          control = list(ftol = 1e-13))$x)
}

# P(Z_hat = j | Z = l, x), columns j = 0, ..., K - 1, shared slopes:
# theta = (intercepts of codes 1, ..., K - 1, slope).
.kk_mis <- function(th, x, l, K) {
  e <- cbind(0, matrix(th[seq_len(K - 1L)], length(x), K - 1L, byrow = TRUE) +
               th[K] * x)
  P <- exp(e) / rowSums(exp(e))
  P[, ((seq_len(K) - 1L) - l) %% K + 1L, drop = FALSE]
}

for (K in 4:5) {
  test_that(paste0("K = ", K, ": shared and separate slopes"), {
    d <- .kk_data(K, n = 2000L, nv = 1800L, seed = K)
    est <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df, K = K,
                       misclass_formula = ~ x1)
    expect_length(est$eta, K * K + K - 1L)
    a <- d$audit
    for (l in c(0L, K - 1L)) {
      j <- a$z == l
      nll <- function(th)
        -sum(log(.kk_mis(th, a$x1[j], l, K)[cbind(seq_len(sum(j)),
                                                   a$zh[j] + 1L)]))
      o <- optim(c(rep(-3, K - 1L), 0), nll, method = "BFGS",
                 control = list(reltol = 1e-15, maxit = 2000))
      expect_equal(unname(est$eta[l * K + seq_len(K)]), o$par,
                   tolerance = 1e-4)
    }
    sep <- estimate_mc(d$val, z_hat = d$df$zh, data = d$df, K = K,
                       misclass_formula = ~ x1,
                       control = control_mc(misclass_slopes = "separate"))
    expect_length(sep$eta, K * (K - 1L) * 2L + K - 1L)
    j <- a$z == 1L
    code <- factor((a$zh[j] - 1L) %% K, levels = seq_len(K) - 1L)
    mn <- nnet::multinom(code ~ a$x1[j], trace = FALSE, reltol = 1e-14,
                         maxit = 2000)
    expect_equal(unname(sep$eta[2L * (K - 1L) + seq_len(2L * (K - 1L))]),
                 as.numeric(coef(mn)), tolerance = 1e-4)
    # the average Pi is column-stochastic
    expect_equal(unname(colSums(est$Pi)), rep(1, K))
  })

  test_that(paste0("K = ", K, ": ~ 1 reproduces the constant fits"), {
    d <- .kk_data(K, n = 1200L, nv = 700L, seed = 10L + K, prev_x = FALSE)
    m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
    f1 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, K = K,
                validation = d$val, misclass_formula = ~ 1,
                mc_control = .kk_quiet)
    f0 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = m, K = K,
                validation = d$val, mc_control = .kk_quiet)
    for (mm in m) {
      expect_equal(coef(f1, method = mm), coef(f0, method = mm),
                   tolerance = 1e-6, label = mm)
      # bcm's delta-method variance differentiates a finite difference
      expect_equal(vcov(f1, method = mm), vcov(f0, method = mm),
                   tolerance = if (mm == "bcm") 1e-3 else 1e-5, label = mm)
    }
  })

  test_that(paste0("K = ", K, ": cs, sub and cs_akn match an independent ",
                   "stacked sandwich"), {
    d <- .kk_data(K, n = 1000L, nv = 1200L, seed = 20L + K,
                  type = "external")
    fit <- mcglm(y ~ mc(zh) + x1, data = d$df, K = K, validation = d$val,
                 method = c("naive", "cs", "sub", "cs_akn"),
                 misclass_formula = ~ x1, prevalence_formula = ~ x1,
                 mc_control = .kk_quiet)
    s <- K - 1L
    n <- d$n
    y <- d$df$y
    X <- cbind(1, d$df$x1)
    zh <- d$df$zh
    xh <- cbind(outer(zh, seq_len(s), "==") * 1, X)
    a <- d$audit
    Va <- cbind(1, a$x1)
    n_mis <- K * K
    n_eta <- n_mis + 2L * s
    prev <- function(al, V) {
      e <- cbind(0, V %*% rbind(al[seq_len(s)], al[s + seq_len(s)]))
      exp(e) / rowSums(exp(e))
    }
    g_rows <- function(th) {
      out <- matrix(0, d$nv, n_eta)
      for (l in seq_len(K) - 1L) {
        code <- (a$zh - l) %% K
        Pj <- .kk_mis(th[l * K + seq_len(K)], a$x1, l, K)
        Pc <- Pj[, ((seq_len(K) - 1L) + l) %% K + 1L, drop = FALSE]
        R <- outer(code, seq_len(s), "==") - Pc[, -1L, drop = FALSE]
        out[, l * K + seq_len(K)] <- (a$z == l) * cbind(R, rowSums(R) * a$x1)
      }
      R <- outer(a$z, seq_len(s), "==") - prev(th[n_mis + seq_len(2L * s)],
                                               Va)[, -1L]
      out[, n_mis + seq_len(2L * s)] <- cbind(R, R * a$x1)
      out
    }
    U_rows <- function(meth, psi, th) {
      Pi_i <- array(0, c(n, K, K))
      for (l in seq_len(K) - 1L)
        Pi_i[, , l + 1L] <- .kk_mis(th[l * K + seq_len(K)], d$df$x1, l, K)
      P <- prev(th[n_mis + seq_len(2L * s)], X)
      g <- c(0, psi[seq_len(s)])
      mu <- sapply(seq_len(K), function(k)
        exp(drop(X %*% psi[s + 1:2]) + g[k]))
      xi <- function(j) cbind(matrix(rep(seq_len(s) == j - 1L, each = n), n),
                              X)
      switch(meth,
        cs = {
          m <- matrix(0, n, s + 2L)
          for (l in seq_len(K)) for (j in seq_len(K))
            m <- m + Pi_i[, j, l] * P[, l] * xi(j) * (mu[, l] - mu[, j])
          xh * (y - exp(drop(xh %*% psi))) - m
        },
        sub = {
          L <- t(vapply(seq_len(n), function(i) Pi_i[i, zh[i] + 1L, ],
                        numeric(K)))
          W <- L * P / rowSums(L * P)
          xh * (y - rowSums(W * mu))
        },
        cs_akn = {
          sur <- t(vapply(seq_len(n), function(i) {
            p0 <- Pi_i[i, -1L, 1L]
            solve(Pi_i[i, -1L, -1L] - p0, (seq_len(s) == zh[i]) - p0)
          }, numeric(s)))
          cbind((y - mu[, -1L]) * sur,
                (y - (mu[, 1L] * (1 - rowSums(sur)) +
                        rowSums(mu[, -1L] * sur))) * X)
        })
    }
    th <- unname(fit$mc_estimate$eta)
    p <- s + 2L
    for (meth in c("cs", "sub", "cs_akn")) {
      total <- function(theta)
        c(colSums(U_rows(meth, theta[seq_len(p)], theta[-seq_len(p)])),
          colSums(g_rows(theta[-seq_len(p)])))
      psi <- .kk_solve(coef(fit, method = "naive"),
                       function(b) total(c(b, th))[seq_len(p)] / n)
      expect_equal(unname(coef(fit, method = meth)), psi, tolerance = 1e-7,
                   label = meth)
      A <- numDeriv::jacobian(total, c(psi, th),
                              method.args = list(r = 2))
      B <- crossprod(cbind(U_rows(meth, psi, th), matrix(0, n, n_eta))) +
        crossprod(cbind(matrix(0, d$nv, p), g_rows(th)))
      Vt <- solve(A) %*% B %*% t(solve(A))
      expect_equal(unname(vcov(fit, method = meth)),
                   Vt[seq_len(p), seq_len(p)], tolerance = 1e-5, label = meth)
    }
  })

  test_that(paste0("K = ", K, ": il maximises the joint likelihood"), {
    d <- .kk_data(K, n = 1200L, nv = 1200L, seed = 30L + K,
                  type = "external", prev_x = FALSE)
    f <- mcglm(y ~ mc(zh) + x1, data = d$df, validation = d$val, K = K,
               misclass_formula = ~ x1, method = c("naive", "il"))
    s <- K - 1L
    X <- cbind(1, d$df$x1)
    a <- d$audit
    nll <- function(th) {
      al <- th[s + 2L + K * K + seq_len(s)]
      pz <- exp(c(0, al)) / sum(exp(c(0, al)))
      g <- c(0, th[seq_len(s)])
      dens <- 0
      ll <- 0
      for (l in seq_len(K) - 1L) {
        tl <- th[s + 2L + l * K + seq_len(K)]
        Pm <- .kk_mis(tl, d$df$x1, l, K)
        mu <- exp(drop(X %*% th[s + 1:2]) + g[l + 1L])
        dens <- dens + Pm[cbind(seq_len(d$n), d$df$zh + 1L)] * pz[l + 1L] *
          dpois(d$df$y, mu)
        j <- a$z == l
        Pa <- .kk_mis(tl, a$x1[j], l, K)
        ll <- ll + sum(log(Pa[cbind(seq_len(sum(j)), a$zh[j] + 1L)])) +
          sum(j) * log(pz[l + 1L])
      }
      -(ll + sum(log(dens)))
    }
    th0 <- unname(c(coef(f, method = "il"), f$nuisance$il$eta))
    o <- optim(th0 + 0.02, nll, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 20000))
    expect_equal(th0, unname(o$par), tolerance = 1e-4)
  })
}

test_that("K = 5 formulas remove the bias when the probabilities depend on x", {
  skip_on_cran()
  d <- .kk_data(5L, n = 15000L, nv = 5000L, seed = 41L)
  m <- c("bcm", "cs", "sub", "ec", "il", "cs_akn")
  f <- mcglm(y ~ mc(zh) + x1, data = d$df, K = 5L, validation = d$val,
             method = c("naive", m), misclass_formula = ~ x1,
             prevalence_formula = ~ x1, mc_control = .kk_quiet)
  for (mm in m)
    expect_lt(max(abs(coef(f, method = mm) - d$truth) / f$se[[mm]]), 3.5,
              label = mm)
  expect_gt(max(abs(coef(f, method = "naive") - d$truth) / f$se$naive), 5)
})
