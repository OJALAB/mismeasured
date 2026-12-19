# --------------------------------------------------------------------------
# Input handling of mcglm(): labelled Pi, missing responses, grouped
# binomial responses. Each used to give a silently wrong answer.
# --------------------------------------------------------------------------

.inp_sim <- function(n = 3000, seed = 1) {
  set.seed(seed)
  lv <- c("low", "mid", "high")
  Pi <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3, 3,
               dimnames = list(lv, lv))
  z <- sample(1:3, n, TRUE, c(.5, .3, .2))
  zh <- vapply(z, function(k) sample(1:3, 1, prob = Pi[, k]), 0L)
  x1 <- rnorm(n)
  y <- rpois(n, exp(c(0, .7, 1.2)[z] + .2 + .3 * x1))
  # factor(): alphabetical levels high, low, mid
  list(d = data.frame(y = y, z = factor(lv[zh]), x1 = x1), Pi = Pi)
}

test_that("a labelled Pi is matched to the factor levels by name", {
  s <- .inp_sim()
  d <- s$d
  Pi <- s$Pi
  al <- levels(d$z)
  expect_identical(al, c("high", "low", "mid"))
  ref <- mcglm(y ~ mc(z, unname(Pi[al, al])) + x1, d, "poisson",
               method = "cs")
  named <- mcglm(y ~ mc(z, Pi) + x1, d, "poisson", method = "cs")
  expect_equal(coef(named), coef(ref))
  expect_equal(vcov(named), vcov(ref))
  # as the Pi argument, and with column names only
  expect_equal(coef(mcglm(y ~ mc(z) + x1, d, "poisson", method = "cs",
                          Pi = Pi)), coef(ref))
  Pc <- Pi
  rownames(Pc) <- NULL
  expect_equal(coef(mcglm(y ~ mc(z, Pc) + x1, d, "poisson", method = "cs")),
               coef(ref))
  # positional use of the name order would have given something else
  wrong <- mcglm(y ~ mc(z, unname(Pi)) + x1, d, "poisson", method = "cs")
  expect_gt(max(abs(coef(wrong) - coef(ref))), 0.1)
  # the exported parser returns Pi in the order of the levels
  pp <- mc_parse_formula(y ~ mc(z, Pi) + x1, d)
  expect_equal(unname(pp$Pi), unname(Pi[al, al]))
})

test_that("a pi_z named by the factor levels is matched by name", {
  s <- .inp_sim()
  d <- s$d
  Pi <- s$Pi
  al <- levels(d$z)
  pi3 <- c(low = .5, mid = .3, high = .2)
  ref <- mcglm(y ~ mc(z, Pi) + x1, d, "poisson", method = "sub",
               pi_z = unname(pi3[al]))
  named <- mcglm(y ~ mc(z, Pi) + x1, d, "poisson", method = "sub",
                 pi_z = pi3)
  expect_equal(unname(coef(named)), unname(coef(ref)))
  expect_equal(unname(vcov(named)), unname(vcov(ref)))
  # positional use of the name order would have given something else
  wrong <- mcglm(y ~ mc(z, Pi) + x1, d, "poisson", method = "sub",
                 pi_z = unname(pi3))
  expect_gt(max(abs(coef(wrong) - coef(ref))), 0.1)
  expect_error(mcglm(y ~ mc(z, Pi) + x1, d, "poisson", method = "sub",
                     pi_z = c(a = .5, b = .3, c = .2)),
               "names of pi_z")
})

test_that("Pi names that are not the factor levels are an error", {
  s <- .inp_sim(500)
  Pb <- s$Pi
  dimnames(Pb) <- list(c("a", "b", "c"), c("a", "b", "c"))
  expect_error(mcglm(y ~ mc(z, Pb) + x1, s$d, "poisson", method = "cs"),
               "do not match the levels")
  expect_error(mcglm(y ~ mc(z) + x1, s$d, "poisson", method = "cs", Pi = Pb),
               "do not match the levels")
})

test_that("an integer-coded proxy keeps positional use of a labelled Pi", {
  s <- .inp_sim(1500)
  d <- s$d
  al <- levels(d$z)
  P <- s$Pi[al, al]
  zi <- as.integer(d$z) - 1L
  a <- mcglm(d$y, z_hat = zi, x = cbind(1, d$x1), family = "poisson",
             method = "cs", Pi = P)
  b <- mcglm(d$y, z_hat = zi, x = cbind(1, d$x1), family = "poisson",
             method = "cs", Pi = unname(P))
  expect_equal(coef(a), coef(b))
  # labels "0", ..., "K-1" in another order are matched by name
  P01 <- unname(P)
  dimnames(P01) <- list(c("0", "1", "2"), c("0", "1", "2"))
  o <- c(3, 1, 2)
  cc <- mcglm(d$y, z_hat = zi, x = cbind(1, d$x1), family = "poisson",
              method = "cs", Pi = P01[o, o])
  expect_equal(coef(cc), coef(b))
})

test_that("rows with a missing response are dropped, as in glm()", {
  s <- .inp_sim(600)
  d <- s$d
  miss <- c(3, 77, 410)
  d$y[miss] <- NA
  d$w <- rep(1:2, length.out = nrow(d))
  meth <- c("naive", "bca", "bcm", "cs", "sub")
  expect_no_message(
    f <- mcglm(y ~ mc(z, s$Pi) + x1, d, "poisson", method = meth,
               weights = d$w))
  f0 <- mcglm(y ~ mc(z, s$Pi) + x1, d[-miss, ], "poisson", method = meth,
              weights = d$w[-miss])
  expect_identical(f$coefficients, f0$coefficients)
  expect_identical(f$se, f0$se)
  expect_identical(f$n, nrow(d) - 3L)
  expect_identical(as.integer(f$na.action), as.integer(miss))
  expect_null(f0$na.action)
  expect_length(fitted(f), nrow(d) - 3L)
  for (m in meth) expect_true(all(is.finite(f$se[[m]])), info = m)
  expect_output(print(f), "3 row\\(s\\) dropped: missing response")

  # matrix interface: the same fit, and a message with the count
  zc <- as.integer(d$z) - 1L
  X <- cbind(1, d$x1)
  expect_message(
    g <- mcglm(d$y, z_hat = zc, x = X, family = "poisson", method = meth,
               Pi = unname(s$Pi[levels(d$z), levels(d$z)]), weights = d$w),
    "3 row\\(s\\) with a missing response were dropped \\(n = 597\\)")
  expect_equal(unname(g$coefficients$cs), unname(f$coefficients$cs),
               tolerance = 1e-10)
  expect_equal(unname(g$se$bcm), unname(f$se$bcm), tolerance = 1e-10)

  # options(na.action = "na.fail") is honoured; Inf is not a missing value
  op <- options(na.action = "na.fail")
  expect_error(mcglm(y ~ mc(z, s$Pi) + x1, d, "poisson", method = "naive"),
               "3 missing value")
  options(op)
  d$y[5] <- Inf
  expect_error(mcglm(y ~ mc(z, s$Pi) + x1, d, "poisson", method = "naive"),
               "missing or non-finite")
})

test_that("an internal validation sample follows the dropped rows", {
  set.seed(31)
  n <- 1500
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .85), rbinom(n, 1, .1))
  d <- data.frame(y = rpois(n, exp(.2 + .6 * z)), zh = zh)
  miss <- c(10, 20, 30, 900)
  aud <- sort(c(sample(setdiff(seq_len(n), miss), 296), miss))
  d2 <- d
  d2$y[miss] <- NA
  meth <- c("naive", "cs", "sub")
  f <- mcglm(y ~ mc(zh), d2, "poisson", method = meth,
             validation = list(z = z[aud], index = aud))
  keep <- setdiff(seq_len(n), miss)
  aud0 <- match(setdiff(aud, miss), keep)
  f0 <- mcglm(y ~ mc(zh), d[keep, ], "poisson", method = meth,
              validation = list(z = z[keep][aud0], index = aud0))
  expect_identical(f$coefficients, f0$coefficients)
  expect_identical(f$se, f0$se)
  expect_identical(f$validation$n, 296L)

  # an estimate_mc() object of an internal audit cannot follow them
  est <- estimate_mc(validation_sample(z[aud], index = aud), z_hat = d2$zh)
  expect_error(mcglm(y ~ mc(zh, est), d2, "poisson", method = "cs"),
               "4 row\\(s\\) with a missing response were dropped")
})

test_that("a grouped binomial response is fitted as its 0/1 rows", {
  set.seed(4)
  N <- 1500
  z <- rbinom(N, 1, .4)
  zh <- ifelse(z == 1, rbinom(N, 1, .85), rbinom(N, 1, .1))
  x1 <- sample(0:4, N, TRUE) / 2
  P2 <- matrix(c(.9, .1, .15, .85), 2, 2)
  dl <- data.frame(y = rbinom(N, 1, plogis(-.5 + .8 * z + .3 * x1)),
                   zh = zh, x1 = x1)
  dg <- aggregate(cbind(s = y, m = 1) ~ zh + x1, dl, sum)
  dg$p <- dg$s / dg$m
  meth <- c("naive", "bca", "bcm", "cs", "cs_akn", "sub", "ec", "il",
            "onestep")
  expect_no_warning(
    fg <- mcglm(p ~ mc(zh, P2) + x1, dg, "binomial", weights = dg$m,
                method = meth, pi_z = .4))
  fl <- mcglm(y ~ mc(zh, P2) + x1, dl, "binomial", method = meth,
              pi_z = .4)
  for (m in meth) {
    expect_equal(fg$coefficients[[m]], fl$coefficients[[m]],
                 tolerance = 1e-6, info = m)
    expect_equal(fg$se[[m]], fl$se[[m]], tolerance = 1e-6, info = m)
  }
  # the hand-made 0/1 rows give the identical fit
  de <- rbind(data.frame(y = 1, w = dg$s, zh = dg$zh, x1 = dg$x1),
              data.frame(y = 0, w = dg$m - dg$s, zh = dg$zh, x1 = dg$x1))
  de <- de[de$w > 0, ]
  fe <- mcglm(y ~ mc(zh, P2) + x1, de, "binomial", weights = de$w,
              method = meth, pi_z = .4)
  expect_equal(fg$coefficients, fe$coefficients, tolerance = 1e-12)
  expect_equal(fg$se, fe$se, tolerance = 1e-12)

  # bookkeeping: fitted and residuals per row of the data, as in glm()
  expect_identical(fg$trials$n, nrow(dg))
  expect_identical(fg$n, nrow(de))
  expect_equal(nobs(fg), N)
  gl <- glm(p ~ zh + x1, binomial, dg, weights = m)
  expect_equal(unname(fitted(fg, method = "naive")), unname(fitted(gl)),
               tolerance = 1e-8)
  expect_equal(unname(residuals(fg, method = "naive", type = "deviance")),
               unname(residuals(gl, "deviance")), tolerance = 1e-6)
  expect_output(print(fg), "grouped binomial response")

  # matrix interface
  fm <- mcglm(dg$p, z_hat = dg$zh, x = cbind(1, dg$x1), family = "binomial",
              method = c("naive", "cs", "sub"), Pi = P2, pi_z = .4,
              weights = dg$m)
  expect_equal(unname(fm$se$cs), unname(fg$se$cs), tolerance = 1e-12)

  expect_error(mclm(p ~ mc(zh, P2), dg, weights = dg$m, method = "naive"),
               NA)
  # cbind(successes, failures), with an expression for the failures
  fc <- mcglm(cbind(s, m - s) ~ mc(zh, P2) + x1, dg, "binomial",
              method = meth, pi_z = .4)
  expect_identical(fc$coefficients, fg$coefficients)
  expect_identical(fc$se, fg$se)
})

test_that("a grouped response follows validation samples; fractions warn", {
  set.seed(8)
  N <- 2000
  z <- rbinom(N, 1, .4)
  zh <- ifelse(z == 1, rbinom(N, 1, .85), rbinom(N, 1, .1))
  x1 <- sample(0:3, N, TRUE)
  dl <- data.frame(y = rbinom(N, 1, plogis(-.5 + .8 * z + .2 * x1)),
                   zh = zh, x1 = x1)
  dg <- aggregate(cbind(s = y, m = 1) ~ zh + x1, dl, sum)
  dg$p <- dg$s / dg$m
  zv <- rbinom(400, 1, .4)
  zhv <- ifelse(zv == 1, rbinom(400, 1, .85), rbinom(400, 1, .1))
  val <- list(z = zv, z_hat = zhv)
  meth <- c("naive", "cs", "sub", "il")
  fg <- mcglm(p ~ mc(zh) + x1, dg, "binomial", weights = dg$m,
              method = meth, validation = val)
  fl <- mcglm(y ~ mc(zh) + x1, dl, "binomial", method = meth,
              validation = val)
  for (m in meth)
    expect_equal(fg$se[[m]], fl$se[[m]], tolerance = 1e-5, info = m)

  # not a whole number of successes: a fractional response, with a warning
  dg$q <- pmin(pmax(dg$p + .0123, .01), .99)
  expect_warning(
    mcglm(q ~ mc(zh, matrix(c(.9, .1, .15, .85), 2)) + x1, dg,
          "quasibinomial", weights = dg$m, method = c("naive", "cs"),
          pi_z = .4),
    "not a whole number of successes")
  expect_error(
    mcglm(q ~ mc(zh, matrix(c(.9, .1, .15, .85), 2)) + x1, dg, "binomial",
          method = "il", pi_z = .4), "0/1 response")
})
