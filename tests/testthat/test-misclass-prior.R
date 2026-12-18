# control_mc(misclass_prior = c): pseudo-units for a misclassification
# model, so that separation and empty cells give finite estimates and
# standard errors.

# K = 3, external audit with design weights and a factor g. With sep = TRUE
# class 0 is never misclassified at g3 (separation) and class 2 has no
# audited unit at g3 (empty cell).
.mp_data <- function(seed = 1L, nv = 400L, n = 2500L, sep = TRUE) {
  set.seed(seed)
  lv <- c("a", "b", "c")
  gl <- c("g1", "g2", "g3")
  draw <- function(z, g) {
    acc <- c(0.85, 0.8, 0.75)[z + 1L] - ifelse(g == "g2", 0.1, 0)
    ifelse(stats::runif(length(z)) < acc, z,
           (z + sample(1:2, length(z), TRUE)) %% 3L)
  }
  g <- factor(sample(gl, nv, TRUE, prob = c(0.55, 0.35, 0.1)), gl)
  z <- sample(0:2, nv, TRUE, prob = c(0.45, 0.35, 0.2))
  zh <- draw(z, g)
  if (sep) {
    z[g == "g3" & z == 2L] <- 1L
    zh[g == "g3"] <- z[g == "g3"]
  }
  d <- exp(stats::rnorm(nv, 0, 0.4))
  vs <- validation_sample(z = factor(lv[z + 1L], lv),
                          z_hat = factor(lv[zh + 1L], lv), weights = d,
                          data = data.frame(g = g))
  gm <- factor(sample(gl, n, TRUE, prob = c(0.45, 0.35, 0.2)), gl)
  zm <- sample(0:2, n, TRUE, prob = c(0.4, 0.35, 0.25))
  dat <- data.frame(g = gm, zh = factor(lv[draw(zm, gm) + 1L], lv),
                    y = 1 + c(0, 0.5, -0.4)[zm + 1L] + stats::rnorm(n))
  list(vs = vs, dat = dat, lv = lv, audit = data.frame(z, zh, g, d))
}

test_that("control_mc() validates misclass_prior", {
  expect_error(control_mc(misclass_prior = -1), "non-negative")
  expect_error(control_mc(misclass_prior = c(1, 2)), "non-negative")
  expect_equal(control_mc()$misclass_prior, 0)
})

test_that("separate slopes with a factor give the closed form", {
  d <- .mp_data(seed = 2L, sep = FALSE)
  for (cpr in c(0.5, 2)) {
    e <- estimate_mc(d$vs, z_hat = d$dat$zh, levels = d$lv, data = d$dat,
                     misclass_formula = ~ g,
                     control = control_mc(misclass_slopes = "separate",
                                          misclass_prior = cpr))
    a <- d$audit
    for (l in 0:2) for (k in levels(a$g)) {
      i <- a$z == l & a$g == k
      cnt <- tapply(a$d[i], factor(a$zh[i], 0:2), sum)
      cnt[is.na(cnt)] <- 0
      ii <- a$z == l
      Tl <- tapply(a$d[ii], factor(a$zh[ii], 0:2), sum)
      Tl[is.na(Tl)] <- 0
      u <- mean(a$d[ii])
      cf <- (cnt + cpr * u * Tl / sum(Tl)) / (sum(cnt) + cpr * u)
      v <- e$designs$mis$v[which(i)[1L], , drop = FALSE]
      expect_equal(drop(.mc_mis_probs(e$beta[[l + 1L]], v, l, 3L)),
                   as.numeric(cf), tolerance = 1e-8)
    }
    expect_equal(sum(e$misclass$model$prior$h), 3)
    expect_lt(max(abs(e$score(e$eta))), 1e-6)
  }
})

test_that("the prior gives finite standard errors under separation", {
  d <- .mp_data(seed = 3L)
  fit0 <- function(cpr, slopes) {
    estimate_mc(d$vs, z_hat = d$dat$zh, levels = d$lv, data = d$dat,
                misclass_formula = ~ g,
                control = control_mc(misclass_prior = cpr,
                                     misclass_slopes = slopes,
                                     prevalence = "em"))
  }
  w <- character()
  e0 <- withCallingHandlers(fit0(0, "shared"), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("misclass_prior = 1", w)))
  expect_true(anyNA(vcov(e0)))
  for (slopes in c("shared", "separate")) {
    w <- character()
    e1 <- withCallingHandlers(fit0(1, slopes), warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
    expect_false(any(grepl("separation|singular", w)), label = slopes)
    expect_false(anyNA(vcov(e1)), label = slopes)
    expect_lt(max(abs(e1$eta)), 15)
    # the pseudo-units' meat sits in the misclassification block only
    Bp <- e1$meat_prior
    j <- e1$blocks$Pi
    expect_gt(min(eigen(Bp[j, j], symmetric = TRUE)$values), -1e-10)
    expect_equal(max(abs(Bp[-j, ])), 0)
  }
  expect_output(print(e1), "Prior: 1 pseudo-unit")
})

test_that("every mcglm() method runs with the prior; il's Jacobian is exact", {
  d <- .mp_data(seed = 4L)
  jd <- NULL
  op <- options(mismeasured.check_il_jacobian = function(x)
    jd <<- max(abs(x$analytic - x$numeric)) / max(abs(x$numeric)))
  on.exit(options(op))
  for (slopes in c("shared", "separate")) for (fb in c(1, 0)) {
    ctl <- control_mc(misclass_slopes = slopes, misclass_prior = 1,
                      prevalence = "em", il_feedback = fb,
                      covariate_check = "none")
    f <- suppressWarnings(mcglm(y ~ mc(zh), data = d$dat, validation = d$vs,
                                family = "gaussian",
                                method = c("ec", "il", "sub", "cs"),
                                misclass_formula = ~ g, mc_control = ctl))
    for (m in c("ec", "il", "sub", "cs"))
      expect_false(anyNA(vcov(f, method = m)),
                   label = paste(slopes, fb, m))
    expect_lt(jd, 1e-6)
    if (fb == 0) expect_s3_class(f$transport_test, "mc_transport")
  }
})

test_that("a vanishing prior reproduces maximum likelihood on interior data", {
  d <- .mp_data(seed = 5L, sep = FALSE)
  fit <- function(cpr) estimate_mc(d$vs, z_hat = d$dat$zh, levels = d$lv,
                                   data = d$dat, misclass_formula = ~ g,
                                   control = control_mc(misclass_prior = cpr))
  e0 <- fit(0)
  e1 <- fit(1e-7)
  expect_equal(unname(e1$eta), unname(e0$eta), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(e1$vcov))), unname(sqrt(diag(e0$vcov))),
               tolerance = 1e-4)
  expect_null(e0$meat_prior)
})
