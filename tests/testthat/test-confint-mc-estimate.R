# confint.mc_estimate(): Wald intervals for the misclassification
# parameters; prevalence intervals per class and cell that stay valid when
# a prevalence is 0.

# K = 3, constant Pi, external audit with design weights; the main study's
# prevalence in cell w is (0.6, 0.4 - delta, delta).
.cm_data <- function(seed = 1L, delta = 0, nv = 450L, n = 3000L,
                     audit_prev = c(0.4, 0.35, 0.25), audit_cells = FALSE) {
  set.seed(seed)
  lv <- c("a", "b", "c")
  cl <- c("u", "v", "w")
  Pi <- matrix(c(0.85, 0.1, 0.05, 0.1, 0.8, 0.1, 0.05, 0.15, 0.8), 3)
  P <- rbind(u = c(0.5, 0.3, 0.2), v = c(0.4, 0.4, 0.2),
             w = c(0.6, 0.4 - delta, delta))
  draw_zh <- function(z) vapply(z, function(l) sample(0:2, 1, prob = Pi[, l + 1L]), 0)
  draw_z <- function(f) vapply(as.character(f), function(k) sample(0:2, 1, prob = P[k, ]), 0)
  fa <- factor(sample(cl, nv, TRUE), cl)
  za <- if (audit_cells) draw_z(fa) else sample(0:2, nv, TRUE, prob = audit_prev)
  d <- exp(stats::rnorm(nv, 0, 0.4))
  zha <- draw_zh(za)
  vs <- validation_sample(z = factor(lv[za + 1L], lv),
                          z_hat = factor(lv[zha + 1L], lv),
                          weights = d, data = data.frame(f = fa))
  fm <- factor(sample(cl, n, TRUE), cl)
  dat <- data.frame(f = fm, zh = factor(lv[draw_zh(draw_z(fm)) + 1L], lv))
  list(vs = vs, dat = dat, lv = lv, za = za, zha = zha, fa = fa, d = d)
}

.cm_fit <- function(d, src, ...) {
  suppressWarnings(estimate_mc(d$vs, z_hat = d$dat$zh, levels = d$lv,
                               data = d$dat, control = control_mc(
                                 prevalence = src, on_ill = "none"), ...))
}

test_that("em: interior cells get the Wald interval, zero cells [0, u]", {
  d <- .cm_data(seed = 2L, delta = 0)
  e <- .cm_fit(d, "em", prevalence_formula = ~ f)
  ci <- confint(e)
  expect_equal(colnames(ci), c("2.5 %", "97.5 %"))
  expect_equal(rownames(ci)[-(1:6)],
               as.vector(outer(0:2, c("u", "v", "w"),
                               function(l, k) sprintf("pi[%d,%s]", l, k))))
  se <- sqrt(diag(vcov(e)))
  z <- stats::qnorm(0.975)
  for (nm in c("Pi[1,0]", "pi[1,u]", "pi[2,v]")) {
    expect_equal(unname(ci[nm, ]),
                 unname(pmin(pmax(e$eta[nm] + c(-z, z) * se[nm], 0), 1)),
                 tolerance = 1e-6, label = nm)
  }
  # the unconstrained root of each cell is Pi^-1 p
  cl <- .mc_ci_cells(e)
  for (k in 1:3) {
    i <- cl$main[, k] == 1
    p <- tabulate(as.integer(d$dat$zh[i]), 3) / sum(i)
    r <- .mc_ci_cell_root(e$Pi[as.integer(d$dat$zh[i]), ], rep(1, sum(i)),
                          cl$Pc[, k])
    expect_equal(r, as.numeric(solve(e$Pi, p)), tolerance = 1e-8)
  }
  est <- attr(ci, "estimate")
  zero <- names(est)[est == 0]
  for (nm in zero) {
    if (is.na(ci[nm, 1L])) next
    expect_equal(ci[nm, 1L], 0)
    expect_gt(ci[nm, 2L], 0)
  }
  expect_equal(unname(est[c("pi[0,u]", "pi[1,u]", "pi[2,u]")]),
               unname(e$map(e$eta)$alpha[, 1]))
})

test_that("em without a formula: one cell, the same construction", {
  d <- .cm_data(seed = 3L)
  e <- .cm_fit(d, "em")
  ci <- confint(e)
  expect_equal(rownames(ci)[-(1:6)], c("pi[0]", "pi[1]", "pi[2]"))
  p <- tabulate(as.integer(d$dat$zh), 3) / nrow(d$dat)
  root <- as.numeric(solve(e$Pi, p))
  expect_true(all(ci[-(1:6), 1] <= pmax(root, 0) + 1e-12))
  expect_true(all(ci[-(1:6), 2] >= pmin(root, 1) - 1e-12))
})

test_that("em: an empty interval is NA with a warning", {
  # the audit's class-b units at w carry class-c proxies: Pi does not hold
  d <- .cm_data(seed = 4L, delta = 0)
  za <- d$za
  za[d$fa == "w" & za == 2L] <- 1L
  zh <- d$zha
  vs <- validation_sample(z = factor(d$lv[za + 1L], d$lv),
                          z_hat = factor(d$lv[zh + 1L], d$lv), weights = d$d,
                          data = data.frame(f = d$fa))
  d$vs <- vs
  e <- .cm_fit(d, "em", prevalence_formula = ~ f)
  expect_warning(ci <- confint(e), "no prevalence in \\[0, 1\\]")
  expect_true(is.na(ci["pi[2,w]", 1L]))
})

test_that("em with a misclassification model uses row-specific Pi", {
  d <- .cm_data(seed = 5L, delta = 0.1)
  e <- .cm_fit(d, "em", prevalence_formula = ~ f, misclass_formula = ~ f)
  ci <- confint(e)
  se <- sqrt(diag(vcov(e)))
  z <- stats::qnorm(0.975)
  nm <- "pi[1,v]"
  expect_equal(unname(ci[nm, ]),
               unname(pmin(pmax(e$eta[nm] + c(-z, z) * se[nm], 0), 1)),
               tolerance = 1e-6)
})

test_that("validation: Clopper-Pearson at the effective sample size", {
  d <- .cm_data(seed = 6L, delta = 0, audit_cells = TRUE)
  e <- .cm_fit(d, "validation", prevalence_formula = ~ f)
  ci <- confint(e)
  i <- d$fa == "w"
  n_kish <- sum(d$d[i])^2 / sum(d$d[i]^2)
  expect_equal(attr(ci, "estimate")[["pi[2,w]"]], 0)
  expect_equal(unname(ci["pi[2,w]", ]), c(0, 1 - 0.025^(1 / n_kish)),
               tolerance = 1e-10)
  # an interior share: n* = p(1 - p) / v with the linearisation variance
  j <- d$fa == "u"
  y <- d$za[j] == 1L
  p <- sum(d$d[j] * y) / sum(d$d[j])
  v <- sum((d$d[j] * (y - p) / sum(d$d[j]))^2)
  n_eff <- min(p * (1 - p) / v, sum(d$d[j])^2 / sum(d$d[j]^2))
  x <- n_eff * p
  expect_equal(unname(ci["pi[1,u]", ]),
               c(stats::qbeta(0.025, x, n_eff - x + 1),
                 stats::qbeta(0.975, x + 1, n_eff - x)), tolerance = 1e-8)
})

test_that("continuous prevalence formulas get Wald intervals; parm subsets", {
  d <- .cm_data(seed = 7L)
  d$dat$x <- stats::rnorm(nrow(d$dat))
  e <- suppressWarnings(estimate_mc(d$vs, z_hat = d$dat$zh, levels = d$lv,
                                    data = d$dat, prevalence_formula = ~ x,
                                    control = control_mc(prevalence = "em")))
  ci <- confint(e, level = 0.9)
  se <- sqrt(diag(vcov(e)))
  z <- stats::qnorm(0.95)
  expect_equal(unname(ci[names(e$eta), 1]), unname(e$eta - z * se))
  expect_equal(colnames(ci), c("5 %", "95 %"))
  sub <- confint(e, parm = names(e$eta)[1:2])
  expect_equal(dim(sub), c(2L, 2L))
  expect_length(attr(sub, "estimate"), 2L)
})

test_that("validation intervals follow Horvitz-Thompson shares", {
  set.seed(3)
  z <- sample(0:2, 300, TRUE, c(.5, .3, .2))
  zh <- ifelse(runif(300) < .85, z, (z + 1) %% 3)
  d <- ifelse(zh == 0, 4, 1.5)
  vs <- validation_sample(z = factor(z), z_hat = factor(zh), weights = d,
                          estimator = "ht", N = sum(d) * 1.05)
  e <- estimate_mc(vs, levels = c("0", "1", "2"))
  ci <- confint(e)
  rows <- grep("^pi", rownames(ci))
  expect_equal(unname(attr(ci, "estimate")[rows]), unname(e$pi),
               tolerance = 1e-12)
  expect_true(all(ci[rows, 1] < e$pi & e$pi < ci[rows, 2]))
  # Clopper-Pearson at n* = p(1 - p) / v from the HT sandwich, capped at Kish
  ip <- e$blocks$prevalence
  v <- e$vcov[ip, ip][1, 1]
  p <- e$pi[2]
  n_kish <- sum(d)^2 / sum(d^2)
  n <- min(p * (1 - p) / v, n_kish)
  expect_equal(unname(ci[rows[2], ]),
               c(qbeta(.025, n * p, n - n * p + 1),
                 qbeta(.975, n * p + 1, n - n * p)), tolerance = 1e-10)
})
