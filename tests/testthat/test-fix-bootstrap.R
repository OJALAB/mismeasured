# Bootstrap replicates (issue #29): frequency weights count as units,
# cbind() responses.

.b29_data <- function() {
  set.seed(5)
  n <- 2000; nv <- 300; lv <- c("a", "b")
  z <- rbinom(n, 1, .4); x <- rbinom(n, 1, .5)
  zh <- ifelse(runif(n) < ifelse(z == 1, .85, .90), z, 1 - z)
  y <- rbinom(n, 1, plogis(-1 + z + .5 * x))
  dat <- data.frame(y, x, zh = factor(lv[zh + 1], lv))
  zv <- rbinom(nv, 1, .4)
  zhv <- ifelse(runif(nv) < ifelse(zv == 1, .85, .90), zv, 1 - zv)
  vs <- validation_sample(z = factor(lv[zv + 1], lv),
                          z_hat = factor(lv[zhv + 1], lv))
  agg <- aggregate(list(w = rep(1, n)),
                   by = list(y = dat$y, x = dat$x, zh = dat$zh), FUN = sum)
  grp <- aggregate(list(s = dat$y, f = 1 - dat$y),
                   by = list(x = dat$x, zh = dat$zh), FUN = sum)
  grp$t <- grp$s + grp$f
  grp$p <- grp$s / grp$t
  list(dat = dat, vs = vs, agg = agg, grp = grp)
}

test_that("bootstrap SEs do not depend on the layout of the data (#29)", {
  skip_on_cran()
  g <- .b29_data()
  se <- function(f) sqrt(diag(vcov(f, method = "sub")))
  for (bt in c("frw", "resample")) {
    ctl <- control_mc(variance = "bootstrap", B = 100, seed = 1, bootstrap = bt)
    fit <- function(formula, data, ...)
      mcglm(formula, data = data, family = "binomial", validation = g$vs,
            method = "sub", mc_control = ctl, ...)
    unit <- fit(y ~ mc(zh) + x, g$dat)
    agg  <- fit(y ~ mc(zh) + x, g$agg, weights = g$agg$w)
    prop <- fit(p ~ mc(zh) + x, g$grp, weights = g$grp$t)
    cbnd <- fit(cbind(s, f) ~ mc(zh) + x, g$grp)
    # 0.8.0: 1.67 instead of 0.144 for aggregated rows; cbind() stopped
    for (f in list(agg, prop, cbnd)) {
      r <- se(f) / se(unit)
      expect_true(all(r > 0.75 & r < 1.33), info = bt)
    }
    expect_equal(se(prop), se(cbnd))
    # unit weights draw as no weights do
    expect_equal(se(fit(y ~ mc(zh) + x, g$dat, weights = rep(1, nrow(g$dat)))),
                 se(unit))
  }
})
