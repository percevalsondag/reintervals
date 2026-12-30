# Verification of the GPQ tolerance interval (gpq_two_sided = "approx" and
# "content"; the auto route of random-slope models, method = "gpq" on
# random-intercept models, and ti_gpq_raw()) against the independent
# implementation of helper-independent.R (ind_gpq_design_rs / _ri,
# ind_gpq_draws, ind_gpq_limits), written from Oliva-Aviles & Hauser (2025,
# Secs. 3, 4.1, 4.3, Steps 1-3) and Liao, Lin & Iyer (2005, eqs. 1-2): the
# design pieces from lm.fit() on the raw data, the between-lot variance pivot
# and the "content" half-widths solved per draw by uniroot(). No package draw,
# pivot or intermediate is used: the pivot draws U, Q, Z are generated here
# under the documented seed contract (?lmm_interval_control: under
# withr::with_seed(seed), U ~ chi2(df), Q ~ chi2(K - 1), Z ~ N(0, 1), M each).
#
# Tolerance 1e-8 relative: on the same draws the two differ by the root
# solvers (package: vectorized bisection and safeguarded Newton; here
# uniroot() at tol 1e-13) and, for draws clamped at the boundary of the
# between-lot variance, by the package's numerical right-hand limit (here the
# exact limit). Observed: <= 1e-12 without boundary draws, 7e-11 on the
# unbalanced fit below (15% of draws at the boundary).

gpq_M <- 5000L; gpq_seed <- 21L
gpq_pivots_here <- function(df, K) withr::with_seed(gpq_seed, list(
  U = stats::rchisq(gpq_M, df), Q = stats::rchisq(gpq_M, K - 1), Z = stats::rnorm(gpq_M)))
gpq_ctl <- function(ts) lmm_interval_control(seed = gpq_seed, M = gpq_M, gpq_two_sided = ts)
gpq_unbal <- function() {
  set.seed(1); K <- 6
  d <- do.call(rbind, lapply(1:K, function(k) {
    tt <- sort(sample(c(0, 1, 3, 6, 9, 12, 18, 24), sample(3:7, 1)))
    data.frame(lot = k, time = tt)
  }))
  d$lot <- factor(d$lot)
  d$y <- 100 - 0.5 * d$time + stats::rnorm(K, 0, 0.05)[d$lot] + stats::rnorm(nrow(d), 0, 1)
  d
}

test_that("random-slope GPQ tolerance interval (auto route and ti_gpq_raw): 'approx' and 'content', both targets, all sides, equal the independent implementation", {
  ss <- lme4::sleepstudy
  m <- ind_fit(Reaction ~ Days + (1 + Days | Subject), ss)
  ub <- gpq_unbal()
  t0s <- c(0, 15)
  for (t0 in t0s) {
    ds <- ind_gpq_design_rs(ss$Reaction, ss$Days, ss$Subject, t0)
    pv <- gpq_pivots_here(ds$df, ds$K)
    dr <- ind_gpq_draws(ds, pv$U, pv$Q, pv$Z)
    dsu <- ind_gpq_design_rs(ub$y, ub$time, ub$lot, t0)
    pvu <- gpq_pivots_here(dsu$df, dsu$K)
    dru <- ind_gpq_draws(dsu, pvu$U, pvu$Q, pvu$Z)
    for (ts in c("approx", "content")) for (s in c("two.sided", "lower", "upper")) {
      for (over in c("observation", "group_mean")) {
        x <- ind_quiet(ti_lmm(m, data.frame(Days = t0), P = 0.9, over = over, sides = s,
                              control = gpq_ctl(ts)))
        expect_identical(x$method, "gpq")
        r <- ind_gpq_limits(dr, 0.9, 0.95, as.numeric(over == "observation"), s, ts)
        expect_equal(c(x$lower, x$upper), r, tolerance = 1e-8, info = paste(t0, ts, s, over))
      }
      raw <- ind_quiet(ti_gpq_raw(ub$y, ub$time, ub$lot, t0 = t0, P = 0.9, sides = s,
                                  control = gpq_ctl(ts)))
      r <- ind_gpq_limits(dru, 0.9, 0.95, 1, s, ts)
      expect_equal(c(raw$lower, raw$upper), r, tolerance = 1e-8, info = paste("raw", t0, ts, s))
      skip_on_cran()   # CRAN runs t0 = 0, "approx", two-sided
    }
  }
  ## the unbalanced fit exercises the boundary of the between-lot variance pivot
  raw <- ind_quiet(ti_gpq_raw(ub$y, ub$time, ub$lot, t0 = 6, control = gpq_ctl("content")))
  expect_gt(ind_dg(raw)$frac_boundary, 0.1)
})

test_that("random-intercept GPQ tolerance interval (method = 'gpq'; q = 0 and q = 1): 'approx' and 'content', both targets, all sides, equal the independent implementation", {
  cases <- list(q0 = list(conc ~ 1 + (1 | run), hk_assay, NULL, numeric(0)),
                q1 = list(Reaction ~ Days + (1 | Subject), lme4::sleepstudy,
                          data.frame(Days = 15), 15))
  for (k in names(cases)) {
    cs <- cases[[k]]
    m <- ind_fit(cs[[1]], cs[[2]])
    X0 <- lme4::getME(m, "X")[, -1, drop = FALSE]
    ds <- ind_gpq_design_ri(as.numeric(lme4::getME(m, "y")), X0, lme4::getME(m, "flist")[[1]],
                            cs[[4]])
    pv <- gpq_pivots_here(ds$df, ds$K)
    dr <- ind_gpq_draws(ds, pv$U, pv$Q, pv$Z)
    for (ts in c("approx", "content")) for (s in c("two.sided", "lower", "upper"))
      for (over in c("observation", "group_mean")) {
        x <- ind_quiet(ti_lmm(m, cs[[3]], P = 0.9, over = over, sides = s, method = "gpq",
                              control = gpq_ctl(ts)))
        r <- ind_gpq_limits(dr, 0.9, 0.95, as.numeric(over == "observation"), s, ts)
        expect_equal(c(x$lower, x$upper), r, tolerance = 1e-8, info = paste(k, ts, s, over))
        if (over == "group_mean") skip_on_cran()   # CRAN runs q = 0, "approx", two-sided
      }
  }
})
