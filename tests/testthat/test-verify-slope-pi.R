# Verification of slope_pi_method = "reml" (the default random-slope
# prediction interval) against the independent implementation ind_slope_pi()
# (helper-independent.R): V_F from lme4's vcov(), V_G(t0) and s2e from
# VarCorr(), the Satterthwaite df of V_T = V_G + s2e from the ANALYTIC REML
# observed information (the package uses a numerical Hessian), and the
# documented containment df on a singular fit.
#
# Tolerances: on a non-singular fit the df differ only by the package's
# numerical Hessian (Richardson extrapolation on the standardized parameters;
# observed relative differences <= 3.1e-8 on these fits): df tolerance 1e-6,
# limits 1e-7 (relative). On a singular fit both use the integer containment
# df and the same variances: limits 1e-12.

ver_slope_singular <- function(lot_sd) {
  set.seed(1); K <- 6
  d <- expand.grid(time = c(0, 3, 6, 9, 12), lot = factor(1:K))
  d$y <- 100 - 0.5 * d$time + stats::rnorm(K, 0, lot_sd)[d$lot] +
    stats::rnorm(nrow(d), 0, if (lot_sd == 1) 0.5 else 1)
  d
}

test_that("slope_pi_method = 'reml' equals the independent implementation on non-singular fits (correlated and independent slopes; t0 inside and beyond the observed range; all sides)", {
  cases <- list(corr = Reaction ~ Days + (1 + Days | Subject),
                indep = Reaction ~ Days + (1 | Subject) + (0 + Days | Subject))
  t0s <- c(0, 4.5, 15)                         # Days observed 0..9: 15 extrapolates
  for (k in names(cases)) {
    m <- ind_fit(cases[[k]], lme4::sleepstudy)
    expect_false(lme4::isSingular(m))
    for (s in c("two.sided", "lower", "upper")) {
      if (s != "two.sided") skip_on_cran()   # CRAN runs the correlated fit, two-sided
      x <- ind_quiet(pi_lmm(m, newdata = data.frame(Days = t0s), sides = s))
      expect_identical(ind_dg(x)$df_rule, rep("satterthwaite", 3), info = k)
      for (i in seq_along(t0s)) {
        r <- ind_slope_pi(m, t0s[i], "Days", "Subject", sides = s)
        info <- paste(k, s, t0s[i])
        expect_equal(ind_dg(x)$df[i], r$df, tolerance = 1e-6, info = info)
        expect_equal(x$estimate[i], r$estimate, tolerance = 1e-12, info = info)
        expect_equal(c(x$lower[i], x$upper[i]), c(r$lower, r$upper), tolerance = 1e-7,
                     info = info)
      }
    }
  }
})

test_that("slope_pi_method = 'reml' equals the independent implementation on singular fits (containment df: B - 2 and n - 2 - 2B branches)", {
  ## lot_sd = 1: between-lot dominant, V_G / V_T >= 0.5 -> B - 2 = 4;
  ## lot_sd = 0.5: residual dominant, V_G / V_T < 0.5 -> n - 2 - 2B = 16
  for (cs in list(list(sd = 1, df = 4), list(sd = 0.5, df = 16))) {
    m <- ind_fit(y ~ time + (1 + time | lot), ver_slope_singular(cs$sd))
    expect_true(lme4::isSingular(m))
    for (s in c("two.sided", "lower", "upper")) {
      x <- ind_quiet(pi_lmm(m, newdata = data.frame(time = c(0, 6, 24)), sides = s))
      for (i in 1:3) {
        r <- ind_slope_pi(m, c(0, 6, 24)[i], "time", "lot", sides = s)
        info <- paste(cs$sd, s, i)
        expect_identical(r$df, cs$df, info = info)
        expect_identical(ind_dg(x)$df[i], r$df, info = info)
        expect_identical(ind_dg(x)$df_rule[i], "containment", info = info)
        expect_equal(c(x$lower[i], x$upper[i]), c(r$lower, r$upper), tolerance = 1e-12,
                     info = info)
      }
    }
  }
})
