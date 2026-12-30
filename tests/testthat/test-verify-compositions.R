# Verification of the option values that are pure combinators of other,
# separately verified option values: each test asserts the exact identity
# (expect_identical: bitwise) of every row to the row of the component it
# selects.
#   pi_df = "capped"       = the "containment" row when df_C < df_F, else the
#                            "francq-satterthwaite" row (same centre and variance);
#   pi_df = "ratio-guard"  = the "capped" row when df_F / df_C >= pi_df_ratio,
#                            else the "francq-satterthwaite" row;
#   reroute = TRUE         = the method = "gpq", gpq_two_sided = "content" row
#                            (same seed and M) on the two-sided rows with
#                            R > ti_reroute_R and df_T_hat >= ti_reroute_dfT,
#                            else the reroute = FALSE (auto MLS) row;
#   slope_pi_method = "hybrid" = the "fv-anova" row on a singular fit, else
#                            the "reml" row.
# The components are verified in test-oracle-francq-*.R (francq-satterthwaite),
# test-verify-df-rules.R (containment), test-gpq-two-sided.R and
# test-oracle-lli2005.R (GPQ content, random intercept), test-hk.R,
# test-ti-montes.R and test-oracle-francq-s51.R (the auto MLS routes),
# test-slope-pi-method.R (fv-anova) and test-verify-slope-pi.R (reml).

rows_of <- function(x) list(estimate = x$estimate, lower = x$lower, upper = x$upper,
                            df = ind_dg(x)$df)
pi_arm <- function(m, arm, ...) ind_quiet(pi_lmm(m, sides = c("two.sided", "lower", "upper"),
  control = lmm_interval_control(pi_df = arm, ...)))
## balanced one-way fits whose df_F / df_C is 1.16 (seed 7), 1.68 (seed 8), 2.76 (seed 1)
ver_ratio_fit <- function(seed) {
  set.seed(seed); A <- 6; n <- 4
  d <- data.frame(g = factor(rep(1:A, each = n)))
  d$y <- 10 + stats::rnorm(A, 0, stats::runif(1, 0.2, 2))[d$g] + stats::rnorm(A * n)
  ind_fit(y ~ 1 + (1 | g), d)
}

test_that("pi_df = 'capped' and 'ratio-guard' (every tested pi_df_ratio and values outside 1.25-1.5) are exact selections of their components", {
  ratios <- c(1.1, 1.25, 1.375, 1.5, 2, 3)
  for (seed in c(7, 8, 1)) {
    if (seed != 7) skip_on_cran()   # CRAN runs the first fit
    m <- ver_ratio_fit(seed)
    expect_false(lme4::isSingular(m))
    fq <- pi_arm(m, "francq-satterthwaite"); co <- pi_arm(m, "containment")
    df_F <- ind_dg(fq)$df[1]; df_C <- ind_dg(co)$df[1]
    expect_gt(df_F, df_C)                            # the cap binds on these fits
    cp <- pi_arm(m, "capped")
    expect_identical(rows_of(cp), rows_of(co), info = seed)
    for (r in ratios) {
      rg <- pi_arm(m, "ratio-guard", pi_df_ratio = r)
      want <- if (df_F / df_C >= r) cp else fq
      expect_identical(rows_of(rg), rows_of(want), info = paste(seed, r))
    }
  }
  ## the selections that occur: every ratio fires on some fit and not on another
  fired <- vapply(c(7, 8, 1), function(s) {
    m <- ver_ratio_fit(s)
    ind_dg(pi_arm(m, "francq-satterthwaite"))$df[1] / ind_dg(pi_arm(m, "containment"))$df[1]
  }, numeric(1))
  for (r in ratios[ratios != 1.1 & ratios != 3]) expect_true(any(fired >= r) && any(fired < r))
})

test_that("pi_df = 'capped' / 'ratio-guard' with df_F <= df_C (singular fit: the Francq df falls back to containment) equal the Francq row", {
  set.seed(4); d <- data.frame(g = factor(rep(1:5, each = 4)), y = stats::rnorm(20))
  m <- ind_fit(y ~ 1 + (1 | g), d)
  skip_if_not(isTRUE(lme4::isSingular(m)))
  fq <- pi_arm(m, "francq-satterthwaite")
  for (arm in c("capped", "ratio-guard")) expect_identical(rows_of(pi_arm(m, arm)), rows_of(fq))
})

## reroute = TRUE on four fixed-slope fits with df_T_hat 10.8 (K = 8), 16.6
## (K = 10), 20.3 (K = 16) and 41.3 (sleepstudy), so each tested ti_reroute_dfT (15, 20, 30)
## fires on some fit and not on another; plus 0 and Inf, and ti_reroute_R 0.1,
## the default 0.25 and Inf. Evaluation points 0 and 30 (R below / above 0.1).
test_that("reroute = TRUE (ti_reroute_dfT 15, 20, 30, 0, Inf; several ti_reroute_R) is an exact selection of the GPQ content row and the auto MLS row", {
  skip_on_cran()   # 60 calls with a GPQ route; the one-way fit below runs on CRAN
  fs <- function(K) {
    set.seed(1); d <- expand.grid(time = c(0, 3, 6, 9, 12), lot = factor(seq_len(K)))
    d$y <- 100 - 0.4 * d$time + stats::rnorm(K, 0, 1.5)[d$lot] + stats::rnorm(nrow(d), 0, 0.8)
    d
  }
  fits <- list(K8 = list(ind_fit(y ~ time + (1 | lot), fs(8)), "time"),
               K10 = list(ind_fit(y ~ time + (1 | lot), fs(10)), "time"),
               K16 = list(ind_fit(y ~ time + (1 | lot), fs(16)), "time"),
               ss = list(ind_fit(Reaction ~ Days + (1 | Subject), lme4::sleepstudy), "Days"))
  sides <- c("two.sided", "lower", "upper"); seed <- 7; M <- 2000
  fired_dfT <- list()
  for (k in names(fits)) {
    m <- fits[[k]][[1]]; nd <- stats::setNames(data.frame(c(0, 30)), fits[[k]][[2]])
    base <- ind_quiet(ti_lmm(m, nd, sides = sides))
    gq <- ind_quiet(ti_lmm(m, nd, sides = "two.sided", method = "gpq",
      control = lmm_interval_control(seed = seed, M = M, gpq_two_sided = "content")))
    R <- ind_dg(base)$ti_R; dfT <- ind_dg(base)$ti_df_T[1]
    for (rd in c(15, 20, 30, 0, Inf)) for (rr in c(0.1, 0.25, Inf)) {
      x <- ind_quiet(ti_lmm(m, nd, sides = sides, control = lmm_interval_control(
        seed = seed, M = M, reroute = TRUE, ti_reroute_dfT = rd, ti_reroute_R = rr)))
      sel <- base$sides == "two.sided" & R > rr & dfT >= rd
      info <- paste(k, rd, rr)
      expect_identical(ind_dg(x)$rerouted, ifelse(base$sides == "two.sided", sel, NA), info = info)
      ## non-selected rows: the auto MLS rows, bit for bit
      for (v in c("estimate", "lower", "upper"))
        expect_identical(x[[v]][!sel], base[[v]][!sel], info = info)
      ## selected rows: the explicit GPQ content rows (two-sided rows of t0 = 0, 30)
      if (any(sel)) {
        j <- match(nd[[1]][rep(1:2, 3)][sel], nd[[1]])
        for (v in c("estimate", "lower", "upper"))
          expect_identical(x[[v]][sel], gq[[v]][j], info = info)
      }
      fired_dfT[[paste(k, rd)]] <- dfT >= rd
    }
  }
  ## each tested threshold both fires and does not fire across the fits
  for (rd in c(15, 20, 30))
    expect_setequal(unlist(fired_dfT[paste(names(fits), rd)]), c(TRUE, FALSE))
})

## the same on intercept-only one-way fits, whose auto route is anova-mls
## (Hoffman-Kringle): hk_assay (df_T_hat 12.2, R 0.097) and a 12-group fit
## (df_T_hat 32.1, R 0.038)
test_that("reroute = TRUE on one-way fits (auto anova-mls) is an exact selection of the GPQ content row and the auto row", {
  set.seed(2); d12 <- data.frame(g = factor(rep(1:12, each = 3)))
  d12$y <- 10 + stats::rnorm(12, 0, 0.5)[d12$g] + stats::rnorm(36)
  fits <- list(hk = ind_fit(conc ~ 1 + (1 | run), hk_assay), g12 = ind_fit(y ~ 1 + (1 | g), d12))
  sides <- c("two.sided", "lower", "upper"); seed <- 7; M <- 2000
  for (k in names(fits)) {
    if (k != "hk") skip_on_cran()   # CRAN runs the first fit
    m <- fits[[k]]
    base <- ind_quiet(ti_lmm(m, sides = sides))
    expect_identical(base$method, rep("anova-mls", 3))
    gq <- ind_quiet(ti_lmm(m, method = "gpq",
      control = lmm_interval_control(seed = seed, M = M, gpq_two_sided = "content")))
    R <- ind_dg(base)$ti_R[1]; dfT <- ind_dg(base)$ti_df_T[1]
    for (rd in c(15, 20, 30, 0, Inf)) for (rr in c(0.03, 0.25, Inf)) {
      x <- ind_quiet(ti_lmm(m, sides = sides, control = lmm_interval_control(
        seed = seed, M = M, reroute = TRUE, ti_reroute_dfT = rd, ti_reroute_R = rr)))
      sel <- R > rr && dfT >= rd
      info <- paste(k, rd, rr)
      expect_identical(ind_dg(x)$rerouted, c(sel, NA, NA), info = info)
      want <- if (sel) c(gq$estimate, gq$lower, gq$upper) else
        c(base$estimate[1], base$lower[1], base$upper[1])
      expect_identical(c(x$estimate[1], x$lower[1], x$upper[1]), want, info = info)
      for (v in c("estimate", "lower", "upper"))
        expect_identical(x[[v]][2:3], base[[v]][2:3], info = info)
    }
  }
})

test_that("slope_pi_method = 'hybrid' equals 'fv-anova' on a singular fit and 'reml' on a non-singular one, bit for bit", {
  sides <- c("two.sided", "lower", "upper")
  hyb <- function(m, arm, nd) ind_quiet(pi_lmm(m, newdata = nd, sides = sides,
    control = lmm_interval_control(slope_pi_method = arm)))
  ## singular -> fv-anova
  set.seed(1); K <- 6
  d <- expand.grid(time = c(0, 3, 6, 9, 12), lot = factor(1:K))
  d$y <- 100 - 0.5 * d$time + stats::rnorm(K, 0, 1)[d$lot] + stats::rnorm(nrow(d), 0, 0.5)
  ms <- ind_fit(y ~ time + (1 + time | lot), d)
  expect_true(lme4::isSingular(ms))
  nd <- data.frame(time = c(0, 6, 24))
  expect_identical(rows_of(hyb(ms, "hybrid", nd)), rows_of(hyb(ms, "fv-anova", nd)))
  skip_on_cran()   # the numerical-Hessian intervals
  ## non-singular (sleepstudy) -> reml
  m <- ind_fit(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy)
  nd <- data.frame(Days = c(0, 4.5, 15))
  expect_identical(rows_of(hyb(m, "hybrid", nd)), rows_of(hyb(m, "reml", nd)))
})
