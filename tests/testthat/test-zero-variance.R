# Zero-variance checks of the interval engines: one scale-relative test,
# .zero_variance(W, y) = !is.finite(W) | sqrt(W) <= 1e3 * eps * max|y|, at every
# site (.pi_fv_anova, .ngm_fv_anova, .fv_df_lots, the random-intercept
# new-group-mean rows of .ngm_ri and .ngm_ri_arm). An exact `W <= 0` depended on
# the platform's round-off: data on a common line gave W = 0 on macOS and
# W ~ 1e-30 on the Linux CI runners, a zero-width interval instead of the
# documented error (and, on the hybrid route, no fallback). Every assertion
# here holds whatever the round-off: exact data, the same data one ulp off,
# rescaled data, and a genuine tiny variance.

## lots on one common line (no between-lot and no residual variation), one
## value moved by one ulp, and a genuine relative SD of 1e-8
line_data <- function(pert = c("none", "ulp", "sd1e-8")) {
  pert <- match.arg(pert)
  d <- data.frame(batch = factor(rep(1:3, each = 3)), time = rep(c(0, 1, 2), 3))
  d$y <- 1 + 2 * d$time
  if (pert == "ulp") d$y[5] <- d$y[5] * (1 + 1e-15)
  if (pert == "sd1e-8") { set.seed(1); d$y <- d$y * (1 + 1e-8 * stats::rnorm(nrow(d))) }
  d
}
## unequal leverages at t0 (lot 3 has a fourth time point), so .fv_df_lots
## reaches its zero-variance branch instead of the equal-leverage K - 1
line_data_unbal <- function(pert = c("none", "ulp", "sd1e-8")) {
  pert <- match.arg(pert)
  d <- data.frame(batch = factor(c(rep(1:3, each = 3), 3)), time = c(rep(c(0, 1, 2), 3), 3))
  d$y <- 1 + 2 * d$time
  if (pert == "ulp") d$y[5] <- d$y[5] * (1 + 1e-15)
  if (pert == "sd1e-8") { set.seed(1); d$y <- d$y * (1 + 1e-8 * stats::rnorm(nrow(d))) }
  d
}
yts_of <- function(d) list(y = d$y, time = d$time, batch = d$batch)

test_that("collinear and one-ulp data: the fv-anova PI and NGM engines give reintervals_error_numerical", {
  for (pert in c("none", "ulp")) {
    d <- line_data(pert)
    expect_error(.pi_fv_anova(d$y, d$time, d$batch, t0s = 1),
                 "same fitted value at time 1 and the data show no residual", class = "reintervals_error_numerical")
    expect_error(.ngm_fv_anova(d$y, d$time, d$batch, t0s = 1),
                 "the between-lot variance is zero there", class = "reintervals_error_numerical")
    u <- line_data_unbal(pert)
    L <- .lotline(u$y, u$time, u$batch, 1, what = "prediction")
    expect_gt(max(abs(L$a - L$abar)), 1e-12 * L$abar)      # the leverage shortcut does not apply
    expect_identical(.fv_df_lots(L), L$K - 1)               # every v_k is zero: K - 1
  }
})

test_that("collinear and one-ulp data through the verbs: fv-anova errors, hybrid falls back to 'reml'", {
  skip_if_not_installed("lme4")
  ## a real random-slope fit whose per-lot data are replaced (.model_yts) by
  ## the collinear set, so the whole route runs: dispatch, fv-anova engine,
  ## the zero-variance check, and the hybrid fallback
  lc <- lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE)
  dn <- vfun_sim(B = 10, times = c(0, 3, 6, 9, 12, 18, 24), s2_0 = 2.0,
                 s2_1 = 1e-6, s01 = 0, s2e = 0.7, seed = 1)
  fm <- suppressWarnings(suppressMessages(
    lme4::lmer(y ~ time + (1 | batch) + (0 + time | batch), dn, control = lc)))
  nd <- data.frame(time = 1)
  for (pert in c("none", "ulp")) {
    yts <- yts_of(line_data(pert))
    local({
      local_mocked_bindings(.model_yts = function(model, time_name) yts)
      expect_error(suppressWarnings(new_group_mean_lmm(fm, nd)), class = "reintervals_error_numerical")
      expect_error(suppressWarnings(pi_lmm(fm, nd, control = lmm_interval_control(slope_pi_method = "fv-anova"))),
                   class = "reintervals_error_numerical")
      w <- NULL
      hy <- withCallingHandlers(
        suppressMessages(pi_lmm(fm, nd, control = lmm_interval_control(slope_pi_method = "hybrid"))),
        reintervals_warning_hybrid_fallback = function(cnd) { w <<- cnd; invokeRestart("muffleWarning") },
        warning = function(cnd) invokeRestart("muffleWarning"))
      expect_identical(w$reason, "per-lot ANOVA interval not computable: the prediction variance is zero", info = pert)
      expect_identical(hy$method, "reml", info = pert)
    })
  }
})

test_that("random intercept, identical run means (exact and one ulp off): the new-group-mean rows give reintervals_error_numerical", {
  skip_if_not_installed("lme4")
  dd <- sqrt(0.001253)
  y <- as.vector(sapply(rep(0.981, 6), function(m) m + c(-dd, 0, dd)))
  for (pert in c("none", "ulp")) {
    yy <- y; if (pert == "ulp") yy[4] <- yy[4] * (1 + 1e-15)
    fr <- suppressWarnings(suppressMessages(
      lme4::lmer(y ~ 1 + (1 | run), data.frame(y = yy, run = factor(rep(1:6, each = 3))))))
    ## the default route (.ngm_ri) and a non-default arm (.ngm_ri_arm)
    expect_error(suppressWarnings(new_group_mean_lmm(fr)),
                 "estimated variance of a new group mean is zero", class = "reintervals_error_numerical")
    expect_error(suppressWarnings(new_group_mean_lmm(fr, control = lmm_interval_control(ngm_method = "classical"))),
                 "estimated variance of a new group mean is zero", class = "reintervals_error_numerical")
  }
})

test_that(".zero_variance is equivariant under y -> c y, and a genuine relative SD of 1e-8 is not caught", {
  for (c in c(1e-6, 1, 1e6)) {
    for (pert in c("none", "ulp", "sd1e-8")) {
      d <- line_data(pert); y <- c * d$y
      L <- .lotline(y, d$time, d$batch, 1, what = "prediction")
      W <- L$S2L * (1 + 1 / L$K) + L$S2E
      expect_identical(.zero_variance(W, y), pert != "sd1e-8", info = paste(pert, c))
      ## the engines follow the helper's decision
      if (pert == "sd1e-8") {
        p <- .pi_fv_anova(y, d$time, d$batch, t0s = 1)
        g <- .ngm_fv_anova(y, d$time, d$batch, t0s = 1)
        expect_true(p$W > 0 && p$upper > p$lower, info = c)
        expect_true(g$upper > g$lower, info = c)
        u <- line_data_unbal(pert); Lu <- .lotline(c * u$y, u$time, u$batch, 1, what = "prediction")
        expect_lt(.fv_df_lots(Lu), Lu$K - 1)                 # computed, not the zero branch
      } else {
        expect_error(.pi_fv_anova(y, d$time, d$batch, t0s = 1), class = "reintervals_error_numerical")
        expect_error(.ngm_fv_anova(y, d$time, d$batch, t0s = 1), class = "reintervals_error_numerical")
      }
    }
  }
  ## the threshold itself: relative to max |y|, not absolute
  expect_true(.zero_variance(0, 1))
  expect_true(.zero_variance(-1e-40, 1))
  expect_true(.zero_variance(NA_real_, 1))
  expect_true(.zero_variance(Inf, 1))
  expect_true(.zero_variance((1e2 * .Machine$double.eps)^2, 1))
  expect_false(.zero_variance((1e4 * .Machine$double.eps)^2, 1))
  expect_identical(.zero_variance((1e2 * .Machine$double.eps * 1e6)^2, 1e6), TRUE)
  expect_identical(.zero_variance((1e4 * .Machine$double.eps * 1e-6)^2, 1e-6), FALSE)
  expect_identical(.zero_variance(c(0, 1), c(1, 2)), c(TRUE, FALSE))
})
