# fit_52() / build_52_data() are provided by helper-fixtures.R.

# oracle: francq2019-s52-intervals-lmm (fixtures/oracles.csv)
test_that("intervals_lmm reproduces Section 5.2 CI and PI from a real fit", {
  skip_if_not_installed("lme4")
  out <- intervals_lmm(fit_52())
  ci <- out[out$type == "CI", ]
  pi <- out[out$type == "PI", ]
  expect_pin(c(ci$lower, ci$upper), c(0.946, 1.016), tight = 2e-3, halfwidth = rep(half_width(ci), 2))
  expect_pin(c(pi$lower, pi$upper), c(0.881, 1.081), tight = 2e-3, halfwidth = rep(half_width(pi), 2))
})

test_that("intervals_lmm preserves the data.frame columns and attributes (GxP contract)", {
  skip_if_not_installed("lme4")
  out <- intervals_lmm(fit_52())
  expect_s3_class(out, "data.frame")
  expect_true(all(c("type", "estimate", "lower", "upper", "df", "level") %in%
                    names(out)))
  expect_setequal(out$type, c("CI", "PI"))
  # the GxP-read attributes
  expect_false(is.null(attr(out, "components")))
  expect_named(attr(out, "components"), c("run", "Residual"))
  expect_false(attr(out, "pi_df_fallback"))
  expect_false(attr(out, "singular"))
  # df_PI on the PI row comes from the Hessian (12.486)
  expect_pin(out$df[out$type == "PI"], 12.486, tight = 1e-3)
})

test_that("which = 'CI' sets no PI attributes, but reports singular", {
  skip_if_not_installed("lme4")
  out <- intervals_lmm(fit_52(), which = "CI")
  expect_setequal(out$type, "CI")
  expect_null(attr(out, "components"))
  expect_null(attr(out, "pi_df_fallback"))
  expect_identical(attr(out, "singular"), lme4::isSingular(fit_52()))  # set without theta
})

test_that("intervals_lmm handles multiple newdata rows and keeps predictor columns", {
  skip_if_not_installed("lme4")
  fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
  out <- intervals_lmm(fm, newdata = data.frame(Days = c(0, 9)))
  expect_equal(nrow(out), 4L)                # 2 rows x (CI + PI)
  expect_true("Days" %in% names(out))
  expect_equal(sum(out$type == "PI"), 2L)
})

test_that("intervals_lmm rejects random-slope models", {
  skip_if_not_installed("lme4")
  fm <- suppressWarnings(
    lme4::lmer(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy)
  )
  expect_error(intervals_lmm(fm), "random-intercept")
})

oq_pin_check("test-intervals-lmm.R")
