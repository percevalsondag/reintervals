# Designs that ti_lmm() refuses after the provenance audit (register:
# data-raw/validation/provenance_map.csv). Before 1.0.0's provenance fixes a
# random-intercept model with nested or crossed grouping factors and a numeric
# time covariate reached the one-factor fixed-slope routing and stopped with an
# unclassed base-R error; it is now refused up front with
# reintervals_error_design (.multi_factor_fixed_slope(), R/design-detect.R).

mffs_fits <- function() {
  set.seed(108)
  d <- data.frame(a = factor(rep(1:5, each = 6)), b = factor(rep(1:15, each = 2)),
                  t = rep(c(0, 3), 15))
  d$y <- 10 + .1 * d$t + stats::rnorm(5)[d$a] + stats::rnorm(15, 0, .7)[d$b] +
    stats::rnorm(30, 0, .5)
  set.seed(113)
  e <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:3)); e$t <- rep(c(0, 3), 12)
  e$y <- 10 + .1 * e$t + stats::rnorm(4)[e$a] + stats::rnorm(3)[e$b] + stats::rnorm(24, 0, .5)
  list(nested = suppressMessages(lme4::lmer(y ~ t + (1 | a / b), data = d)),
       crossed = suppressMessages(lme4::lmer(y ~ t + (1 | a) + (1 | b) + (1 | a:b), data = e)),
       crossed_noint = suppressMessages(lme4::lmer(y ~ t + (1 | a) + (1 | b), data = e)))
}

test_that("ti_lmm refuses nested and crossed random intercepts with a fixed slope (reintervals_error_design, every method and target, pointer to the validation summary)", {
  fits <- mffs_fits()
  words <- c(nested = "random intercept, nested, with a fixed slope in `t`",
             crossed = "random intercept, crossed with interaction, with a fixed slope in `t`",
             crossed_noint = "random intercept, crossed without interaction, with a fixed slope in `t`")
  for (nm in names(fits)) for (m in c("auto", "ems-mls", "anova-mls", "gpq"))
    for (ov in c("observation", "group_mean")) for (s in c("two.sided", "upper")) {
      err <- tryCatch(ti_lmm(fits[[nm]], newdata = data.frame(t = 3), method = m, over = ov,
                             sides = s),
                      error = function(e) e)
      expect_s3_class(err, "reintervals_error_design")
      msg <- conditionMessage(err)
      expect_match(msg, "Tolerance intervals are not available for this design", fixed = TRUE)
      expect_match(msg, words[[nm]], fixed = TRUE)
      expect_match(msg, "vignette(\"validation-summary\")", fixed = TRUE)
      expect_match(msg, if (nm == "crossed_noint") "Confidence and prediction intervals are available"
                        else "Confidence, prediction and new-group-mean intervals are available",
                   fixed = TRUE)
    }
  ## one grouping factor with a fixed slope is not refused
  set.seed(104)
  d <- data.frame(g = factor(rep(1:6, each = 4)), t = rep(c(0, 3, 6, 9), 6))
  d$y <- 100 - .3 * d$t + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  f1 <- suppressMessages(lme4::lmer(y ~ t + (1 | g), data = d))
  expect_s3_class(suppressWarnings(ti_lmm(f1, newdata = data.frame(t = 6))), "data.frame")
})

test_that("CI, PI and the new-group-mean interval still compute on nested and crossed fixed-slope designs, with unchanged values (pins) and one reintervals_warning_unvalidated per call", {
  fits <- mffs_fits()
  nd <- data.frame(t = 3)
  ## the design as the warning names it (.design_class_of(), R/design-detect.R)
  words <- c(nested = "random intercept, nested; fixed time slope in `t`; balanced",
             crossed = "random intercept, crossed with interaction; fixed time slope in `t`; balanced")
  ## every warning of the call is collected: exactly one, the class-c design warning
  q <- function(x) {
    ws <- list()
    val <- withCallingHandlers(x, warning = function(w) {
      ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning") })
    expect_length(ws, 1L)
    expect_s3_class(ws[[1L]], "reintervals_warning_unvalidated")
    msg <- conditionMessage(ws[[1L]])
    expect_match(msg, sprintf("This design (%s) is not validated: no validation-study cell covers it.",
                              words[[nm]]), fixed = TRUE)
    expect_match(msg, "vignette(\"validation-summary\")", fixed = TRUE)
    val
  }
  ## pins recorded before the refusal was added (a34df9d), seeds above
  ## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
  ## under change control: data-raw/validation/out/pin_regeneration.csv
  pins <- list(
    nested = list(ci = c(10.40045076, 9.84593076, 10.95497077),
                  pi = c(10.40045076, 8.39608942, 12.40481211),
                  ngm = c(10.40045076, 8.570505683, 12.23039499)),
    crossed = list(ci = c(9.61494211, 6.679845724, 12.55003849),
                   pi = c(9.61494211, 2.902986969, 16.32689724),
                   ngm = c(9.61494211, 5.439093625, 13.79079059)))
  for (nm in names(pins)) {
    f <- fits[[nm]]
    got <- list(ci = q(ci_lmm(f, newdata = nd)), pi = q(pi_lmm(f, newdata = nd)),
                ngm = q(new_group_mean_lmm(f, newdata = nd)))
    for (v in names(got))
      expect_pin(unname(unlist(got[[v]][1, c("estimate", "lower", "upper")])), pins[[nm]][[v]], tight = 1e-7, info = paste(nm, v), halfwidth = c(NA, rep(half_width(got[[v]][1, ]), 2)))
  }
})

test_that("the nested and crossed fixed-slope design rows are class c in the evidence", {
  cl <- .validation_evidence$classes
  r <- cl[cl$option == "design (ci_lmm, pi_lmm, new_group_mean_lmm)", ]
  expect_setequal(r$value, c("random intercept, nested, with a fixed slope",
                             "random intercept, crossed with interaction, with a fixed slope"))
  expect_true(all(r$class == "c"))
  expect_identical(.mffs_design_label("nested"), "random intercept, nested, with a fixed slope")
  expect_identical(.mffs_design_label("oneway"), NA_character_)
  ## crossed without interaction with a fixed slope keeps its off-catalog CI / PI warning
  f <- mffs_fits()$crossed_noint
  expect_warning(ci_lmm(f, newdata = data.frame(t = 3)),
                 "random intercept, crossed without interaction", class = "reintervals_warning_unvalidated")
  ## ... and its new-group-mean interval errors, as without a slope
  expect_error(new_group_mean_lmm(f, newdata = data.frame(t = 3)), class = "reintervals_error_design")
  ## a one-factor fixed-slope fit does not get the design warning
  set.seed(104)
  d <- data.frame(g = factor(rep(1:6, each = 4)), t = rep(c(0, 3, 6, 9), 6))
  d$y <- 100 - .3 * d$t + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  f1 <- suppressMessages(lme4::lmer(y ~ t + (1 | g), data = d))
  ws <- character(0)
  withCallingHandlers(ci_lmm(f1, newdata = data.frame(t = 6)),
                      warning = function(w) { ws <<- c(ws, class(w)[1]); invokeRestart("muffleWarning") })
  expect_false("reintervals_warning_unvalidated" %in% ws)
})

oq_pin_check("test-provenance-known-defects.R")
