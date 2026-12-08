# The documented limitations of the GPQ tolerance limits, from the validation
# evidence (.validation_evidence; steps 13 and 13b): one
# reintervals_warning_limitation per call and flag, with the per-row
# diagnostics field limitation_flag, only for the side, target and confidence
# group (below 0.95 / 0.95 and above) where the evidence has a failing region.
#   random slope (step 13): "gpq_one_sided_lowconf" (one-sided, confidence
#     below 0.95, either target), "gpq_one_sided_group_mean" (one-sided, 0.95 or
#     above, over = "group_mean"), "gpq_one_sided_observation" (upper one-sided,
#     0.95 or above, observation target; new in 1.0.0)
#   random intercept, method = "gpq" (step 13b): "gpq_ri_group_mean" (every
#     side), "gpq_ri_observation" (two-sided, gpq_two_sided = "approx")
# 1.0.0 (old -> new): the message quotes the evidence regions and their worst
# coverage (old: the fixed step-13 text "covered 0.879 to 0.90 ..."); the
# random-intercept route has no unvalidated warning (old: one per call) and its
# one-sided observation-target rows carry no flag (13b: every unit passes; old:
# the random-slope flags applied).

lmer_q <- function(f, d, ...) suppressWarnings(suppressMessages(lme4::lmer(f, data = d, ...)))
dg <- function(x) attr(x, "diagnostics")
ctl <- lmm_interval_control(seed = 1)          # the validated M = 20000
ev_w <- .validation_evidence$warn

## every warning of a call (muffled), with its value
collect <- function(expr) {
  ws <- list()
  v <- withCallingHandlers(expr, warning = function(w) {
    ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning")
  })
  list(value = v, limitation = Filter(function(w) inherits(w, "reintervals_warning_limitation"), ws),
       unvalidated = Filter(function(w) inherits(w, "reintervals_warning_unvalidated"), ws))
}
## the evidence regions a warning must quote
regions_of <- function(id, side, lg, target)
  ev_w$region[ev_w$id == id & ev_w$side == side & ev_w$level_group == lg & ev_w$target == target]

rs_fit <- function() lmer_q(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
nd <- data.frame(Days = c(0, 5))

test_that("random slope, one-sided, confidence below 0.95: one warning per call, both targets, evidence regions", {
  skip_if_not_installed("lme4")
  fm <- rs_fit()
  for (ov in c("observation", "group_mean")) for (sd in c("lower", "upper")) {
    r <- collect(ti_lmm(fm, nd, over = ov, sides = sd, level = 0.90, control = ctl))
    info <- paste(ov, sd)
    expect_length(r$limitation, 1L)
    w <- r$limitation[[1]]
    expect_identical(w$limitation, "gpq_one_sided_lowconf", info = info)
    reg <- regions_of("gpq_rs:one_sided", sd, "lt95", ov)
    expect_gt(length(reg), 0L)
    for (x in reg) expect_match(conditionMessage(w), x, fixed = TRUE, info = info)
    expect_match(conditionMessage(w), "step 13", fixed = TRUE, info = info)   # old: fixed text msg_low
    expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_lowconf", 2), info = info)
    expect_length(r$unvalidated, 0L)
  }
})

test_that("random slope, one-sided batch mean at 0.95 or above: one warning per call", {
  skip_if_not_installed("lme4")
  fm <- rs_fit()
  for (lv in c(0.95, 0.99)) for (sd in c("lower", "upper")) {
    r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = sd, level = lv, control = ctl))
    info <- paste(lv, sd)
    expect_length(r$limitation, 1L)
    w <- r$limitation[[1]]
    expect_identical(w$limitation, "gpq_one_sided_group_mean", info = info)
    for (x in regions_of("gpq_rs:one_sided", sd, "ge95", "group_mean"))   # old: fixed text msg_gm
      expect_match(conditionMessage(w), x, fixed = TRUE, info = info)
    expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_group_mean", 2), info = info)
  }
  ## alpha = 0.05 is the same 0.95
  r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = "lower", alpha = 0.05, control = ctl))
  expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_group_mean", 2))
})

test_that("random slope: two-sided rows and the lower observation limit at 0.95 do not warn; the upper one does", {
  skip_if_not_installed("lme4")
  fm <- rs_fit()
  for (ov in c("observation", "group_mean")) for (lv in c(0.90, 0.95)) {
    r <- collect(ti_lmm(fm, nd, over = ov, sides = "two.sided", level = lv, control = ctl))
    expect_length(r$limitation, 0L)
    expect_identical(dg(r$value)$limitation_flag, rep(NA_character_, 2), info = paste(ov, lv))
  }
  for (lv in c(0.95, 0.99)) {
    r <- collect(ti_lmm(fm, nd, over = "observation", sides = "lower", level = lv, control = ctl))
    expect_length(r$limitation, 0L)
    expect_identical(dg(r$value)$limitation_flag, rep(NA_character_, 2), info = lv)
    ## 1.0.0: the upper limit is flagged (step 13: its units fail at P 0.90, 0.95;
    ## old: no flag)
    u <- collect(ti_lmm(fm, nd, over = "observation", sides = "upper", level = lv, control = ctl))
    expect_length(u$limitation, 1L)
    expect_identical(u$limitation[[1]]$limitation, "gpq_one_sided_observation")
    expect_identical(dg(u$value)$limitation_flag, rep("gpq_one_sided_observation", 2), info = lv)
  }
  ## the closed-form routes carry no flag
  fi <- lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  r <- collect(ti_lmm(fi, nd, sides = "lower", level = 0.90))
  expect_length(r$limitation, 0L)
  expect_null(dg(r$value)$limitation_flag)
})

test_that("vectorised call: the flag is per row and each flag warns once", {
  skip_if_not_installed("lme4")
  fm <- rs_fit()
  r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = c("two.sided", "lower"),
                      level = c(0.90, 0.95), control = ctl))
  v <- r$value
  ## rows: t0 fastest, then sides, then level
  expect_identical(v$sides, rep(rep(c("two.sided", "lower"), each = 2), 2))
  expect_identical(dg(v)$limitation_flag,
                   c(NA, NA, "gpq_one_sided_lowconf", "gpq_one_sided_lowconf",
                     NA, NA, "gpq_one_sided_group_mean", "gpq_one_sided_group_mean"))
  expect_identical(vapply(r$limitation, `[[`, "", "limitation"),
                   c("gpq_one_sided_lowconf", "gpq_one_sided_group_mean"))
  ## the observation target: the low-confidence rows, and the upper rows at 0.95
  ## (1.0.0: old flags c(lowconf, lowconf, NA x 6), one warning)
  o <- collect(ti_lmm(fm, nd, sides = c("upper", "two.sided"), level = c(0.90, 0.95), control = ctl))
  expect_identical(dg(o$value)$limitation_flag,
                   c("gpq_one_sided_lowconf", "gpq_one_sided_lowconf", NA, NA,
                     "gpq_one_sided_observation", "gpq_one_sided_observation", NA, NA))
  expect_length(o$limitation, 2L)
})

test_that("random-intercept GPQ route: validated with limitations, flags from step 13b", {
  skip_if_not_installed("lme4")
  fi <- lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  ## one-sided observation target: 13b passes every unit -> no flag, no warning
  r <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", sides = "lower",
                      level = 0.90, control = ctl))
  expect_length(r$limitation, 0L)
  expect_length(r$unvalidated, 0L)                  # 1.0.0: old 1 -> 0
  expect_identical(dg(r$value)$limitation_flag, NA_character_)
  ## group-mean target: its own limitation
  g <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", over = "group_mean",
                      sides = "upper", control = ctl))
  expect_identical(dg(g$value)$limitation_flag, "gpq_ri_group_mean")   # old "gpq_one_sided_group_mean"
  expect_length(g$limitation, 1L)
  expect_identical(g$limitation[[1]]$limitation, "gpq_ri_group_mean")
  expect_match(conditionMessage(g$limitation[[1]]), "n = 2 per group", fixed = TRUE)
  ## two-sided observation target, "approx": flagged; "content": validated
  t <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", control = ctl))
  expect_length(t$unvalidated, 0L)                                    # old 1 (method = "gpq")
  expect_identical(dg(t$value)$limitation_flag, "gpq_ri_observation") # old NA
  expect_length(t$limitation, 1L)                                     # old 0
  tc <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq",
                       control = lmm_interval_control(seed = 1, gpq_two_sided = "content")))
  expect_length(tc$limitation, 0L); expect_length(tc$unvalidated, 0L)
  expect_identical(dg(tc$value)$limitation_flag, NA_character_)
})

test_that("ti_gpq_raw(): the random-slope rule, c_resid = 0 being the batch-mean target", {
  d <- lme4::sleepstudy
  raw <- function(...) collect(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5, control = ctl, ...))
  expect_identical(dg(raw(sides = "lower", level = 0.90)$value)$limitation_flag, "gpq_one_sided_lowconf")
  expect_identical(dg(raw(sides = "upper", c_resid = 0)$value)$limitation_flag, "gpq_one_sided_group_mean")
  r <- raw(sides = "lower")
  expect_identical(dg(r$value)$limitation_flag, NA_character_)
  expect_length(r$limitation, 0L)
  expect_length(raw(level = 0.90)$limitation, 0L)                    # two-sided
  expect_length(raw(sides = "upper", c_resid = 0)$limitation, 1L)
})

test_that(".gpq_limitation_flag(): the rule", {
  f <- .gpq_limitation_flag(conf = c(0.9, 0.95, 1 - 0.05, 0.99, 0.9, 0.95, 0.95),
                            sides = c("lower", "lower", "upper", "upper", "two.sided",
                                      "two.sided", "upper"),
                            c_resid = c(1, 1, 0, 0, 0, 0, 1))
  expect_identical(f, c("gpq_one_sided_lowconf", NA, "gpq_one_sided_group_mean",
                        "gpq_one_sided_group_mean", NA, NA,
                        "gpq_one_sided_observation"))   # new flag in 1.0.0 (last case added)
  g <- .gpq_limitation_flag(conf = c(0.95, 0.95, 0.9, 0.95), sides = c("two.sided", "lower",
                            "upper", "two.sided"), c_resid = c(1, 1, 0, 1), route = "ri",
                            two_sided = c("approx", "approx", "approx", "content"))
  expect_identical(g, c("gpq_ri_observation", NA, "gpq_ri_group_mean", NA))
})

test_that("M: below 20000 signals reintervals_warning_unvalidated; 20000 and above do not", {
  ## rc2: the rc1 rule warned on any M other than 20000
  d <- lme4::sleepstudy
  unv <- function(M) length(collect(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5,
                                               control = lmm_interval_control(seed = 1, M = M)))$unvalidated)
  expect_identical(unv(2000), 1L)
  expect_identical(unv(19999), 1L)
  expect_identical(unv(20000), 0L)
  expect_identical(unv(40000), 0L)
})
