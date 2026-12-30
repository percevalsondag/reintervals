# The documented limitations of the GPQ tolerance limits, from the validation
# evidence (.validation_evidence; steps 13 and 13b): the flagged rows are
# class b in validation_class, with one note per call and flag
# (attr(, "validation_notes")) and the per-row diagnostics field
# limitation_flag, only for the side, target and confidence group (below
# 0.95 / 0.95 and above) where the evidence has a failing region; at a pair of
# content and confidence that was not studied the flagged rows are class c
# (test-pair-classes.R). The
# random-slope route is the default and is silent; the random-intercept route
# (method = "gpq", a user choice) signals one reintervals_validation_warning
# per session.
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

## a call run with the notice memory reset (restored afterwards): its value,
## its validation notes and classes, and its validation warnings (muffled,
## with every other warning)
collect <- function(expr) {
  old <- .validation_state$seen
  .reset_validation_notices()
  on.exit(.validation_state$seen <- old, add = TRUE)
  ws <- list()
  v <- withCallingHandlers(expr, warning = function(w) {
    ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning")
  })
  list(value = v, notes = attr(v, "validation_notes"), class = v$validation_class,
       warnings = Filter(function(w) inherits(w, "reintervals_validation_warning"), ws))
}
## the evidence regions a warning must quote
regions_of <- function(id, side, lg, target) quoted_regions(id, side, lg, target)

rs_fit <- function() lmer_q(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
nd <- data.frame(Days = c(0, 5))

test_that("random slope, one-sided, confidence below 0.95: class b, one note per call, both targets, evidence regions", {
  skip_if_not_installed("lme4")
  skip_on_cran()   # GPQ calls; test-gpq-two-sided-claims.R checks this note on CRAN
  fm <- rs_fit()
  for (ov in c("observation", "group_mean")) for (sd in c("lower", "upper")) {
    r <- collect(ti_lmm(fm, nd, over = ov, sides = sd, level = 0.90, control = ctl))
    info <- paste(ov, sd)
    expect_identical(r$class, rep("b", 2), info = info)
    expect_length(r$notes, 1L)
    msg <- r$notes[[1]]
    expect_match(msg, "The one-sided random-slope tolerance limit", fixed = TRUE, info = info)
    reg <- regions_of("gpq_rs:one_sided", sd, "lt95", ov)
    expect_gt(length(reg), 0L)
    for (x in reg) expect_match(msg, x, fixed = TRUE, info = info)
    expect_match(msg, "validation study 1", fixed = TRUE, info = info)
    expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_lowconf", 2), info = info)
    expect_length(r$warnings, 0L)                             # the default route: silent
  }
})

test_that("random slope, one-sided batch mean: class b at 0.95, one note per call; at an unstudied 0.99 the same flag, class c", {
  skip_if_not_installed("lme4")
  skip_on_cran()   # GPQ calls
  fm <- rs_fit()
  for (lv in c(0.95, 0.99)) for (sd in c("lower", "upper")) {
    r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = sd, level = lv, control = ctl))
    info <- paste(lv, sd)
    ## P = 0.95 at confidence 0.99 is not a studied pair: class c, with its note
    off <- lv == 0.99
    expect_identical(r$class, rep(if (off) "c" else "b", 2), info = info)
    expect_length(r$notes, 1L + off)
    expect_length(r$warnings, 0L)
    for (x in regions_of("gpq_rs:one_sided", sd, "ge95", "group_mean"))   # old: fixed text msg_gm
      expect_match(r$notes[[1]], x, fixed = TRUE, info = info)
    expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_group_mean", 2), info = info)
  }
  ## alpha = 0.05 is the same 0.95
  r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = "lower", alpha = 0.05, control = ctl))
  expect_identical(dg(r$value)$limitation_flag, rep("gpq_one_sided_group_mean", 2))
})

test_that("random slope: two-sided rows carry no flag (class a, except the unflaggable group mean at 0.95: b); the lower observation limit at 0.95 is class a; the upper one is class b", {
  skip_if_not_installed("lme4")
  ## the closed-form routes carry no flag
  fi <- lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  r <- collect(ti_lmm(fi, nd, sides = "lower", level = 0.90))
  expect_length(r$notes, 0L)
  expect_identical(r$class, rep("a", 2))
  expect_null(dg(r$value)$limitation_flag)
  skip_on_cran()   # GPQ calls
  fm <- rs_fit()
  for (ov in c("observation", "group_mean")) for (lv in c(0.90, 0.95)) {
    r <- collect(ti_lmm(fm, nd, over = ov, sides = "two.sided", level = lv, control = ctl))
    expect_identical(dg(r$value)$limitation_flag, rep(NA_character_, 2), info = paste(ov, lv))
    ## preview 2: the two-sided group-mean rows at 0.95 are class b
    ## on every random-slope fit (numbers$unflagged; test-unflagged-routes.R)
    unfl <- ov == "group_mean" && lv >= 0.95
    expect_length(r$notes, as.integer(unfl))
    expect_identical(r$class, rep(if (unfl) "b" else "a", 2), info = paste(ov, lv))
  }
  for (lv in c(0.95, 0.99)) {
    r <- collect(ti_lmm(fm, nd, over = "observation", sides = "lower", level = lv, control = ctl))
    off <- lv == 0.99                      # P = 0.95 at 0.99: not a studied pair, class c
    expect_length(r$notes, as.integer(off))
    expect_identical(r$class, rep(if (off) "c" else "a", 2))
    expect_identical(dg(r$value)$limitation_flag, rep(NA_character_, 2), info = lv)
    ## 1.0.0: the upper limit is flagged (step 13: its units fail at P 0.90, 0.95;
    ## old: no flag)
    u <- collect(ti_lmm(fm, nd, over = "observation", sides = "upper", level = lv, control = ctl))
    expect_length(u$notes, 1L + off)
    expect_identical(u$class, rep(if (off) "c" else "b", 2))
    expect_identical(dg(u$value)$limitation_flag, rep("gpq_one_sided_observation", 2), info = lv)
  }
})

test_that("vectorised call: the flag and the class are per row, with one note per flag", {
  skip_if_not_installed("lme4")
  skip_on_cran()   # GPQ calls
  fm <- rs_fit()
  r <- collect(ti_lmm(fm, nd, over = "group_mean", sides = c("two.sided", "lower"),
                      level = c(0.90, 0.95), control = ctl))
  v <- r$value
  ## rows: t0 fastest, then sides, then level
  expect_identical(v$sides, rep(rep(c("two.sided", "lower"), each = 2), 2))
  expect_identical(dg(v)$limitation_flag,
                   c(NA, NA, "gpq_one_sided_lowconf", "gpq_one_sided_lowconf",
                     NA, NA, "gpq_one_sided_group_mean", "gpq_one_sided_group_mean"))
  ## the flagged rows are class b, and (preview 2) the unflaggable two-sided
  ## group-mean rows at 0.95 (numbers$unflagged)
  unfl <- v$sides == "two.sided" & v$level >= 0.95
  expect_identical(v$validation_class, ifelse(is.na(dg(v)$limitation_flag) & !unfl, "a", "b"))
  expect_length(r$notes, 3L)
  expect_true(any(grepl("at nominal 0.90", r$notes, fixed = TRUE)))
  expect_true(any(grepl("one-sided", r$notes) & grepl("at nominal 0.95", r$notes, fixed = TRUE)))
  expect_true(any(grepl("class b (validated with limitations) on every row", r$notes, fixed = TRUE)))
  ## the observation target: the low-confidence rows, and the upper rows at 0.95
  ## (1.0.0: old flags c(lowconf, lowconf, NA x 6), one warning)
  o <- collect(ti_lmm(fm, nd, sides = c("upper", "two.sided"), level = c(0.90, 0.95), control = ctl))
  expect_identical(dg(o$value)$limitation_flag,
                   c("gpq_one_sided_lowconf", "gpq_one_sided_lowconf", NA, NA,
                     "gpq_one_sided_observation", "gpq_one_sided_observation", NA, NA))
  expect_identical(o$class, ifelse(is.na(dg(o$value)$limitation_flag), "a", "b"))
  expect_length(o$notes, 2L)
  expect_length(o$warnings, 0L)
})

test_that("random-intercept GPQ route: validated with limitations, flags from step 13b", {
  skip_if_not_installed("lme4")
  fi <- lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  ## one-sided observation target: 13b passes every unit -> no flag, class a, silent
  r <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", sides = "lower",
                      level = 0.90, control = ctl))
  expect_identical(r$class, "a")
  expect_length(r$notes, 0L)
  expect_length(r$warnings, 0L)                     # 1.0.0: old 1 -> 0
  expect_identical(dg(r$value)$limitation_flag, NA_character_)
  ## group-mean target: its own limitation; method = "gpq" is the user's
  ## choice, so one validation warning per session
  g <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", over = "group_mean",
                      sides = "upper", control = ctl))
  expect_identical(dg(g$value)$limitation_flag, "gpq_ri_group_mean")   # old "gpq_one_sided_group_mean"
  expect_identical(g$class, "b")
  expect_length(g$notes, 1L)
  expect_match(g$notes[[1]], "2 observations per group", fixed = TRUE)
  expect_length(g$warnings, 1L)
  expect_identical(g$warnings[[1]]$limitation, "gpq_ri_group_mean")
  w1 <- conditionMessage(g$warnings[[1]])
  expect_match(w1, "over = \"group_mean\") is class b (validated with limitations): lowest coverage", fixed = TRUE)
  r1 <- .validation_evidence$regions
  r1 <- r1[r1$id == "gpq_ri:group_mean:approx" & r1$side == "upper" & r1$level_group == "ge95", ]
  expect_match(w1, sprintf("%.3f at nominal 0.95", min(r1$lo)), fixed = TRUE)
  skip_on_cran()   # the other GPQ calls
  ## two-sided observation target, "approx": flagged; "content": validated
  t <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq", control = ctl))
  expect_identical(dg(t$value)$limitation_flag, "gpq_ri_observation") # old NA
  expect_identical(t$class, "b")
  expect_length(t$notes, 1L)                                          # old 0
  expect_length(t$warnings, 1L)
  tc <- collect(ti_lmm(fi, data.frame(Days = 0), method = "gpq",
                       control = lmm_interval_control(seed = 1, gpq_two_sided = "content")))
  expect_length(tc$notes, 0L); expect_length(tc$warnings, 0L)
  expect_identical(tc$class, "a")
  expect_identical(dg(tc$value)$limitation_flag, NA_character_)
  ## once per session: the second flagged call is silent and still class b
  local_validation_notices()
  expect_warning(ti_lmm(fi, data.frame(Days = 0), method = "gpq", control = ctl),
                 class = "reintervals_validation_warning")
  expect_no_warning(x <- ti_lmm(fi, data.frame(Days = 0), method = "gpq", control = ctl))
  expect_identical(x$validation_class, "b")
})

test_that("ti_gpq_raw(): the random-slope rule, c_resid = 0 being the batch-mean target", {
  skip_on_cran()   # GPQ calls; test-raw-engine-class.R compares ti_gpq_raw() with ti_lmm() on CRAN
  d <- lme4::sleepstudy
  raw <- function(...) collect(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5, control = ctl, ...))
  expect_identical(dg(raw(sides = "lower", level = 0.90)$value)$limitation_flag, "gpq_one_sided_lowconf")
  expect_identical(dg(raw(sides = "upper", c_resid = 0)$value)$limitation_flag, "gpq_one_sided_group_mean")
  r <- raw(sides = "lower")
  expect_identical(dg(r$value)$limitation_flag, NA_character_)
  expect_identical(r$class, "a")
  expect_length(r$notes, 0L)
  expect_length(raw(level = 0.90)$notes, 0L)                         # two-sided
  u <- raw(sides = "upper", c_resid = 0)
  expect_length(u$notes, 1L)
  expect_identical(u$class, "b")
  expect_length(u$warnings, 0L)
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

test_that("M: below 20000 is class c with one validation warning per session; 20000 and above are not reported", {
  ## rc2: the rc1 rule warned on any M other than 20000
  d <- lme4::sleepstudy
  run <- function(M) collect(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5,
                                        control = lmm_interval_control(seed = 1, M = M)))
  ## once per session per value of M
  local_validation_notices()
  ctl2 <- lmm_interval_control(seed = 1, M = 2000)
  expect_warning(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5, control = ctl2),
                 class = "reintervals_validation_warning")
  expect_no_warning(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = 5, control = ctl2))
  for (M in c(2000, 19999)) {
    r <- run(M)
    expect_length(r$warnings, 1L)
    expect_identical(r$warnings[[1]]$option, "M")
    expect_identical(r$class, "c")
    expect_match(r$notes, sprintf("M = %d Monte-Carlo draws and is class c (not validated)", M), fixed = TRUE)
    skip_on_cran()   # CRAN runs M = 2000
  }
  for (M in c(20000, 40000)) {
    r <- run(M)
    expect_length(r$warnings, 0L)
    expect_identical(r$class, "a")
  }
})
