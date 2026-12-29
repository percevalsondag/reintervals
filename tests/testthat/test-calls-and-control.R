# Invalid choices are classed input errors; the once-per-session warning of a
# non-default option waits for a row of class b or c; the text of the notes.

cc_q <- function(e) suppressWarnings(suppressMessages(e))
cc_rs <- function() cc_q(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy))
cc_ri <- function() cc_q(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy))
err_of <- function(expr) tryCatch(cc_q(expr), error = identity)
nd5 <- data.frame(Days = 5)

test_that("invalid sides, over, method and interval are classed input errors listing the valid values", {
  ri <- cc_ri(); s <- lme4::sleepstudy
  chk <- function(e, arg, choices) {
    expect_s3_class(e, "reintervals_error_input")
    expect_identical(e$argument, arg)
    expect_identical(e$choices, choices)
    expect_match(conditionMessage(e), paste0("`", arg, "` must be "), fixed = TRUE)
    for (x in choices) expect_match(conditionMessage(e), paste0("\"", x, "\""), fixed = TRUE)
  }
  sides <- c("two.sided", "lower", "upper")
  for (f in list(ci_lmm, pi_lmm, new_group_mean_lmm, ti_lmm)) chk(err_of(f(ri, nd5, sides = "both")), "sides", sides)
  chk(err_of(ti_gpq_raw(s$Reaction, s$Days, s$Subject, 5, sides = "both")), "sides", sides)
  chk(err_of(ti_anova_raw(s$Reaction, s$Days, s$Subject, 5, sides = "both")), "sides", sides)
  chk(err_of(ti_lmm(ri, nd5, over = "lot")), "over", c("observation", "group_mean"))
  chk(err_of(lmm_predict(ri, "tolerance", nd5, over = "lot")), "over", c("observation", "group_mean"))
  chk(err_of(lmm_predict(ri, "both", nd5)), "interval", c("confidence", "prediction", "tolerance", "new_group_mean"))
  e <- err_of(ti_lmm(ri, nd5, method = "mls"))
  chk(e, "method", c("auto", "ems-mls", "anova-mls", "gpq"))
  ## the withdrawn method is not offered, and keeps its own error
  expect_false(grepl("reml-mls", conditionMessage(e), fixed = TRUE))
  expect_s3_class(err_of(ti_lmm(ri, nd5, method = "reml-mls")), "reintervals_error_defunct")
})

test_that("the once-per-session warning waits for a row of class b or c, and an all-a call does not use it up", {
  local_validation_notices()
  ## method = "gpq" on a random-intercept model: its one-sided limits for single
  ## observations are class a, its two-sided interval class b
  ri <- cc_ri(); ctl <- lmm_interval_control(seed = 1)
  expect_no_warning(a <- ti_lmm(ri, nd5, method = "gpq", sides = "lower", control = ctl))
  expect_identical(a$validation_class, "a")
  expect_length(attr(a, "validation_notes"), 0L)
  expect_length(.validation_state$seen, 0L)                  # the session memory is not marked
  expect_warning(b <- ti_lmm(ri, nd5, method = "gpq", control = ctl),
                 class = "reintervals_validation_warning")
  expect_identical(b$validation_class, "b")
  expect_no_warning(ti_lmm(ri, nd5, method = "gpq", control = ctl))
  ## a class-a option value never warns
  expect_no_warning(a <- pi_lmm(ri, nd5, control = lmm_interval_control(pi_df = "containment")))
  expect_identical(a$validation_class, "a")
})

test_that("the warning of an option is one line with the worst case; the note has every design", {
  local_validation_notices()
  w <- tryCatch(pi_lmm(cc_ri(), nd5, control = lmm_interval_control(pi_df = "francq-satterthwaite")),
                warning = identity)
  msg <- conditionMessage(w)
  expect_match(msg, quoted_worst("pi_df:francq-satterthwaite", "two.sided"), fixed = TRUE)
  expect_length(gregexpr("at nominal", msg, fixed = TRUE)[[1]], 1L)
  expect_match(msg, "attr(x, \"validation_notes\")", fixed = TRUE)
  expect_false(grepl("\n", msg, fixed = TRUE))
  q <- quoted_regions("pi_df:francq-satterthwaite", "two.sided")
  expect_gt(length(q), 1L)
  note <- attr(cc_q(pi_lmm(cc_ri(), nd5, control = lmm_interval_control(pi_df = "francq-satterthwaite"))),
               "validation_notes")
  for (x in q) expect_match(note, x, fixed = TRUE)
})

test_that("no message or note names a simulated variance setting or a study folder", {
  bad <- paste0("step.?13|pilot|W3|regime|near-zero slope variance|slope SD|between-group share|",
                "design block|G[1-6]\\b|unit[s]? (pass|fail)|stratum|strata")
  r <- .validation_evidence$regions
  expect_false(any(grepl(bad, c(r$where, r$short, .validation_evidence$numbers$unflagged$where))))
  local_validation_notices()
  rs <- cc_rs(); ri <- cc_ri(); s <- lme4::sleepstudy[-c(1:3, 15, 40:44), ]
  st <- cc_q(lme4::lmer(Reaction ~ Days + (1 | Subject), s)); far <- data.frame(Days = c(5, 14))
  ctl <- function(...) lmm_interval_control(seed = 1, ...)
  xs <- list(cc_q(pi_lmm(rs, nd5, sides = c("two.sided", "lower", "upper"), level = c(0.8, 0.95))),
             cc_q(new_group_mean_lmm(rs, nd5, control = ctl(slope_ngm_method = "reml"))),
             cc_q(ti_lmm(rs, nd5, over = "group_mean", sides = c("two.sided", "upper"), control = ctl())),
             cc_q(ti_lmm(st, far)), cc_q(ti_lmm(st, far, method = "ems-mls")),
             cc_q(ti_lmm(st, far, control = ctl(reroute = TRUE))),
             cc_q(ti_lmm(ri, nd5, method = "gpq", over = "group_mean", control = ctl())))
  for (x in xs) {
    n <- attr(x, "validation_notes")
    expect_gt(length(n), 0L)
    expect_false(any(grepl(bad, n)))
  }
})
