# How the validation classes reach the user (R/validation-notices.R): the
# validation_class column and attr(x, "validation_notes") on every verb, the
# worst-of rule, the print footer, and the notices (a message once per
# session per verb, option and level; a warning once per session per option
# and value for a user-chosen arm; a warning on every call for a design
# outside the allowlist), with options(reintervals.validation_messages =
# FALSE) silencing the messages only.

vc_q <- function(e) suppressWarnings(suppressMessages(e))
vc_ri <- function() vc_q(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy))
vc_rs <- function() vc_q(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy))
vc_crossed <- function() {
  set.seed(1)
  g <- expand.grid(a = factor(1:3), b = factor(1:4), rep = 1:3)
  g$y <- rnorm(3, 0, 2)[g$a] + rnorm(4, 0, 2)[g$b] + rnorm(36)
  vc_q(lme4::lmer(y ~ 1 + (1 | a) + (1 | b), g,
                  control = lme4::lmerControl(check.conv.singular = "ignore",
                                              calc.derivs = FALSE)))
}
## every verb on every engine (and the raw engines), conditions muffled
vc_all <- function() {
  ri <- vc_ri(); rs <- vc_rs(); nd <- data.frame(Days = c(0, 5))
  mbl <- vc_q(lme4::lmer(Y ~ Month + (1 | Lot), mbl_appendix_a))
  hk <- vc_q(lme4::lmer(conc ~ 1 + (1 | run), hk_assay))
  ctl <- lmm_interval_control(seed = 1, M = 2000)
  ss <- lme4::sleepstudy
  vc_q(list(
    ci_ems = ci_lmm(ri, nd), pi_ems = pi_lmm(ri, nd), ngm_ems = new_group_mean_lmm(ri, nd),
    ti_ems = ti_lmm(ri, nd), ti_gpq_ri = ti_lmm(ri, nd, method = "gpq", control = ctl),
    ci_mbl = ci_lmm(mbl, data.frame(Month = 12)), ngm_anova = new_group_mean_lmm(mbl, data.frame(Month = 12)),
    ti_anova = ti_lmm(mbl, data.frame(Month = 12)), ti_hk = ti_lmm(hk),
    ci_reml = ci_lmm(rs, nd), pi_reml = pi_lmm(rs, nd), ngm_fv = new_group_mean_lmm(rs, nd),
    ti_gpq_rs = ti_lmm(rs, nd, control = ctl),
    ngm_gpq = new_group_mean_lmm(rs, nd, control = lmm_interval_control(slope_ngm_method = "gpq",
                                                                        seed = 1, M = 2000)),
    pred_ci = lmm_predict(ri, "confidence", nd, level = c(0.9, 0.97)),
    pred_ti = lmm_predict(rs, "tolerance", nd, sides = c("two.sided", "lower"), control = ctl),
    ci_crossed = ci_lmm(vc_crossed()),
    raw_gpq = ti_gpq_raw(ss$Reaction, ss$Days, ss$Subject, t0 = 5, sides = "lower", level = 0.9,
                         control = ctl),
    raw_anova = ti_anova_raw(hk_assay$conc, time = NULL, lot = hk_assay$run)))
}

## computed once: two tests read the same results
vc_results <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- vc_all()
    cache
  }
})

test_that("validation_class: present with the same name, type and allowed values on every verb and engine", {
  local_validation_notices()
  res <- vc_results()
  for (nm in names(res)) {
    x <- res[[nm]]
    expect_true("validation_class" %in% names(x), info = nm)
    ## next to the construction column
    expect_identical(match("validation_class", names(x)), match("construction", names(x)) + 1L,
                     info = nm)
    expect_type(x$validation_class, "character")
    expect_length(x$validation_class, nrow(x))
    expect_true(all(x$validation_class %in% c("a", "b", "c")), info = nm)
    expect_type(attr(x, "validation_notes"), "character")
  }
  ## the classes the evidence gives these calls
  expect_identical(res$ci_ems$validation_class, c("a", "a"))
  expect_identical(res$pi_reml$validation_class, c("b", "b"))      # slope_pi_method = "reml"
  expect_identical(res$ngm_gpq$validation_class, c("c", "c"))      # M = 2000
  expect_identical(res$pred_ci$validation_class, c("a", "a", "c", "c"))   # 0.97 untested
  expect_identical(res$ci_crossed$validation_class, "c")           # design outside the allowlist
  expect_identical(res$raw_gpq$validation_class, "c")              # M = 2000 (and lowconf: b)
  expect_identical(res$raw_anova$validation_class, "a")
})

test_that("validation_notes is empty iff every row is class a", {
  local_validation_notices()
  res <- vc_results()
  for (nm in names(res)) {
    x <- res[[nm]]
    expect_identical(length(attr(x, "validation_notes")) == 0L, all(x$validation_class == "a"),
                     info = nm)
    expect_false(anyDuplicated(attr(x, "validation_notes")) > 0L, info = nm)
    expect_false(any(grepl("^Warning", attr(x, "validation_notes"))), info = nm)
  }
  ## both cases occur among these calls
  expect_true(any(vapply(res, function(x) all(x$validation_class == "a"), TRUE)))
  expect_true(any(vapply(res, function(x) any(x$validation_class != "a"), TRUE)))
})

test_that("worst-of rule: a row takes the worst class of every source that applies (c > b > a)", {
  expect_identical(.worst_class(c("a", "a", "b", "b", "c", "a"), c("b", "c", "a", "c", "a", "a")),
                   c("b", "c", "b", "c", "c", "a"))
  local_validation_notices()
  ri <- vc_ri(); nd <- data.frame(Days = 5)
  kr <- lmm_interval_control(ci_df = "kenward-roger")                # class b at 0.95
  ## arm b at 0.95, untested level c at 0.97: each row its own worst
  x <- vc_q(ci_lmm(ri, nd, level = c(0.95, 0.97), control = kr))
  expect_identical(x$validation_class, c("b", "c"))
  expect_length(attr(x, "validation_notes"), 3L)   # arm (0.95), arm away from 0.95, level (0.97)
  ## arm b on a design outside the allowlist (c): c, both notes kept
  y <- vc_q(ci_lmm(vc_crossed(), control = kr))
  expect_identical(y$validation_class, "c")
  expect_true(any(grepl("This design was not part of the validation studies",
                        attr(y, "validation_notes"), fixed = TRUE)))
  expect_true(any(grepl("ci_df = \"kenward-roger\" (Kenward-Roger standard error and df) is class b",
                        attr(y, "validation_notes"), fixed = TRUE)))
  ## default class b (random-slope PI) with an untested level: b at 0.95, c at 0.85
  z <- vc_q(pi_lmm(vc_rs(), nd, level = c(0.95, 0.85)))
  expect_identical(z$validation_class, c("b", "c"))
})

test_that("options(reintervals.validation_messages = FALSE) silences the messages, not the warnings", {
  local_validation_notices()
  ri <- vc_ri(); nd <- data.frame(Days = 5)
  withr::local_options(reintervals.validation_messages = FALSE)
  ## the level message is silenced; the class and the note stay
  expect_no_message(x <- ci_lmm(ri, nd, level = 0.97))
  expect_identical(x$validation_class, "c")
  expect_match(attr(x, "validation_notes"), "not checked by simulation at confidence 0.97", fixed = TRUE)
  ## the non-default arm away from 0.95: silenced as well
  expect_no_message(ci_lmm(ri, nd, level = 0.90, control = lmm_interval_control(ci_df = "containment")))
  ## the forced-arm warning still fires (once per session)
  expect_warning(ci_lmm(ri, nd, control = lmm_interval_control(ci_df = "containment")),
                 class = "reintervals_validation_warning")
  ## the design warning still fires, on every call
  for (i in 1:2) expect_warning(ci_lmm(vc_crossed()), class = "reintervals_design_warning")
  ## switched back on: the message is shown (silencing did not mark it as shown)
  withr::local_options(reintervals.validation_messages = TRUE)
  expect_message(ci_lmm(ri, nd, level = 0.97), class = "reintervals_validation_message")
  expect_no_message(ci_lmm(ri, nd, level = 0.97))
})

test_that("the notices: message and warning classes, once per session per key, reset by .reset_validation_notices()", {
  local_validation_notices()
  ri <- vc_ri(); nd <- data.frame(Days = 5)
  m <- tryCatch(ci_lmm(ri, nd, level = 0.97), message = identity)
  expect_identical(class(m), c("reintervals_validation_message", "message", "condition"))
  expect_null(conditionCall(m))
  ctl <- lmm_interval_control(pi_df = "francq-satterthwaite")
  w <- tryCatch(pi_lmm(ri, nd, control = ctl), warning = identity)
  expect_identical(class(w), c("reintervals_validation_warning", "warning", "condition"))
  expect_null(conditionCall(w))
  expect_identical(c(w$option, w$value), c("pi_df", "francq-satterthwaite"))
  ## the key of the warning is (option, value): the same value is silent on
  ## another verb call, another value of the option warns
  expect_no_warning(pi_lmm(ri, data.frame(Days = 2), control = ctl))
  expect_warning(pi_lmm(ri, nd, control = lmm_interval_control(pi_df = "ratio-guard", pi_df_ratio = 2)),
                 class = "reintervals_validation_warning")
  ## the key of the message is (verb, option, level)
  expect_no_message(ci_lmm(ri, data.frame(Days = 2), level = 0.97))
  expect_message(pi_lmm(ri, nd, level = 0.97), class = "reintervals_validation_message")
  ## the defaults stay silent whatever their class
  expect_no_warning(expect_no_message(pi_lmm(vc_rs(), nd)))
  ## the reset forgets every notice
  .reset_validation_notices()
  expect_message(ci_lmm(ri, nd, level = 0.97), class = "reintervals_validation_message")
  expect_warning(pi_lmm(ri, nd, control = ctl), class = "reintervals_validation_warning")
  ## a refused design keeps its error and signals no notice
  expect_error(ti_lmm(vc_crossed()), class = "reintervals_error_design")
})

test_that("print: one validation footer line iff a row is class b or c", {
  local_validation_notices()
  ri <- vc_ri(); nd <- data.frame(Days = c(0, 5))
  a <- ci_lmm(ri, nd)
  expect_false(any(grepl("^Validation:", capture.output(print(a)))))
  b <- pi_lmm(vc_rs(), nd)
  out <- capture.output(print(b))
  expect_identical(sum(grepl("^Validation:", out)), 1L)
  expect_true(any(out == paste0("Validation: 2 row(s) validated with limitations (class b). Reasons: ",
                                "attr(x, \"validation_notes\"). Details: vignette(\"validation-summary\").")))
  ## the column is printed
  expect_true(any(grepl("validation_class", out, fixed = TRUE)))
  cb <- vc_q(ci_lmm(ri, nd[2, , drop = FALSE], level = c(0.95, 0.97),
                    control = lmm_interval_control(ci_df = "kenward-roger")))
  out <- capture.output(print(cb))
  expect_true(any(out == paste0("Validation: 1 row(s) not validated (class c), 1 row(s) validated with ",
                                "limitations (class b). Reasons: attr(x, \"validation_notes\"). ",
                                "Details: vignette(\"validation-summary\").")))
})
