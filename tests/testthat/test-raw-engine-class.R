# ti_anova_raw() and ti_gpq_raw() report the validation class and the notes of
# the ti_lmm() call that computes the same interval, on the same data.

re_q <- function(e) suppressWarnings(suppressMessages(e))
same_report <- function(raw, verb, info) {
  expect_equal(raw$lower, verb$lower, tolerance = 1e-8, info = info)     # the same interval
  expect_equal(raw$upper, verb$upper, tolerance = 1e-8, info = info)
  expect_identical(raw$validation_class, verb$validation_class, info = info)
  expect_identical(attr(raw, "validation_notes"), attr(verb, "validation_notes"), info = info)
}
SD <- c("two.sided", "lower", "upper")

test_that("ti_anova_raw() on fixed-slope data reports what ti_lmm() reports (staggered and balanced, inside and beyond the range)", {
  bal <- lme4::sleepstudy
  stag <- bal[-c(1:3, 15, 40:44), ]
  for (nm in c("staggered", "balanced")) {
    d <- if (nm == "staggered") stag else bal
    fm <- re_q(lme4::lmer(Reaction ~ Days + (1 | Subject), d))
    m <- if (nm == "staggered") "auto" else "anova-mls"
    for (s in SD) for (lv in c(0.90, 0.95)) for (t0 in list(5, c(5, 14), c(-2, 14))) {
      info <- paste(nm, s, lv, paste(t0, collapse = "/"))
      raw <- re_q(ti_anova_raw(d$Reaction, d$Days, d$Subject, t0 = t0, sides = s, level = lv))
      verb <- re_q(ti_lmm(fm, data.frame(Days = t0), sides = s, level = lv, method = m))
      same_report(raw, verb, info)
      ## two-sided intervals on a fixed-slope design are class b on every row
      if (s == "two.sided") expect_identical(raw$validation_class, rep("b", length(t0)), info = info)
      else expect_identical(raw$validation_class,
                            rep(if (nm == "balanced") "c" else "a", length(t0)), info = info)
    }
  }
  ## the note on the evaluation point beyond the observed range is there
  x <- re_q(ti_anova_raw(stag$Reaction, stag$Days, stag$Subject, t0 = c(5, 14)))
  expect_true(any(grepl("beyond the observed range of the covariate (evaluated at 14)",
                        attr(x, "validation_notes"), fixed = TRUE)))
})

test_that("ti_anova_raw() on one-way data without a covariate reports what ti_lmm() reports", {
  fm <- re_q(lme4::lmer(conc ~ 1 + (1 | run), hk_assay))
  for (s in SD) for (lv in c(0.90, 0.95)) {
    raw <- ti_anova_raw(hk_assay$conc, NULL, hk_assay$run, sides = s, level = lv)
    same_report(raw, re_q(ti_lmm(fm, sides = s, level = lv)), paste(s, lv))
    expect_identical(raw$validation_class, "a")
  }
})

test_that("ti_gpq_raw() reports what the random-slope ti_lmm() reports (sides, targets, levels, extrapolation, M)", {
  d <- lme4::sleepstudy
  fm <- re_q(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), d))
  seen <- character(0)
  for (M in c(2000, 20000)) for (s in SD) for (ov in c("observation", "group_mean")) for (lv in c(0.90, 0.95)) {
    ctl <- lmm_interval_control(seed = 1, M = M)
    raw <- re_q(ti_gpq_raw(d$Reaction, d$Days, d$Subject, t0 = c(5, 14), sides = s, level = lv,
                           c_resid = if (ov == "observation") 1 else 0, control = ctl))
    verb <- re_q(ti_lmm(fm, data.frame(Days = c(5, 14)), sides = s, level = lv, over = ov, control = ctl))
    same_report(raw, verb, paste(M, s, ov, lv))
    if (M < 20000) expect_identical(raw$validation_class, c("c", "c"))
    seen <- c(seen, raw$validation_class)
    skip_on_cran()   # CRAN runs the first case only
  }
  expect_setequal(seen, c("a", "b", "c"))                     # every class is exercised
})
