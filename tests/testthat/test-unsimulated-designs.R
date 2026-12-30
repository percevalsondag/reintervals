# Class-c design routes: a random-intercept CI or PI on an off-catalog design
# that no validation-study cell covers (crossed without interaction, three
# grouping factors other than crossed with interaction, four or more grouping
# factors) is class c in validation_class and signals
# reintervals_design_warning on every call; the interval values are
# unchanged by the warning (regression pins computed at commit 515ed90, before
# the warning existed, on the seeded designs below).

## the three off-catalog designs and the crossed-with-interaction control
unsimulated_designs <- function() {
  set.seed(20261130)
  ## crossed without interaction: 4 x 5, 2 replicates
  d1 <- expand.grid(r = 1:2, b = factor(1:5), a = factor(1:4))
  d1$y <- 10 + rnorm(4, 0, 2)[d1$a] + rnorm(5, 0, 1.5)[d1$b] + rnorm(nrow(d1))
  ## three-level nesting: 4 a, 3 b per a, 2 c per b, 2 replicates
  d2 <- expand.grid(r = 1:2, c = 1:2, b = 1:3, a = 1:4)
  d2$a <- factor(d2$a); d2$ab <- interaction(d2$a, d2$b); d2$abc <- interaction(d2$ab, d2$c)
  d2$y <- 10 + rnorm(4, 0, 2)[d2$a] + rnorm(12, 0, 1.5)[d2$ab] + rnorm(24, 0, 1)[d2$abc] +
    rnorm(nrow(d2))
  ## four crossed grouping factors: 3 x 3 x 3 x 3, 2 replicates
  d3 <- expand.grid(r = 1:2, e = factor(1:3), c = factor(1:3), b = factor(1:3), a = factor(1:3))
  d3$y <- 10 + rnorm(3, 0, 2)[d3$a] + rnorm(3, 0, 2)[d3$b] + rnorm(3, 0, 2)[d3$c] +
    rnorm(3, 0, 2)[d3$e] + rnorm(nrow(d3))
  ## control: crossed with interaction, 4 x 5, 2 replicates
  d4 <- expand.grid(r = 1:2, b = factor(1:5), a = factor(1:4))
  d4$ab <- interaction(d4$a, d4$b)
  d4$y <- 10 + rnorm(4, 0, 2)[d4$a] + rnorm(5, 0, 1.5)[d4$b] + rnorm(20, 0, 1)[d4$ab] +
    rnorm(nrow(d4))
  fit <- function(f, d) suppressMessages(lme4::lmer(f, data = d))
  list(crossed_noint = fit(y ~ 1 + (1 | a) + (1 | b), d1),
       nested3 = fit(y ~ 1 + (1 | a) + (1 | ab) + (1 | abc), d2),
       four = fit(y ~ 1 + (1 | a) + (1 | b) + (1 | c) + (1 | e), d3),
       crossed_int = fit(y ~ 1 + (1 | a) + (1 | b) + (1 | ab), d4))
}

ud <- unsimulated_designs()
nd <- data.frame(x = 1)
warn_classes <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1]); invokeRestart("muffleWarning")
  })
  list(value = val, classes = w)
}

test_that("the designs classify as the intended types", {
  expect_identical(reintervals:::.design_of(ud$crossed_noint)$type, "crossed-no-interaction")
  expect_identical(reintervals:::.design_of(ud$nested3)$type, "unsupported-3factor")
  expect_identical(reintervals:::.design_of(ud$four)$type, "unsupported-4factor")
  expect_identical(reintervals:::.design_of(ud$crossed_int)$type, "crossed")
})

test_that(".unsimulated_design maps exactly the three off-catalog types", {
  f <- reintervals:::.unsimulated_design
  expect_false(is.na(f("crossed-no-interaction")))
  expect_false(is.na(f("unsupported-3factor")))
  expect_false(is.na(f("unsupported-4factor")))
  expect_false(is.na(f("unsupported-9factor")))
  for (t in c("oneway", "nested", "crossed", NA_character_)) expect_true(is.na(f(t)))
  ## every label is a class-c row of the evidence table
  cl <- reintervals:::.validation_evidence$classes
  labs <- vapply(c("crossed-no-interaction", "unsupported-3factor", "unsupported-4factor"), f, "")
  rows <- cl[cl$option == "design (ci_lmm, pi_lmm)", ]
  expect_setequal(rows$value, unname(labs))
  expect_true(all(rows$class == "c"))
})

test_that("crossed without interaction warns (CI and PI)", {
  expect_warning(x <- ci_lmm(ud$crossed_noint, newdata = nd), class = "reintervals_design_warning")
  expect_identical(x$validation_class, "c")
  expect_s3_class(tryCatch(ci_lmm(ud$crossed_noint, newdata = nd), warning = identity),
                  c("reintervals_design_warning", "reintervals_validation_warning", "warning",
                    "condition"),
                  exact = TRUE)
  expect_warning(pi_lmm(ud$crossed_noint, newdata = nd), class = "reintervals_design_warning")
  expect_warning(ci_lmm(ud$crossed_noint, newdata = nd), "crossed random intercepts without their interaction", fixed = TRUE)
  expect_warning(ci_lmm(ud$crossed_noint, newdata = nd), "validation-summary", fixed = TRUE)
})

test_that("three grouping factors other than crossed with interaction warn (CI and PI)", {
  expect_warning(ci_lmm(ud$nested3, newdata = nd), class = "reintervals_design_warning")
  expect_warning(pi_lmm(ud$nested3, newdata = nd), class = "reintervals_design_warning")
  expect_warning(ci_lmm(ud$nested3, newdata = nd), "three grouping factors")
})

test_that("four or more grouping factors warn (CI and PI)", {
  skip_on_cran()   # the next test checks the same warning on CRAN
  expect_warning(ci_lmm(ud$four, newdata = nd), class = "reintervals_design_warning")
  expect_warning(pi_lmm(ud$four, newdata = nd), class = "reintervals_design_warning")
  expect_warning(ci_lmm(ud$four, newdata = nd), "four or more grouping factors")
})

test_that("lmm_predict carries the warning", {
  expect_warning(lmm_predict(ud$four, newdata = nd, interval = "confidence"),
                 class = "reintervals_design_warning")
})

test_that("one warning per call, and none on crossed with interaction", {
  ## every call, not once per session (unlike the arm warnings)
  for (i in 1:2) expect_warning(x <- ci_lmm(ud$four, newdata = nd),
                                class = "reintervals_design_warning")
  expect_identical(x$validation_class, "c")
  expect_match(attr(x, "validation_notes"), "four or more grouping factors")
  expect_identical(warn_classes(ci_lmm(ud$four, newdata = nd))$classes,
                   "reintervals_design_warning")
  expect_identical(warn_classes(pi_lmm(ud$nested3, newdata = nd))$classes,
                   "reintervals_design_warning")
  expect_false("reintervals_design_warning" %in%
                 warn_classes(ci_lmm(ud$crossed_int, newdata = nd))$classes)
  expect_false("reintervals_design_warning" %in%
                 warn_classes(pi_lmm(ud$crossed_int, newdata = nd))$classes)
})

test_that("interval values are unchanged from 515ed90", {
  ## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
  ## under change control: data-raw/validation/out/pin_regeneration.csv
  pins <- list(
    crossed_noint = list(ci = c( 4.73289198934, 11.982815509926),
                         pi = c(-0.459122491067, 17.174829990332)),
    nested3 = list(ci = c(4.556531659616, 12.452470802468),
                   pi = c(-2.694936123034, 19.703938585119)),
    four = list(ci = c(3.453029481086, 21.085509856114),
                pi = c(-5.907415560085, 30.445954897284)),
    crossed_int = list(ci = c(8.775207424260, 15.995883821513),
                       pi = c(3.105077542812, 21.666013702962)))
  for (k in names(pins)) {
    if (k != names(pins)[1]) skip_on_cran()   # CRAN runs the first design
    ci <- warn_classes(ci_lmm(ud[[k]], newdata = nd))$value
    pi <- warn_classes(pi_lmm(ud[[k]], newdata = nd))$value
    expect_pin(c(ci$lower, ci$upper), pins[[k]]$ci, tight = 1e-6, info = k, halfwidth = rep(half_width(ci), 2))
    expect_pin(c(pi$lower, pi$upper), pins[[k]]$pi, tight = 1e-6, info = k, halfwidth = rep(half_width(pi), 2))
  }
})

test_that("tolerance and new-group-mean intervals error on these designs, pointing to the summary", {
  labels <- c(crossed_noint = "crossed random intercepts without their interaction",
              nested3 = paste0("three grouping factors, other than two crossed ",
                               "factors with their interaction"),
              four = "four or more grouping factors")
  for (k in names(labels)) {
    expect_error(ti_lmm(ud[[k]], newdata = nd),
                 paste0("Tolerance intervals are not available for this design (",
                        labels[[k]], ")."), fixed = TRUE)
    expect_error(new_group_mean_lmm(ud[[k]], newdata = nd),
                 paste0("The new-group-mean interval is not available for this design (",
                        labels[[k]], ")."), fixed = TRUE)
    expect_error(ti_lmm(ud[[k]], newdata = nd), class = "reintervals_error_design")
    expect_error(new_group_mean_lmm(ud[[k]], newdata = nd), class = "reintervals_error_design")
    expect_error(ti_lmm(ud[[k]], newdata = nd), 'Details: vignette("validation-summary")',
                 fixed = TRUE)
    expect_error(new_group_mean_lmm(ud[[k]], newdata = nd), 'Details: vignette("validation-summary")',
                 fixed = TRUE)
  }
})

oq_pin_check("test-unsimulated-designs.R")
