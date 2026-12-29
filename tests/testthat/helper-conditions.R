# Validation classes (1.0.0) reach the user through the validation_class
# column and attr(x, "validation_notes"); conditions are signaled only for a
# user-chosen non-default arm of class b or c (reintervals_validation_warning,
# once per session per option and value), for a confidence level outside the
# tested set (reintervals_validation_message, once per session per verb,
# option and level) and for a design outside the allowlist
# (reintervals_design_warning, every call).

# A test about the once-per-session notices: forget every notice for the
# duration of the test and restore the session's memory on exit, so the
# test's outcome does not depend on the order of the tests (and the tests
# that are not about notices are not affected by it).
local_validation_notices <- function(env = parent.frame()) {
  old <- .validation_state$seen
  .reset_validation_notices()
  withr::defer(.validation_state$seen <- old, envir = env)
  invisible(NULL)
}

# What a validation note must quote for the evidence rows of limitation `id`,
# read from the evidence table: for each design with low coverage, the lowest
# coverage, its nominal level and the design ("0.926 at nominal 0.95 (random
# intercept with a fixed time slope, 3, 6, 9 or 15 lots, ...)"). `level`: the
# confidence level of a per-level row (validation study 3).
quoted_regions <- function(id, side, level_group = NULL, target = NULL, level = NULL) {
  r <- .validation_evidence$regions
  r <- r[r$id == id & r$side %in% side, ]
  r <- if (is.null(level)) r[r$study != "13c", ] else
    r[r$study == "13c" & abs(as.numeric(sub(",.*$", "", r$levels)) - level) < 1e-9, ]
  if (!is.null(level_group)) r <- r[r$level_group == level_group, ]
  if (!is.null(target)) r <- r[r$target == target, ]
  sprintf("%.3f at nominal %.2f (%s)", r$lo, as.numeric(sub(",.*$", "", r$levels)), r$where)
}
# ... and what the one-line warning must quote: the largest shortfall.
quoted_worst <- function(id, side) {
  r <- .validation_evidence$regions
  r <- r[r$id == id & r$side %in% side & r$study != "13c", ]
  nom <- as.numeric(sub(",.*$", "", r$levels)); i <- which.max(nom - r$lo)
  sprintf("lowest coverage %.3f at nominal %.2f (%s)", r$lo[i], nom[i], r$short[i])
}

# Is `w` a validation warning other than the design warning?
is_arm_warning <- function(w) {
  inherits(w, "reintervals_validation_warning") && !inherits(w, "reintervals_design_warning")
}

# Muffle the documented known-limitation warnings at call sites where they
# are not what the test is about: the forced-arm validation warning
# (reintervals_validation_warning, not the design warning), the zero-residual
# GPQ warning (reintervals_warning_limitation), and the two A5 warnings
# (reintervals_warning_extrapolation, reintervals_warning_df_fallback), for
# call sites that deliberately extrapolate or use a singular fit. Any other
# warning still surfaces. That these warnings are raised is tested in
# test-df-arms.R, test-conditions.R and test-a5-warnings.R.
quiet_limitation <- function(expr) {
  withCallingHandlers(expr,
    reintervals_validation_warning    = function(w) if (is_arm_warning(w))
      invokeRestart("muffleWarning"),
    reintervals_warning_limitation    = function(w) invokeRestart("muffleWarning"),
    reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
    reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))
}

# Muffle ONLY the extrapolation warning: a call site that deliberately asks for a
# t0 outside the observed time range (e.g. an oracle evaluated at month 48).
quiet_extrapolation <- function(expr) {
  withCallingHandlers(expr, reintervals_warning_extrapolation = function(w)
    invokeRestart("muffleWarning"))
}

# Muffle ONLY the default-df fallback warning: a call site that deliberately uses
# a singular (or otherwise degenerate) fit whose default df falls back.
quiet_df_fallback <- function(expr) {
  withCallingHandlers(expr, reintervals_warning_df_fallback = function(w)
    invokeRestart("muffleWarning"))
}

# Muffle ONLY the forced-arm validation warning (a call site whose arm is
# validated with limitations, testing another condition of the same call).
quiet_limitation_only <- function(expr) {
  withCallingHandlers(expr, reintervals_validation_warning = function(w)
    if (is_arm_warning(w)) invokeRestart("muffleWarning"))
}

# Evaluate `expr`, expecting exactly one design warning
# (reintervals_design_warning, option "design") whose class-c design row is
# `value`, and every row of the result in class c; muffle it, let every other
# condition through, return the value.
expect_design_warning <- function(expr, value, info = NULL) {
  dw <- list()
  out <- withCallingHandlers(expr, reintervals_design_warning = function(w) {
    if (identical(w$option, "design")) {
      dw[[length(dw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_length(dw, 1L)
  if (length(dw)) {
    testthat::expect_identical(dw[[1]]$value, value, info = info)
    testthat::expect_identical(class(dw[[1]]), c("reintervals_design_warning",
                                                 "reintervals_validation_warning",
                                                 "warning", "condition"), info = info)
  }
  testthat::expect_true(all(out$validation_class == "c"), info = info)
  out
}

# Evaluate `expr`, a default random-slope PI (slope_pi_method = "reml"):
# expect it silent as to validation (no validation warning or message) and its
# rows at confidence 0.95 in class b, with the slope_pi_method:reml note; let
# every other condition through, return the value.
expect_reml_limitation <- function(expr, info = NULL) {
  vc <- list()
  out <- withCallingHandlers(expr,
    reintervals_validation_warning = function(w) vc[[length(vc) + 1L]] <<- w,
    reintervals_validation_message = function(m) vc[[length(vc) + 1L]] <<- m)
  testthat::expect_length(vc, 0L)
  at95 <- abs(out$level - 0.95) <= 1e-9
  testthat::expect_true(any(at95), info = info)
  testthat::expect_true(all(out$validation_class[at95] == "b"), info = info)
  testthat::expect_true(any(grepl("slope_pi_method = \"reml\", the default",
                                  attr(out, "validation_notes"), fixed = TRUE)), info = info)
  out
}

# Evaluate `expr` with the notice memory reset, expecting one untested-level
# message (reintervals_validation_message, option "level") per level of
# `level`, the rows at those levels in class c; muffle them, let every other
# condition through, return the value. The session's notice memory is
# restored afterwards.
expect_level_message <- function(expr, level, info = NULL) {
  old <- .validation_state$seen
  .reset_validation_notices()
  on.exit(.validation_state$seen <- old, add = TRUE)
  lm <- list()
  out <- withCallingHandlers(expr, reintervals_validation_message = function(m) {
    if (identical(m$option, "level")) {
      lm[[length(lm) + 1L]] <<- m
      invokeRestart("muffleMessage")
    }
  })
  testthat::expect_length(lm, length(level))
  if (length(lm)) testthat::expect_equal(sort(vapply(lm, `[[`, 0, "level")), sort(level),
                                         info = info)
  off <- vapply(out$level, function(l) any(abs(l - level) <= 1e-9), TRUE)
  testthat::expect_true(all(out$validation_class[off] == "c"), info = info)
  out
}

# Evaluate `expr`, a default arm at a step-13c level where it is class b for a
# requested side: expect it silent as to validation and its rows at `level`
# partly or wholly in class b, with a per-level note naming the level; let
# every other condition through, return the value.
expect_level_limitation <- function(expr, level, info = NULL) {
  vc <- list()
  out <- withCallingHandlers(expr,
    reintervals_validation_warning = function(w) vc[[length(vc) + 1L]] <<- w,
    reintervals_validation_message = function(m) vc[[length(vc) + 1L]] <<- m)
  testthat::expect_length(vc, 0L)
  at <- abs(out$level - level) <= 1e-9
  testthat::expect_true(any(out$validation_class[at] == "b"), info = info)
  testthat::expect_true(any(grepl(sprintf("at confidence %s (", .fmt_levels(level)),
                                  attr(out, "validation_notes"), fixed = TRUE)), info = info)
  out
}
