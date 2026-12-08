# Muffle ONLY the documented known-limitation warning (class
# reintervals_warning_limitation) at call sites where it is not what the test is
# about, e.g. pi_lmm() on a design whose top random factor has <= 5 levels. It
# also muffles the two A5 warnings (reintervals_warning_extrapolation,
# reintervals_warning_df_fallback), for call sites that deliberately extrapolate
# or use a singular fit. Any other warning still surfaces. That these warnings
# are raised is tested in test-conditions.R and test-a5-warnings.R.
quiet_limitation <- function(expr) {
  withCallingHandlers(expr,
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

# Muffle ONLY the limitation warning (a call site whose arm is validated with
# limitations, testing another warning of the same call).
quiet_limitation_only <- function(expr) {
  withCallingHandlers(expr, reintervals_warning_limitation = function(w)
    invokeRestart("muffleWarning"))
}

# Evaluate `expr`, expecting exactly one unvalidated-design warning
# (reintervals_warning_unvalidated, option "design") whose class-c design row
# is `value`; muffle it, let every other condition through, return the value.
expect_design_warning <- function(expr, value, info = NULL) {
  dw <- list()
  out <- withCallingHandlers(expr, reintervals_warning_unvalidated = function(w) {
    if (identical(w$option, "design")) {
      dw[[length(dw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_length(dw, 1L)
  if (length(dw)) testthat::expect_identical(dw[[1]]$value, value, info = info)
  out
}

# Evaluate `expr`, expecting exactly one limitation warning of the default
# random-slope PI (limitation "slope_pi_method:reml": at confidence 0.95 it
# fires on every random-slope fit); muffle it, let every other condition
# through, return the value.
expect_reml_limitation <- function(expr, info = NULL) {
  lw <- list()
  out <- withCallingHandlers(expr, reintervals_warning_limitation = function(w) {
    if (identical(w$limitation, "slope_pi_method:reml")) {
      lw[[length(lw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_length(lw, 1L)
  out
}

# Evaluate `expr`, expecting exactly one untested-level warning
# (reintervals_warning_unvalidated, option "level") naming the untested
# levels `level`; muffle it, let every other condition through, return the
# value.
expect_level_warning <- function(expr, level, info = NULL) {
  lw <- list()
  out <- withCallingHandlers(expr, reintervals_warning_unvalidated = function(w) {
    if (identical(w$option, "level")) {
      lw[[length(lw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_length(lw, 1L)
  if (length(lw)) testthat::expect_equal(lw[[1]]$level, level, info = info)
  out
}

# Evaluate `expr`, expecting exactly one per-level limitation warning of a
# default (reintervals_warning_limitation with field `level`, step 13c) at
# `level`; muffle it, let every other condition through, return the value.
expect_level_limitation <- function(expr, level, info = NULL) {
  lw <- list()
  out <- withCallingHandlers(expr, reintervals_warning_limitation = function(w) {
    if (!is.null(w$level)) {
      lw[[length(lw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_length(lw, 1L)
  if (length(lw)) testthat::expect_equal(lw[[1]]$level, level, info = info)
  out
}
