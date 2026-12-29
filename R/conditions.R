# =============================================================================
# Classed conditions. Every error the package raises inherits from
# `reintervals_error`, and every warning from `reintervals_warning`, so callers
# can catch or muffle them by class (tryCatch / withCallingHandlers /
# testthat::expect_error(class = )). Base R only (errorCondition /
# warningCondition); no rlang.
#
# Hierarchy (each class also carries all of its ancestors):
#
#   reintervals_error
#   +- reintervals_error_input          bad arguments, newdata, alpha/level/P, control
#   +- reintervals_error_unsupported    model / target / interval combination not available
#   |  +- reintervals_error_design      no closed-form decomposition for this design
#   |  +- reintervals_error_method      forced `method` incompatible with the model/interval
#   +- reintervals_error_data           the data cannot support the interval
#   |  +- reintervals_error_groups      fewer than 2 groups / lots / batches
#   |  +- reintervals_error_time_points a lot / batch without >= 2 distinct time points
#   |  +- reintervals_error_residual_df non-positive residual df
#   +- reintervals_error_numerical      a quantity is undefined (W <= 0, sum(k EMS) <= 0,
#   |                                   singular synthesis, too many NA Monte-Carlo draws)
#   +- reintervals_error_dependency     a Suggests package (pbkrtest) is missing
#   +- reintervals_error_internal       an internal invariant failed (a bug)
#   +- reintervals_error_defunct        reserved: defunct method names
#
#   reintervals_warning
#   +- reintervals_warning_fallback     a rule fell back (df, variance)
#   |  +- reintervals_warning_truncation  a negative estimate was truncated / floored at 0
#   |  +- reintervals_warning_df_fallback a DEFAULT df rule fell back to containment
#   |  +- reintervals_warning_hybrid_fallback  slope_pi_method = "hybrid": the fv-anova
#   |                                   PI is infeasible on a singular fit; "reml" used
#   +- reintervals_warning_singular     singular (boundary) fit
#   +- reintervals_warning_limitation   the data make the GPQ residual-variance pivot
#   |                                   degenerate (zero pooled within-lot residual
#   |                                   sum of squares); the interval is returned
#   +- reintervals_warning_deprecated   reserved: deprecated method names
#   +- reintervals_warning_mc           reserved: Monte-Carlo error above threshold
#   +- reintervals_warning_extrapolation  a slope-model t0 lies outside the observed
#                                       time range (the interval extrapolates the model)
#
# The validation classes are reported in the result (the validation_class
# column, attr(x, "validation_notes"); validation-notices.R). The conditions
# they still signal are outside the hierarchy above:
#
#   reintervals_validation_warning      a non-default arm of class b or c chosen by
#                                       the user (once per session per option and
#                                       value)
#   +- reintervals_design_warning       a design outside the validated allowlist
#                                       (class c; every call)
#   reintervals_validation_message      a confidence level (tolerance intervals: a
#                                       pair of P and level) outside the tested set,
#                                       or a non-default arm away from 0.95 (once
#                                       per session per verb, option and level)
# =============================================================================

.reintervals_condition_parents <- c(
  reintervals_error              = NA,
  reintervals_error_input        = "reintervals_error",
  reintervals_error_unsupported  = "reintervals_error",
  reintervals_error_design       = "reintervals_error_unsupported",
  reintervals_error_method       = "reintervals_error_unsupported",
  reintervals_error_data         = "reintervals_error",
  reintervals_error_groups       = "reintervals_error_data",
  reintervals_error_time_points  = "reintervals_error_data",
  reintervals_error_residual_df  = "reintervals_error_data",
  reintervals_error_numerical    = "reintervals_error",
  reintervals_error_dependency   = "reintervals_error",
  reintervals_error_internal     = "reintervals_error",
  reintervals_error_defunct      = "reintervals_error",
  reintervals_warning            = NA,
  reintervals_warning_fallback   = "reintervals_warning",
  reintervals_warning_truncation = "reintervals_warning_fallback",
  reintervals_warning_singular   = "reintervals_warning",
  reintervals_warning_limitation = "reintervals_warning",
  reintervals_warning_deprecated = "reintervals_warning",
  reintervals_warning_mc         = "reintervals_warning",
  reintervals_warning_extrapolation = "reintervals_warning",
  reintervals_warning_df_fallback = "reintervals_warning_fallback",
  reintervals_warning_hybrid_fallback = "reintervals_warning_fallback"
)

## Package-level state for once-per-session warnings (flags keyed by name).
## Reset with .reset_once_warnings() (used by the tests).
.reintervals_state <- new.env(parent = emptyenv())

## TRUE the first time it is called for `key` in this R session, FALSE after.
.once <- function(key) {
  flag <- paste0("warned_", key)
  if (isTRUE(get0(flag, envir = .reintervals_state, inherits = FALSE))) return(FALSE)
  assign(flag, TRUE, envir = .reintervals_state)
  TRUE
}

## Clear every once-per-session flag (internal; for tests).
.reset_once_warnings <- function() {
  rm(list = ls(.reintervals_state, all.names = TRUE), envir = .reintervals_state)
  invisible(NULL)
}

## Leaf class -> c(leaf, parent, ..., root). Errors on an unknown class so a
## typo at a call site fails loudly in the tests.
.condition_chain <- function(class) {
  if (!class %in% names(.reintervals_condition_parents)) {
    stop(errorCondition(sprintf(paste0(
      "Internal error: unknown condition class '%s'. This is a bug in reintervals. ",
      "Please report it with the call that produced it."), class),
                        class = c("reintervals_error_internal", "reintervals_error"),
                        call = NULL))
  }
  out <- character(0)
  while (!is.na(class)) {
    out <- c(out, class)
    class <- .reintervals_condition_parents[[class]]
  }
  out
}

## Signal a classed error. `...` is pasted like stop()'s message arguments;
## `data` adds fields to the condition object.
##
## The call of the condition names the exported function the user called, as a
## bare call ("Error in ti_lmm() : ..."), whatever internal function raised the
## error; its arguments are left out (a deparsed model or data vector would
## bury the message). Outside an exported function there is no call. With
## `named = FALSE` no call is recorded: for the messages that name the function
## themselves.
.abort <- function(..., class = "reintervals_error", data = list(), named = TRUE) {
  cnd <- do.call(errorCondition,
                 c(list(.makeMessage(...), class = .condition_chain(class),
                        call = if (named) .verb_call()), data), quote = TRUE)
  stop(cnd)
}

## Signal an internal error (a failed invariant): `...` says what failed.
.abort_internal <- function(..., data = list()) {
  .abort("Internal error: ", ..., ". This is a bug in reintervals. Please report it ",
         "with the call that produced it.", class = "reintervals_error_internal",
         data = data)
}

## The exported function the user called: the outermost one running, so that
## lmm_predict() is named when it calls ti_lmm(). An exported function starts
## with
##   old <- .verb_enter("ti_lmm"); on.exit(.verb_leave(old), add = TRUE)
## and lmm_interval_control(), usually evaluated inside another call as its
## `control` argument, sets its own name (`own = TRUE`).
.verb_enter <- function(verb, own = FALSE) {
  old <- .reintervals_state$verb
  if (is.null(old) || own) .reintervals_state$verb <- verb
  old
}
.verb_leave <- function(old) {
  .reintervals_state$verb <- old
  invisible(NULL)
}
.verb_call <- function() {
  v <- .reintervals_state$verb
  if (is.null(v)) NULL else call(v)
}

## match.arg() with a classed error that names the argument and its valid
## values. `several` allows more than one value (as several.ok). `listed` are
## the values the message names, when `choices` holds one that is not offered.
.match_choice <- function(arg, choices, name, several = FALSE, listed = choices) {
  tryCatch(match.arg(arg, choices, several.ok = several), error = function(e) {
    q <- paste0("\"", listed, "\"")
    what <- if (several) paste("one or more of", paste(q, collapse = ", "))
            else if (length(q) == 2L) paste(q, collapse = " or ")
            else paste("one of", paste(q, collapse = ", "))
    .abort(sprintf("`%s` must be %s.", name, what), class = "reintervals_error_input",
           data = list(argument = name, choices = listed))
  })
}

## `control` of an exported function: an object of lmm_interval_control().
.assert_control <- function(control) {
  if (!inherits(control, "lmm_interval_control") || !is.list(control)) {
    .abort("`control` must be created with lmm_interval_control(), not an object of ",
           "class ", class(control)[1L], ".", class = "reintervals_error_input",
           data = list(argument = "control"))
  }
  invisible(control)
}

## Signal a classed warning (warning(call. = FALSE) equivalent).
.warn <- function(..., class = "reintervals_warning", data = list()) {
  cnd <- do.call(warningCondition,
                 c(list(.makeMessage(...), class = .condition_chain(class),
                        call = NULL), data))
  warning(cnd)
}

## Signal a validation warning: class c("reintervals_validation_warning",
## "warning", "condition"), or for a design outside the validated allowlist
## c("reintervals_design_warning", "reintervals_validation_warning", "warning",
## "condition"). No call is recorded.
.signal_validation_warning <- function(msg, design = FALSE, data = list()) {
  cl <- c(if (design) "reintervals_design_warning", "reintervals_validation_warning")
  warning(do.call(warningCondition, c(list(msg, class = cl, call = NULL), data)))
}

## Signal a validation message: class c("reintervals_validation_message",
## "message", "condition"). Base R has errorCondition() and
## warningCondition() but no message counterpart, so the condition is built
## as they build theirs (a list of message, call and the data fields). The
## message ends in a newline, as message() adds one to its text.
.signal_validation_message <- function(msg, data = list()) {
  cnd <- structure(c(list(message = paste0(msg, "\n"), call = NULL), data),
                   class = c("reintervals_validation_message", "message", "condition"))
  message(cnd)
}

## ---- slope-model newdata guard and extrapolation warning ----------------------
## The time variable of a slope model: list(var, random) for a random-slope model
## (the one non-intercept fixed effect) or a fixed-slope model (.m1_time_name),
## NULL when the model has no time covariate (random-intercept designs; also a
## random-slope fit with several fixed effects, which the engines reject).
.slope_time_info <- function(model) {
  if (.has_random_slope(model)) {
    tv <- setdiff(names(lme4::fixef(model)), "(Intercept)")
    if (length(tv) != 1L) return(NULL)
    return(list(var = tv, random = TRUE))
  }
  tv <- .m1_time_name(model)
  if (is.na(tv)) return(NULL)
  list(var = tv, random = FALSE)
}

## Slope-model `newdata`: it must carry the time variable as a numeric, finite,
## non-missing column (extra columns are ignored). Returns the requested t0
## values (NULL when newdata is NULL: the engines then use the first
## model-frame row, which is inside the observed range).
.check_time_newdata <- function(model, newdata, info) {
  if (is.null(newdata)) return(NULL)
  tv <- info$var
  if (!is.data.frame(newdata) && !is.list(newdata)) .check_newdata(model, newdata)
  if (!tv %in% names(newdata)) {
    if (!info$random) .check_newdata(model, newdata)   # the existing message
    .abort("`newdata` has no column '", tv, "', so the evaluation time is unknown. Add a ",
           "numeric column '", tv, "' with the time point(s) at which the interval is wanted.",
           class = "reintervals_error_input")
  }
  v <- newdata[[tv]]
  bad <- if (!is.numeric(v) || NCOL(v) != 1L) {
    sprintf("is of class '%s', not numeric", class(v)[1L])
  } else if (!length(v)) {
    "has no rows"
  } else if (anyNA(v)) {
    "contains missing values"
  } else if (any(!is.finite(v))) {
    "contains infinite values"
  }
  if (!is.null(bad)) {
    .abort("The time variable '", tv, "' in `newdata` ", bad, ". Supply finite numeric time ",
           "points in `newdata$", tv, "`.",
           class = "reintervals_error_input",
           data = list(variable = tv))
  }
  as.numeric(v)
}

## Warn ONCE (per call) when any requested t0 lies outside the observed time
## range [min, max] of the fitted time variable.
.warn_extrapolation <- function(t0, time, random, var = "time") {
  if (is.null(t0) || is.null(time)) return(invisible(NULL))
  t0 <- suppressWarnings(as.numeric(t0)); time <- as.numeric(time)
  rng <- range(time[is.finite(time)])
  out <- t0[is.finite(t0) & (t0 < rng[1] | t0 > rng[2])]
  if (!length(out) || any(!is.finite(rng))) return(invisible(NULL))
  model_txt <- if (random) {
    paste0("The interval there relies on each lot's linear trend continuing beyond the ",
           "data, with the between-lot variance changing with time as the model ",
           "implies. The data cannot confirm this.")
  } else {
    paste0("The interval there relies on the linear trend continuing beyond the data, ",
           "which the data cannot confirm.")
  }
  out_u <- unique(out)
  .warn(sprintf("%s = %s %s outside the observed time range [%s, %s]. ",
                var, paste(format(out_u, trim = TRUE), collapse = ", "),
                if (length(out_u) == 1L) "is" else "are",
                format(rng[1]), format(rng[2])), model_txt,
        class = "reintervals_warning_extrapolation",
        data = list(t0 = out_u, range = rng, variable = var))
}

## Model-based guard used by every verb: validate newdata's time column and warn
## on extrapolation. A no-op for models without a time covariate.
.slope_newdata_guard <- function(model, newdata) {
  info <- .slope_time_info(model)
  if (is.null(info)) return(invisible(NULL))
  t0 <- .check_time_newdata(model, newdata, info)
  .warn_extrapolation(t0, stats::model.frame(model)[[info$var]],
                      random = info$random, var = info$var)
  invisible(t0)
}

## ---- default-df fallback warning ---------------------------------------------
## Warn ONCE (per call) when a Satterthwaite-type df rule fell back to containment on any
## row of a coverage-interval result `out` (from .interval_lmm). Validation arms
## never fall back, and a user-chosen containment arm is not a fallback, so both
## are skipped. Reads the per-engine fallback markers:
##   random slope (CI / PI / NGM, default arms): df_rule == "containment"
##     (vfun_extract's Hessian-Satterthwaite -> .vfun_df_containment);
##   random-intercept CI (ci_df = "satterthwaite"): df_method == "containment";
##   random-intercept PI (pi_df = "francq-satterthwaite"): attr pi_df_fallback;
##   random-intercept NGM (ngm_method = "package", crossed Gv):
##     df_rule == "containment".
.warn_df_fallback <- function(out, model, kind, applied) {
  verb <- switch(kind, CI = "ci_lmm()", PI = "pi_lmm()",
                 new_group_mean = "new_group_mean_lmm()")
  arm <- function(opt, default) {
    if (opt %in% names(applied)) applied[[opt]] else default
  }
  rows <- logical(0); rule <- NULL
  if (.has_random_slope(model)) {
    default <- switch(kind,
      CI = arm("slope_ci_df", "hessian-satterthwaite") == "hessian-satterthwaite",
      PI = TRUE,
      new_group_mean = arm("slope_ngm_method", "reml") == "reml")
    if (default && "df_rule" %in% names(out)) rows <- out$df_rule %in% "containment"
    rule <- "Satterthwaite degrees of freedom"
  } else if (kind == "CI") {
    if (arm("ci_df", "satterthwaite") == "satterthwaite" && "df_method" %in% names(out))
      rows <- out$df_method %in% "containment"
    rule <- "Satterthwaite degrees of freedom"
  } else if (kind == "PI") {
    if (arm("pi_df", "francq-satterthwaite") == "francq-satterthwaite" &&
          isTRUE(attr(out, "pi_df_fallback"))) rows <- rep(TRUE, nrow(out))
    rule <- "Satterthwaite degrees of freedom of Francq, Lin & Hoyer (2019)"
  } else {
    if (arm("ngm_method", "package") == "package" && "df_rule" %in% names(out))
      rows <- out$df_rule %in% "containment"
    rule <- "Satterthwaite degrees of freedom"
  }
  if (!any(rows)) return(invisible(NULL))
  dfs <- unique(out$df[rows])
  reason <- unique(stats::na.omit(attr(out, "df_fallback_reason")))
  .warn(verb, ": the ", rule, " could not be used",
        if (length(reason)) paste0(" (", paste(reason, collapse = "; "), ")"),
        ". The containment degrees of freedom, df = ",
        paste(format(dfs, digits = 6, trim = TRUE), collapse = ", "),
        ", were used instead, and the interval is based on them.",
        class = "reintervals_warning_df_fallback",
        data = list(verb = verb, rule = "containment", from = rule, df = dfs,
                    reason = if (length(reason)) reason else NA_character_))
}
