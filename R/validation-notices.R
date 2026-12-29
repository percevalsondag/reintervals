# =============================================================================
# How the validation classes reach the user (1.0.0). Every verb reports, per
# row, the validation class of the construction that computed the row:
#
#   validation_class  "a" validated, "b" validated with limitations,
#                     "c" not validated (the worst class of every source that
#                     applies to the row: the option or arm, the confidence
#                     level and side, the design)
#   attr(x, "validation_notes")  one entry per distinct reason a row is not
#                     class a (the text of the evidence: failing region,
#                     worst coverage, alternatives); character(0) when every
#                     row is class a
#
# and signals a condition only where the user can act on it:
#
#   a default (class a or b at its tested level and side)     silent
#   a confidence level outside the tested set, or a
#     non-default arm away from 0.95 (class c by level),
#     a tolerance interval at a (P, level) pair outside
#     the tested pairs (class c)                              one message per
#                                                             session per (verb,
#                                                             option, level),
#                                                             class
#                                                             reintervals_validation_message
#   a non-default arm of class b or c chosen through
#     lmm_interval_control() or `method`                      one warning per
#                                                             session per
#                                                             (option, value),
#                                                             class
#                                                             reintervals_validation_warning
#   a design outside the validated allowlist (class c)        a warning on every
#                                                             call, class
#                                                             reintervals_design_warning
#
# options(reintervals.validation_messages = FALSE) silences the messages only.
#
# The evidence and the texts are in validation-policy.R: its .note_*()
# functions record notes in the collector of the running verb (.vnote());
# .vn_finalize() resolves them to rows when the result is complete, sets the
# column and the attribute, and signals.
# =============================================================================

## Package-level state: the stack of open collectors (one per running verb
## call) and the keys of the notices already signaled in this R session.
.validation_state <- new.env(parent = emptyenv())
.validation_state$stack <- list()
.validation_state$seen <- character(0)

## Forget every once-per-session notice (internal; the tests call it so that
## their order does not matter).
.reset_validation_notices <- function() {
  .validation_state$seen <- character(0)
  invisible(NULL)
}

## TRUE the first time `key` is seen in this session (and remember it).
.notice_first <- function(key) {
  if (key %in% .validation_state$seen) return(FALSE)
  .validation_state$seen <- c(.validation_state$seen, key)
  TRUE
}

## Open a collector for one verb call; close it with .vn_close() (on.exit).
.vn_open <- function() {
  col <- new.env(parent = emptyenv())
  col$notes <- list()
  .validation_state$stack <- c(list(col), .validation_state$stack)
  col
}
.vn_close <- function(col) {
  st <- .validation_state$stack
  .validation_state$stack <- st[!vapply(st, identical, logical(1), col)]
  invisible(NULL)
}

## Record a note in the collector of the running verb call (none open: the
## note is dropped; internal engines called on their own report nothing).
##   text    the reason, in words
##   class   "b" or "c"
##   rows    the rows it applies to: NULL (every row), a logical vector over
##           the rows of the result, or a function of the result returning one
##   signal  "none" (reported in the column only), "message" (once per
##           session per key), "warning" (once per session per key) or
##           "design" (a warning on every call)
##   brief   what a signaled warning or message says, when shorter than `text`
##           (the note always carries `text`)
##   key     the once-per-session key (character, pasted with "|")
##   data    fields added to the signaled condition
.vnote <- function(text, class, rows = NULL, signal = "none", key = NULL,
                   data = list(), brief = NULL) {
  st <- .validation_state$stack
  if (!length(st)) return(invisible(NULL))
  col <- st[[1L]]
  col$notes[[length(col$notes) + 1L]] <- list(
    text = text, brief = if (is.null(brief)) text else brief,
    class = class, rows = rows, signal = signal,
    key = if (is.null(key)) NULL else paste(key, collapse = "|"), data = data)
  invisible(NULL)
}

## The worst of two class vectors (c > b > a).
.worst_class <- function(x, y) {
  r <- c(a = 1L, b = 2L, c = 3L)
  unname(ifelse(r[x] >= r[y], x, y))
}

## A note whose rows are not in the result is skipped: it signals nothing and
## its once-per-session key stays unused.
## Resolve the notes of collector `col` against the finished result `out`: set
## validation_class and attr(, "validation_notes"), then signal.
.vn_finalize <- function(out, col) {
  n <- nrow(out)
  cls <- rep("a", n)
  notes <- character(0)
  sig <- list()
  for (nt in col$notes) {
    m <- if (is.null(nt$rows)) rep(TRUE, n)
         else if (is.function(nt$rows)) nt$rows(out) else nt$rows
    m <- as.logical(m) %in% TRUE
    if (length(m) != n) {
      .abort_internal("a validation note does not match the rows of the result")
    }
    if (!any(m)) next
    cls[m] <- .worst_class(cls[m], nt$class)
    notes <- c(notes, nt$text)
    if (nt$signal != "none") sig[[length(sig) + 1L]] <- nt
  }
  out$validation_class <- cls
  attr(out, "validation_notes") <- unique(notes)
  done <- character(0)
  for (nt in sig) {
    if (nt$text %in% done) next
    done <- c(done, nt$text)
    if (nt$signal == "design") {
      .signal_validation_warning(nt$brief, design = TRUE, data = nt$data)
    } else if (nt$signal == "warning") {
      if (.notice_first(paste0("warning|", nt$key)))
        .signal_validation_warning(nt$brief, data = nt$data)
    } else if (nt$signal == "message") {
      if (!isFALSE(getOption("reintervals.validation_messages", TRUE)) &&
            .notice_first(paste0("message|", nt$key)))
        .signal_validation_message(nt$brief, data = nt$data)
    }
  }
  out
}
