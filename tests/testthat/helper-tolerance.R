# =============================================================================
# TOLERANCE RULE for the package tests. Fixed 2026-12-04; amended twice the
# same day before any validation rerun, after the convergence measurements
# (data-raw/validation/out/pin_convergence.csv, then the tight-versus-bobyqa
# check, data-raw/validation/out/pin_convergence_premise.md) showed the earlier
# stated reasons were wrong; not changed after seeing the results of the reruns
# that test it.
#
# 1. Optimizer-dependent values are pinned on fixtures fitted at tight
#    convergence (tight_lmer_control(), helper-convergence.R; the exceptions
#    there keep lme4's default fit). Cross-environment tier: df, theta and
#    other non-limit quantities at a relative tolerance of 1e-4
#    (PIN_TOL_CROSS); interval limits at 1e-4 x the interval's half-width
#    (absolute), because a limit is judged against its interval and a relative
#    tolerance fails near zero. A pin's own tolerance is kept where looser.
#    A pin is a stored value: a literal in a test file or a committed
#    reference value. Two computations on the same fitted model in the same
#    session are not pins and keep their tolerance.
#    Reason: at lme4's default convergence, theta is determined only to about
#    1.5e-4 relative (nested fixture) and the pins shift by up to 6.2e-3
#    relative (pin_convergence.csv). At tight convergence, nloptwrap and
#    bobyqa agree on theta to about 4e-8 relative (nested, crossed), except one
#    small variance component of the rs_un fixture (theta[2]), which differs
#    by 1.7e-6: the REML criterion differs by 2.3e-13, the double-precision
#    limit, and from its curvature no optimizer can determine that component
#    better than about 1e-6. On the pinned quantities the two optimizers agree
#    to 6e-7 relative (df) and 8e-8 of the half-width (limits). The 1e-4
#    tolerance therefore leaves a margin of at least 180x on every pinned
#    quantity, against shifts of up to 6.2e-3 relative at lme4's default
#    convergence (pin_convergence.csv).
#    The pins were regenerated on the tight fixtures under change control:
#    data-raw/validation/out/pin_regeneration.csv (every change within the
#    pin's measured shift).
# 2. Values that do not go through the optimizer (closed forms, pivot draws
#    with a fixed seed, exact compositions) keep their current tolerance.
# 3. Oracle comparisons against published values use the published precision:
#    tolerance = half a unit in the last digit the source reports
#    (expect_printed()). No round(x, k) == value or signif(x, k) == value
#    equality anywhere.
#
# TWO TIERS OF PINS
#   Cross-environment tier: every pin, compared under the rule above; runs
#     everywhere, except that the slow tests skip on CRAN (expect_pin(),
#     expect_printed(pin = TRUE)).
#   Validated-environment tier, the OQ check: the same pins at their tight
#     tolerance, on the tight fixtures. expect_pin() records each pin;
#     oq_pin_check() at the end of the file adds one test, "OQ: <file> pins at
#     the validated-environment tolerance", which skips on CRAN and runs only
#     when oq_validated_environment() is TRUE; otherwise it skips with a
#     message that names the recorded environment (oq_skip_reason()). The gate
#     compares the fields
#     OQ_COMPARED of tests/testthat/oq-environment.dcf with the current
#     environment, all of which must be equal: the R version; the versions of
#     lme4, pbkrtest, Matrix, nloptr and numDeriv; the OS family
#     (Sys.info()[["sysname"]]: Darwin, Linux or Windows; not the OS version);
#     the architecture (R.version$arch); and the BLAS, by library identity
#     (oq_blas_identity(): reference, Accelerate, OpenBLAS, MKL, ...; from the
#     library extSoftVersion() reports, symbolic links resolved, not its full
#     path). Recorded, not compared: the OS version, the BLAS library path and
#     the LAPACK (La_library(), La_version()). The dcf's own Compared field
#     lists the compared fields; test-oq-gate.R checks it equals OQ_COMPARED.
#     Changed 2026-12-09: the OS family, architecture and BLAS were recorded
#     but not compared before; until then the gate compared R and the five
#     package versions only.
# =============================================================================

PIN_TOL_CROSS <- 1e-4

## the recorded validated environment and the current one
oq_environment_file <- function() testthat::test_path("oq-environment.dcf")
OQ_COMPARED <- c("R", "lme4", "pbkrtest", "Matrix", "nloptr", "numDeriv",
                 "OS.family", "arch", "BLAS")

## The identity of a BLAS library, from its path: the implementation, not the
## file. Symbolic links are resolved first (the macOS switch to Accelerate
## links libRblas.dylib to libRblas.vecLib.dylib; Debian's libblas.so.3 is an
## alternatives link). An empty path or R's own library (libR) is R's internal
## reference BLAS. The implementation is read from the library's file name,
## the directory that holds it (Debian's openblas-pthread/, atlas/,
## blis-openmp/) and a macOS framework name, never from the rest of the path,
## so that a directory such as /home/publisher/ does not read as BLIS.
oq_blas_identity <- function(path = extSoftVersion()[["BLAS"]]) {
  if (!nzchar(path)) return("reference")
  full <- tolower(normalizePath(path, winslash = "/", mustWork = FALSE))
  b <- basename(full)
  d <- basename(dirname(full))
  if (grepl("(accelerate|veclib)\\.framework/", full) || grepl("veclib", b)) "Accelerate"
  else if (grepl("^openblas", d) || grepl("openblas", b)) "OpenBLAS"
  else if (grepl("^mkl", d) || grepl("^(lib)?mkl", b)) "MKL"
  else if (grepl("^blis", d) || grepl("^(lib)?blis", b)) "BLIS"
  else if (grepl("^atlas", d) || grepl("^(lib)?[st]?atlas", b)) "ATLAS"
  else if (grepl("^(lib)?rblas|^libr\\.|^r\\.dll|^libblas\\.", b)) "reference"
  else sub("\\.(so|dylib|dll).*$", "", b)
}

## The current environment, compared fields first, then the recorded ones.
oq_current_environment <- function() {
  v <- function(p) if (requireNamespace(p, quietly = TRUE)) format(utils::packageVersion(p)) else NA_character_
  blas <- extSoftVersion()[["BLAS"]]
  c(R = format(getRversion()), lme4 = v("lme4"), pbkrtest = v("pbkrtest"),
    Matrix = v("Matrix"), nloptr = v("nloptr"), numDeriv = v("numDeriv"),
    OS.family = Sys.info()[["sysname"]], arch = R.version$arch,
    BLAS = oq_blas_identity(blas),
    OS.version = utils::osVersion, BLAS.path = blas,
    LAPACK = sprintf("%s (%s)", La_library(), La_version()))
}

## TRUE when every field of OQ_COMPARED is recorded and equals the current
## environment. `current` and `file` are arguments so that the gate can be
## tested against a mocked environment.
oq_validated_environment <- function(current = oq_current_environment(),
                                     file = oq_environment_file()) {
  if (!file.exists(file)) return(FALSE)
  rec <- read.dcf(file)[1, ]
  all(OQ_COMPARED %in% names(rec)) && all(OQ_COMPARED %in% names(current)) &&
    identical(unname(rec[OQ_COMPARED]), unname(current[OQ_COMPARED]))
}

## The reason the OQ tier gives when it skips: the recorded environment, and the
## compared fields in which the current one differs.
oq_skip_reason <- function(current = oq_current_environment(),
                           file = oq_environment_file()) {
  if (!file.exists(file)) return("not the validated environment (no environment is recorded)")
  rec <- read.dcf(file)[1, ]
  cur <- current[OQ_COMPARED]; ref <- rec[OQ_COMPARED]
  d <- is.na(cur) | is.na(ref) | cur != ref
  sprintf("not the validated environment; recorded: %s; here: %s",
          paste(OQ_COMPARED, ref, collapse = ", "),
          paste(OQ_COMPARED[d], cur[d], collapse = ", "))
}

## the pins recorded for the validated-environment tier of the current file
.oq_pins <- new.env(parent = emptyenv())
.oq_pins$list <- list()

## The half-width of each row of an interval data frame (estimate, lower,
## upper): (upper - lower) / 2 on two-sided rows, |limit - estimate| on
## one-sided rows.
half_width <- function(x) {
  two <- is.finite(x$lower) & is.finite(x$upper)
  lim <- ifelse(is.finite(x$upper), x$upper, x$lower)
  unname(ifelse(two, (x$upper - x$lower) / 2, abs(lim - x$estimate)))
}

## A pin (rule 1). `tight` is the pin's own tolerance (testthat's default when
## none was given); `halfwidth` the interval half-width of each element that is
## an interval limit (NA for an element that is not a limit; NULL when none
## is). Cross-environment tier: the pin passes at its own tolerance, or, element
## by element, within PIN_TOL_CROSS x halfwidth (limits) or PIN_TOL_CROSS
## relative (the others). The tight comparison is recorded for oq_pin_check().
expect_pin <- function(object, expected, tight = testthat::testthat_tolerance(), info = NULL,
                       halfwidth = NULL) {
  lab <- paste(deparse(substitute(object), width.cutoff = 60L)[1L], if (!is.null(info)) paste0("[", info, "]"))
  .oq_pins$list[[length(.oq_pins$list) + 1L]] <-
    list(object = object, expected = expected, tight = tight, label = lab, abs = FALSE)
  own <- isTRUE(all.equal(object, expected, tolerance = tight))
  x <- unname(as.numeric(unlist(object))); e <- unname(as.numeric(unlist(expected)))
  hw <- if (is.null(halfwidth)) rep(NA_real_, length(e)) else rep_len(as.numeric(halfwidth), length(e))
  allow <- ifelse(is.na(hw), PIN_TOL_CROSS * abs(e), PIN_TOL_CROSS * hw)
  rule <- length(x) == length(e) && all(ifelse(is.finite(e), abs(x - e) <= allow, x == e))
  testthat::expect(own || isTRUE(rule),
    sprintf("%s: %s is not %s within the cross-environment tier (1e-4 relative; limits 1e-4 x half-width)",
            lab, paste(sprintf("%.10g", x), collapse = ", "), paste(sprintf("%.10g", e), collapse = ", ")))
  invisible(object)
}

## A value compared at the precision it is written in, rule 3: half a unit in
## the last digit reported. `printed` is either the value as written (a
## character vector, e.g. "11.31", "8.605e-7") or numeric with `digits` (k
## decimal places, as round(x, k)) or `sig` (k significant digits, as
## signif(x, k)). Vectorised over the elements.
## With pin = TRUE the value is the package's own optimizer-dependent result at
## that precision: the cross-environment tier uses the looser of the half unit
## and PIN_TOL_CROSS (relative), and the half unit is recorded for the
## validated-environment tier.
half_unit <- function(printed) {
  vapply(printed, function(p) {
    s <- tolower(trimws(p))
    ex <- if (grepl("e", s)) as.numeric(sub("^.*e", "", s)) else 0
    man <- sub("e.*$", "", s)
    dec <- if (grepl(".", man, fixed = TRUE)) nchar(sub("^[^.]*\\.", "", man)) else 0
    0.5 * 10^(ex - dec)
  }, numeric(1), USE.NAMES = FALSE)
}
.printed_value <- function(printed, digits = NULL, sig = NULL) {
  if (is.character(printed)) {
    stopifnot(is.null(digits), is.null(sig))
    return(list(v = as.numeric(printed), hu = half_unit(printed)))
  }
  v <- unname(as.numeric(printed))
  if (!is.null(digits)) {
    hu <- rep_len(0.5 * 10^(-digits), length(v))
  } else if (!is.null(sig)) {
    e <- floor(log10(abs(v)) + 1e-12)
    hu <- 0.5 * 10^(e - sig + 1)
  } else stop("numeric `printed` needs `digits` or `sig`")
  list(v = v, hu = hu)
}
## TRUE where x agrees with the printed value(s) at the printed precision
printed_match <- function(x, printed, digits = NULL, sig = NULL) {
  pv <- .printed_value(printed, digits, sig)
  x <- unname(as.numeric(x))
  length(x) == length(pv$v) && all(is.finite(x)) && all(abs(x - pv$v) <= pv$hu * (1 + 1e-9))
}
expect_printed <- function(object, printed, pin = FALSE, info = NULL, digits = NULL, sig = NULL) {
  pv <- .printed_value(printed, digits, sig)
  v <- pv$v; hu <- pv$hu
  tol <- if (pin) pmax(hu, PIN_TOL_CROSS * abs(v)) else hu
  lab <- paste(deparse(substitute(object), width.cutoff = 60L)[1L], if (!is.null(info)) paste0("[", info, "]"))
  x <- unname(as.numeric(object))
  if (pin) .oq_pins$list[[length(.oq_pins$list) + 1L]] <-
    list(object = x, expected = v, tight = hu, label = lab, abs = TRUE)
  ok <- length(x) == length(v) && all(is.finite(x)) && all(abs(x - v) <= tol * (1 + 1e-9))
  testthat::expect(ok, sprintf("%s = %s is not %s within %s%s", lab,
                               paste(sprintf("%.12g", x), collapse = ", "),
                               paste(format(v, digits = 15), collapse = ", "),
                               paste(signif(tol, 3), collapse = ", "),
                               if (pin) " (pin, cross-environment tier)" else " (half a unit in the last printed digit)"))
  invisible(object)
}

## The validated-environment tier of the pins recorded so far in this file;
## call once, at the end of every file that uses expect_pin() or
## expect_printed(pin = TRUE).
oq_pin_check <- function(file) {
  pins <- .oq_pins$list
  .oq_pins$list <- list()
  testthat::test_that(sprintf("OQ: %s pins at the validated-environment tolerance", file), {
    testthat::skip_on_cran()
    testthat::skip_if_not(oq_validated_environment(), oq_skip_reason())
    testthat::expect_gt(length(pins), 0L)
    for (p in pins) {
      if (isTRUE(p$abs)) {
        testthat::expect(length(p$object) == length(p$expected) &&
                           all(abs(p$object - p$expected) <= p$tight * (1 + 1e-9)),
                         sprintf("%s = %s is not %s within the printed precision (validated environment)",
                                 p$label, paste(sprintf("%.12g", p$object), collapse = ", "),
                                 paste(format(p$expected, digits = 15), collapse = ", ")))
      } else {
        testthat::expect_equal(p$object, p$expected, tolerance = p$tight, info = p$label)
      }
    }
  })
}
