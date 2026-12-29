#' Classify the random structure of a mixed model (pure)
#'
#' Operates on plain data --- the
#' grouping-factor list and the sample size --- so it carries no `lme4`
#' dependency and is unit-testable with hand-built factors. The extraction layer
#' (`vc_extract()`) pulls `flist`/`N` from the fit and hands them here.
#'
#' @param flist A list of grouping factors (as from `lme4::getME(model,
#'   "flist")`).
#' @param N Integer sample size.
#' @return A list describing the design: `type` is one of `"oneway"`,
#'   `"nested"`, `"crossed"`, or an `"unsupported-*"` / `"crossed-no-interaction"`
#'   marker, with the level counts, effective replicate(s), grouping names, and
#'   balance flag that the EMS adapters need.
#' @noRd
classify_design <- function(flist, N) {
  fl <- flist
  nf <- length(fl)
  refines <- function(i, j) all(rowSums(table(fl[[i]], fl[[j]]) > 0) == 1L)

  if (nf == 1L) {
    ni <- as.integer(table(fl[[1]]))
    A <- length(ni)
    return(list(type = "oneway", A = A, N = N,
                n0 = (N - sum(ni^2) / N) / (A - 1),
                balanced = length(unique(ni)) == 1L && all(ni >= 2),
                grp = names(fl)[1]))
  }
  if (nf == 2L) {
    r12 <- refines(1, 2)
    r21 <- refines(2, 1)
    if (xor(r12, r21)) {                                   # one nested in the other
      fine <- if (r12) 1L else 2L
      coarse <- if (r12) 2L else 1L
      A <- nlevels(fl[[coarse]])
      AB <- nlevels(fl[[fine]])
      n <- N / AB
      # Balanced nesting needs equal fine-per-coarse AND equal reps; otherwise it
      # is a valid UNBALANCED nested design (handled by the EMS synthesis).
      bal <- AB %% A == 0 &&
        length(unique(table(fl[[coarse]]))) == 1L &&
        length(unique(table(fl[[fine]]))) == 1L &&
        isTRUE(all.equal(n, round(n))) && n >= 2
      return(list(type = "nested", A = A,
                  B = if (bal) AB / A else NA_real_,
                  n = if (bal) n else NA_real_,
                  N = N, balanced = bal,
                  grp_alpha = names(fl)[coarse], grp_beta = names(fl)[fine]))
    }
    return(list(type = "crossed-no-interaction"))
  }
  if (nf == 3L) {
    is_int <- function(i) {
      o <- setdiff(1:3, i)
      refines(i, o[1]) && refines(i, o[2])
    }
    intc <- which(vapply(1:3, is_int, logical(1)))
    if (length(intc) == 1L) {
      m <- setdiff(1:3, intc)
      if (refines(m[1], m[2]) || refines(m[2], m[1])) {
        return(list(type = "unsupported-3factor"))         # mains not mutually crossed
      }
      A <- nlevels(fl[[m[1]]])
      B <- nlevels(fl[[m[2]]])
      n <- N / (A * B)
      tab <- table(fl[[m[1]]], fl[[m[2]]])
      bal <- length(unique(as.vector(tab))) == 1L &&
        isTRUE(all.equal(n, round(n))) && n >= 2 &&
        nlevels(fl[[intc]]) == A * B
      return(list(type = "crossed", A = A, B = B, n = n, N = N, balanced = bal,
                  grp_A = names(fl)[m[1]], grp_B = names(fl)[m[2]],
                  grp_AB = names(fl)[intc]))
    }
    return(list(type = "unsupported-3factor"))
  }
  list(type = paste0("unsupported-", nf, "factor"))
}

#' Off-catalog random-intercept designs that no validation-study cell covers
#'
#' Maps a `classify_design()` type to the label of its class-c design row in
#' the validation evidence (`.validation_evidence$classes`, option
#' `"design (ci_lmm, pi_lmm)"`). The grids of validation studies 1 and 2 hold only one-way,
#' nested and crossed-with-interaction designs; `data-raw/validation/make_evidence.R`
#' stops if any grid cell maps to a label here. Pure: no `lme4`.
#'
#' @param type A `classify_design()` type: `"crossed-no-interaction"` (two
#'   mutually crossed factors without their interaction), `"unsupported-3factor"`
#'   (three grouping factors that are not two crossed factors with their
#'   interaction, e.g. three-level nesting `(1|a) + (1|a:b) + (1|a:b:c)`), or
#'   `"unsupported-<k>factor"` with `k >= 4`.
#' @return The design label (character), or `NA_character_` for every other
#'   type (including `NA`).
#' @noRd
.unsimulated_design <- function(type) {
  if (length(type) != 1L || is.na(type)) return(NA_character_)
  if (identical(type, "crossed-no-interaction"))
    return("crossed random intercepts without their interaction")
  if (identical(type, "unsupported-3factor"))
    return(paste("three grouping factors, other than two crossed factors with their",
                 "interaction"))
  k <- suppressWarnings(as.integer(sub("^unsupported-([0-9]+)factor$", "\\1", type)))
  if (grepl("^unsupported-[0-9]+factor$", type) && isTRUE(k >= 4L))
    return("four or more grouping factors")
  NA_character_
}

## The fixed-slope time column from the unfitted pieces of a random-intercept
## model: `flist` (the grouping factors), `frame` (the model frame),
## `term_labels` (the fixed-effect term labels) and `n_covars` (the number of
## non-intercept fixed-effect coefficients). The column name when the fixed
## part is one numeric covariate that varies within at least one level of a
## grouping factor, NA otherwise. The logic of .m1_time_name() (dispatch.R),
## kept here, method-pure, so that the study-grid guard of
## data-raw/validation/make_evidence.R applies the same test to the harness's
## designs without fitting them.
.fixed_time_column <- function(flist, frame, term_labels, n_covars) {
  if (n_covars != 1L || length(term_labels) != 1L) return(NA_character_)
  col <- frame[[term_labels]]
  if (is.null(col) || !is.numeric(col) || NCOL(col) != 1L) return(NA_character_)
  varies_within <- any(vapply(flist, function(g)
    any(tapply(col, g, function(v) length(unique(v)) > 1L), na.rm = TRUE), logical(1)))
  if (!varies_within) return(NA_character_)
  term_labels
}

## A random-intercept model with more than one grouping factor and a fixed
## slope (a time column, .fixed_time_column()): nested or crossed random
## intercepts plus a numeric covariate varying within groups. The fixed-slope
## tolerance interval (Montes et al. 2019; the clean-balance routing of
## ti_lmm()) is defined for one grouping factor, and the EMS route has no
## validated cell for these designs: ti_lmm() refuses them
## (reintervals_error_design). Confidence, prediction and new-group-mean
## intervals compute.
.multi_factor_fixed_slope <- function(flist, time_name) {
  !is.na(time_name) && length(flist) > 1L
}

## The class-c design label of a random-intercept model with more than one
## grouping factor and a fixed slope (.multi_factor_fixed_slope()), by its
## classify_design() type: nested and crossed with interaction, the two types
## on which ci_lmm(), pi_lmm() and new_group_mean_lmm() compute; NA for every
## other type (the off-catalog types keep their .unsimulated_design() label).
## make_evidence.R reads these labels for the class rows.
.mffs_design_label <- function(type) {
  if (length(type) != 1L || is.na(type)) return(NA_character_)
  switch(type,
         nested  = "nested random intercepts with a fixed time slope",
         crossed = "crossed random intercepts with their interaction and a fixed time slope",
         NA_character_)
}

## The design as words for error messages: the .unsimulated_design() label
## where there is one, otherwise the classify_design() type.
.design_label <- function(type) {
  lab <- .unsimulated_design(type)
  if (is.na(lab)) "this design" else lab
}

## ---- design classes of the validation studies --------------------------------
## The design class of a fitted model, the key of the covered-design list
## (.validation_evidence$covered_designs, written by
## data-raw/validation/make_evidence.R from the design class of every grid cell
## of steps 13 / 13b). Three parts, joined by " | ":
##   random part   random intercept: the classify_design() type, in words
##                 (the off-catalog types by their .unsimulated_design() label);
##                 random slope: one grouping factor with a correlated or an
##                 independent random intercept and slope in the fixed time
##                 covariate, otherwise "random slope, other structure";
##   fixed part    "intercept only"; "fixed time slope" (.fixed_time_column());
##                 "one within-group covariate" / "one between-group covariate"
##                 (one term, one coefficient, varying / constant within the
##                 levels of every grouping factor); otherwise the number of
##                 terms and coefficients. The intercept is read from the
##                 column space of the fixed-effects model matrix X, not from
##                 the formula: when the constant column lies in the span of X
##                 (rank of cbind(1, X) equal to rank of X; y ~ 0 + f with f a
##                 factor is y ~ 1 + f reparametrized) the fixed part counts as
##                 an intercept plus rank(X) - 1 coefficients, with the kinds
##                 above; only a span without the constant is "no intercept";
##   balance       where the dispatch depends on it: nested and crossed random
##                 intercepts (closed forms or the EMS synthesis:
##                 classify_design()'s flag) and the one-factor fixed slope
##                 (clean balanced or not: .clean_balanced(), the tolerance
##                 interval routing); "" elsewhere.
## The model is never refitted: everything is read from the fit.

## Clean balance of a one-factor fixed-slope design: every lot has at least
## two observations and all lots share the same multiset of time points.
## The predicate of .m1_is_clean_balanced() (dispatch.R).
.clean_balanced <- function(g, tt) {
  g <- factor(g)
  if (any(table(g) < 2L)) return(FALSE)
  tsets <- tapply(tt, g, function(v) paste(sort(v), collapse = ","))
  length(unique(tsets)) == 1L
}

## Pure part: `flist` the grouping factors, `frame` the model frame,
## `term_labels` the fixed-effect term labels, `coef_names` the fixed-effect
## coefficient names, `cnms` the random-effect terms (lme4's cnms), `N` the
## number of observations, `X` the fixed-effects model matrix. Returns
## list(key, random, fixed, balance, label); `label` is the key in words with
## the variable names, for messages.
.design_class <- function(flist, frame, term_labels, coef_names, cnms, N, X) {
  ## the fixed part by the column space of X: an intercept in the span of X
  ## (y ~ 0 + f, f a factor, is y ~ 1 + f reparametrized) counts as an
  ## intercept plus rank(X) - 1 coefficients
  rk <- function(m) qr(m)$rank
  r_x <- rk(X)
  has_int <- ncol(X) > 0L && rk(cbind(1, X)) == r_x
  n_coef <- if (has_int) r_x - 1L else length(setdiff(coef_names, "(Intercept)"))
  tn <- .fixed_time_column(flist, frame, term_labels, n_coef)
  rs <- any(vapply(cnms, function(x) any(x != "(Intercept)"), logical(1)))
  varies_within <- function(col) any(vapply(flist, function(g)
    any(tapply(col, g, function(v) length(unique(v)) > 1L), na.rm = TRUE), logical(1)))
  ## random part
  if (rs) {
    sl <- unique(unlist(lapply(cnms, function(x) setdiff(x, "(Intercept)"))))
    one_lot <- length(flist) == 1L && !is.na(tn) && identical(sl, tn)
    terms_seen <- lapply(cnms, unname)
    random <- if (one_lot && length(cnms) == 1L &&
                    setequal(terms_seen[[1]], c("(Intercept)", tn))) {
      "random intercept and slope, correlated"
    } else if (one_lot && length(cnms) == 2L &&
               setequal(unlist(terms_seen), c("(Intercept)", tn)) &&
               all(lengths(terms_seen) == 1L)) {
      "random intercept and slope, independent"
    } else "random slope, other structure"
    desc <- NULL
  } else {
    desc <- classify_design(flist, N)
    random <- switch(desc$type,
      oneway  = "random intercept, one grouping factor",
      nested  = "random intercept, nested",
      crossed = "random intercept, crossed with interaction",
      ## the off-catalog types: their .unsimulated_design() label
      .unsimulated_design(desc$type))
  }
  ## fixed part
  fixed_kind <- function() {
    if (!has_int) return(list(key = "no intercept", shown = "no intercept"))
    if (n_coef == 0L) return(list(key = "intercept only", shown = "intercept only"))
    if (!is.na(tn)) return(list(key = "fixed time slope",
                                shown = sprintf("a fixed time slope in `%s`", tn)))
    if (n_coef == 1L && length(term_labels) == 1L && !is.null(frame[[term_labels]])) {
      w <- varies_within(frame[[term_labels]])
      return(list(key = if (w) "one within-group covariate" else "one between-group covariate",
                  shown = sprintf("one covariate, `%s`, that %s within groups", term_labels,
                                  if (w) "varies" else "is constant")))
    }
    kinds <- vapply(term_labels, function(t) {
      col <- frame[[t]]
      if (is.null(col) || NCOL(col) != 1L) return("derived")
      if (varies_within(col)) "within-group" else "between-group"
    }, "")
    nt <- sprintf("%d fixed-effect term%s", length(term_labels),
                  if (length(term_labels) == 1L) "" else "s")
    list(key = sprintf("%s (%s), %d coefficients", nt, paste(sort(kinds), collapse = ", "), n_coef),
         shown = sprintf("%s (%s), %d coefficients", nt,
                         paste(sprintf("`%s` %s", term_labels,
                                       c("within-group" = "varies within groups",
                                         "between-group" = "is constant within groups",
                                         derived = "is computed in the formula")[kinds]),
                               collapse = ", "), n_coef))
  }
  fk <- fixed_kind()
  ## balance, where the dispatch depends on it
  balance <- ""
  if (!rs && desc$type %in% c("nested", "crossed"))
    balance <- if (isTRUE(desc$balanced)) "balanced" else "unbalanced"
  if (!rs && desc$type == "oneway" && !is.na(tn))
    balance <- if (.clean_balanced(flist[[1]], as.numeric(frame[[tn]])))
      "clean balanced" else "not clean balanced"
  key <- paste(random, fk$key, balance, sep = " | ")
  ## the key in words
  random_word <- switch(random,
    "random intercept, nested" = "nested random intercepts",
    "random intercept, crossed with interaction" = "crossed random intercepts with their interaction",
    "random slope, other structure" = "random slope with another random-effects structure",
    random)
  balance_word <- switch(balance, "clean balanced" = "all lots at the same time points",
    "not clean balanced" = "lots at different time points or with a single observation", balance)
  fixed_word <- switch(fk$shown, "intercept only" = "no covariates",
                       "no intercept" = "no fixed intercept", paste("with", fk$shown))
  label <- paste(c(random_word, if (nzchar(balance)) balance_word, fixed_word), collapse = ", ")
  list(key = key, random = random, fixed = fk$key, balance = balance, label = label)
}

## The design class of a fitted lmerMod (.design_class()).
.design_class_of <- function(model) {
  .design_class(lme4::getME(model, "flist"), stats::model.frame(model),
                attr(stats::terms(model, fixed.only = TRUE), "term.labels"),
                names(lme4::fixef(model)), lme4::getME(model, "cnms"),
                stats::nobs(model), lme4::getME(model, "X"))
}

## The class-c design row of the validation evidence
## (.validation_evidence$classes, the "design (...)" options) that an uncovered
## design class (.design_class()) falls in; NA for a class that no row
## describes. make_evidence.R writes these rows and checks that each one's
## example class is outside the covered list; tests/testthat/test-design-coverage.R
## checks that every uncovered class it builds has a row. The vector holds the
## rows added with the covered list; the five rows of the design routes that
## warned before it come from .unsimulated_design() and .mffs_design_label().
.uncovered_design_rows <- c(
  N1 = "random intercept, one grouping factor, with more than one fixed coefficient besides the intercept (for example two covariates)",
  N2 = "nested random intercepts with a covariate that is constant within the levels of both factors",
  N3 = "nested random intercepts, or crossed ones with their interaction, with more than one fixed coefficient besides the intercept",
  N4 = "crossed random intercepts with their interaction, unbalanced, with a covariate that varies within groups",
  N5 = "random slope with any structure other than one grouping factor whose random intercept and slope use the only fixed covariate (for example with a random intercept of another factor)",
  N6 = "fixed effects without an intercept (for example y ~ 0 + x with x numeric)")
.uncovered_design_row <- function(dc) {
  r <- dc$random; f <- dc$fixed; b <- dc$balance
  multi <- grepl("coefficients$", f)
  offcat <- vapply(c("crossed-no-interaction", "unsupported-3factor", "unsupported-4factor"),
                   .unsimulated_design, "")
  if (r %in% offcat) return(r)
  if (r == "random slope, other structure") return(unname(.uncovered_design_rows["N5"]))
  if (f == "no intercept") return(unname(.uncovered_design_rows["N6"]))
  nested <- r == "random intercept, nested"
  crossed <- r == "random intercept, crossed with interaction"
  if (f == "fixed time slope" && nested) return(.mffs_design_label("nested"))
  if (f == "fixed time slope" && crossed) return(.mffs_design_label("crossed"))
  if (r == "random intercept, one grouping factor" && multi)
    return(unname(.uncovered_design_rows["N1"]))
  if (nested && f == "one between-group covariate") return(unname(.uncovered_design_rows["N2"]))
  if ((nested || crossed) && multi) return(unname(.uncovered_design_rows["N3"]))
  if (crossed && f == "one within-group covariate" && b == "unbalanced")
    return(unname(.uncovered_design_rows["N4"]))
  NA_character_
}

## Target selector a_i: observable = all ones; true_value zeroes the residual.
.target_coefs <- function(components, target) {
  a <- stats::setNames(rep(1, length(components)), names(components))
  if (identical(target, "true_value")) a[["Residual"]] <- 0
  a
}

## Dispatch to the per-design EMS adapter. Returns list(ems, coefs, note);
## ems is NULL (with an explanatory note) outside the closed-form catalog:
## off-catalog designs (crossed without interaction, or four or more grouping
## factors), or an
## unbalanced nested / crossed design called without its cell-count table
## (balanced designs use the closed forms; unbalanced ones the EMS synthesis).
.design_components <- function(desc, components, target, counts = NULL) {
  unbal <- function(design) {
    if (is.null(counts)) return(NULL)                     # need the cell-count table
    ems_unbalanced(desc, components, target, counts, design)
  }
  built <- switch(
    desc$type,
    oneway  = ems_oneway(desc, components, target),        # balanced AND unbalanced (n0)
    nested  = if (isTRUE(desc$balanced)) ems_nested(desc, components, target) else unbal("nested"),
    crossed = if (isTRUE(desc$balanced)) ems_crossed(desc, components, target) else unbal("crossed"),
    NULL
  )
  if (is.null(built)) {
    note <- paste0("Design '", desc$type,
                   "' has no closed-form EMS decomposition; ems = NULL.")
    return(list(ems = NULL, coefs = .target_coefs(components, target), note = note))
  }
  c(built, list(note = NULL))
}
