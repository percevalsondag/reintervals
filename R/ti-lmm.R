#' Tolerance interval for a linear mixed model (dispatched by design)
#'
#' The beta-content / gamma-confidence tolerance interval of Francq, Lin & Hoyer
#' (2019, Eq. 26), dispatched by the detected random structure (one random
#' factor; two nested or two crossed random factors), balanced or unbalanced
#' (unbalanced nested/crossed via EMS synthesis). Designs outside that
#' closed-form catalog signal an error; use `intervals_lmm()` for the
#' prediction interval there.
#'
#' This is a thin wrapper: it reaches `lme4` only through `vc_extract()`'s
#' internals and delegates the arithmetic to the method-pure `ti_francq()`.
#'
#' @param model An `lmerMod` fit (random intercepts only; random slopes are
#'   rejected).
#' @param newdata Row(s) giving the fixed-effect combination(s). Defaults to the
#'   first model-frame row.
#' @param level Content level (`beta`, the proportion of the population covered).
#'   Default 0.95.
#' @param conf Confidence level (`gamma`). Default 0.95.
#' @param target `"observable"` (default; future-value variance = all
#'   components). `"true_value"` (between-level only) is **not supported for the
#'   tolerance interval for any design** and is rejected; the prediction
#'   interval does support it.
#'
#' @return A data frame with the `newdata` predictor columns plus `type = "TI"`,
#'   `estimate`, `lower`, `upper`, `level`, `conf`. `attr(., "design")` is the
#'   detected structure, `attr(., "balanced")` the balance flag,
#'   and `attr(., "singular")` whether `lme4::isSingular()` flags the fit.
#'
#' @seealso `intervals_lmm()` for CI/PI; `ti_francq()`.
#' @references Francq BG, Lin D, Hoyer W (2019). Confidence, prediction, and
#'   tolerance in linear mixed models. *Statistics in Medicine* 38(30):5603-5622.
#'   \doi{10.1002/sim.8386}
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
#' ti_lmm(fm, newdata = data.frame(Days = 0), P = 0.99)
#' @keywords internal
#' @noRd
.ti_ems <- function(model, newdata = NULL, level = 0.95, conf = 0.95,
                    target = c("observable", "true_value"),
                    sides = c("two.sided", "lower", "upper")) {
  sides <- match.arg(sides)
  if (!inherits(model, "lmerMod")) {
    .abort("`model` must be a fitted `lmerMod` (an lmer fit).",
           class = "reintervals_error_input")
  }
  target <- match.arg(target)
  if (target == "true_value") {
    .abort("The true_value (between-level only) tolerance interval is not ",
           "supported for any design; only `target = \"observable\"` is ",
           "implemented. The prediction interval (intervals_lmm / pi_newobs) ",
           "does support true_value.", class = "reintervals_error_unsupported")
  }
  .assert_random_intercepts(model)
  desc <- .design_of(model)
  comps <- .var_components(model)
  dc <- .design_components_fit(model, desc, comps, target)   # fixed-effect-adjusted stratum df
  if (is.null(dc$ems)) {
    .abort(sprintf("Tolerance intervals are not available for this design (%s): no closed-form variance decomposition. Confidence and prediction intervals are available for this model. No validation-study cell covers this design; see vignette(\"validation-summary\").", .design_label(desc$type)),
           class = "reintervals_error_design")
  }
  fx <- .fixed(model, newdata)
  singular <- .is_singular(model)
  nr <- nrow(fx$L)

  bounds <- function(i) {
    comp <- re_components(
      components = comps, dfs = c(pi = Inf),     # df unused by ti_francq (normal-based)
      mean = fx$fit[i], var_mean = fx$var_fix[i],
      coefs = dc$coefs, ems = dc$ems, target = target, design = desc$type
    )
    ti <- ti_francq(comp, content = level, conf = conf,
                    sides = if (sides == "two.sided") "two" else sides)
    list(lower = ti$lower, upper = ti$upper, mls_bound = attr(ti, "mls_bound"))
  }
  bm <- lapply(seq_len(nr), bounds)

  out <- cbind(fx$newdata, data.frame(
    type = "TI", estimate = fx$fit,
    lower = vapply(bm, `[[`, numeric(1), "lower"),
    upper = vapply(bm, `[[`, numeric(1), "upper"),
    level = level, conf = conf, sides = sides,
    mls_bound = vapply(bm, `[[`, character(1), "mls_bound"),
    stringsAsFactors = FALSE
  ), row.names = NULL)
  attr(out, "design") <- desc$type
  attr(out, "balanced") <- isTRUE(desc$balanced)
  attr(out, "singular") <- singular

  if (is.na(singular)) {
    .warn("The singularity check (lme4::isSingular) failed for this fit; it is ",
          "treated as singular: the tolerance interval may reflect a ",
          "near-degenerate model.", class = "reintervals_warning_singular")
  } else if (singular) {
    .warn("Singular fit: a variance component is at the boundary (zero); the ",
          "tolerance interval reflects a near-degenerate model.",
          class = "reintervals_warning_singular")
  }
  out
}
