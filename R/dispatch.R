# =============================================================================
# Top-level tolerance-interval dispatch. The classifier routes from the fitted
# model's random structure, its fixed-effect structure, the requested target,
# and the flag:
#
#   * any random slope present -> GPQ (Oliva-Aviles & Hauser 2025), for both
#     targets (future observation, batch mean), every side, singular or not.
#     The REML closed-form MLS interval (`reml-mls`) was removed in 1.0.0, and
#     the phase-0 study validated one-sided GPQ at M = 20000 in the regime that had
#     motivated the closed-form default (outcome A, simstudy 517e19f).
#
#   * random intercept + a single fixed slope:
#       - balanced -> EMS engine: exact, paper-anchored.
#       - single-observation / release-only lots, or staggered / unbalanced
#         entry -> the Montes ANOVA/MLS closed form. The EMS path drifts ~2.4%
#         anti-conservative against the Montes oracle on single-obs lots (REML
#         precision-weighting down-weights them); the output therefore changes
#         discontinuously at this boundary by design.
#
#   * intercept-only fixed part with exactly ONE random-intercept factor (one-way)
#     -> the Hoffman-Kringle (2005) one-way interval, i.e. the slope-free branch
#     of the anova-mls core, balanced or not. method = "ems-mls" (Francq 2019)
#     stays available; the two coincide on balanced non-singular data.
#
#   * any other random-intercept model, no fixed slope (one-way with covariates /
#     nested / crossed) -> EMS engine.
#
#   * method = "gpq" on a random-intercept model (never chosen by "auto"; step
#     13b, validated with limitations) -> the GPQ engine on the random-intercept members of the
#     Oliva-Aviles & Hauser class (one random factor, W = (X0, Z) full rank),
#     both targets; the only route with over = "group_mean" for these models.
#
# Each engine keeps its own singular guard (they do different jobs; not unified):
#   * EMS path  -> reintervals' Hessian -> stratum containment df guard (the
#     PI-width guard pinned by test-singular-guard.R).
#   * slope path -> the tolerance interval is GPQ, which has no df to fall back
#     on; the slope CI / PI / new-group mean keep the guard carried by
#     vfun_extract (its own Satterthwaite -> containment df fallback +
#     singular/boundary flags).
#
# The df fallback is also not shared: the EMS fallback (.ddf_containment,
# vc-extract.R) and the slope fallback (.vfun_df_containment, vfun-extract.R)
# are distinct functions validated against distinct oracles.
#
# The EMS random-slope stop() in vc-extract.R (.assert_random_intercepts) is the
# guard for anyone calling vc_extract / the EMS engine directly on a random-slope
# model; this dispatcher routes random-slope models to the slope path before they
# reach it.
# =============================================================================

## TRUE iff any random-effect term is a non-intercept (a random slope). Uses the
## fitted model's component-name structure, not a guess. Random-intercept
## designs (one-way / nested / crossed intercepts) are all FALSE -> EMS.
.has_random_slope <- function(model) {
  cnms <- lme4::getME(model, "cnms")
  any(vapply(cnms, function(terms) any(terms != "(Intercept)"), logical(1)))
}

## Slope-design tag from the random structure (one random-effect term ->
## correlated random slope; two terms -> independent). Labels slope-path rows.
.slope_design <- function(model) {
  if (length(lme4::getME(model, "cnms")) == 1L) "random_slope_correlated"
  else "random_slope_independent"
}

## Raw (y, time, batch) pulled off the fit, for the engines that take vectors
## (.gpq_core, .montes_core) rather than a re-parsed fit.
.model_yts <- function(model, time_name) {
  group_name <- names(lme4::getME(model, "cnms"))[1]
  mf <- stats::model.frame(model)
  list(
    y     = as.numeric(lme4::getME(model, "y")),
    time  = as.numeric(mf[[time_name]]),
    batch = factor(mf[[group_name]])
  )
}

## Fixed-slope "clean balanced" predicate. A design is clean
## balanced iff every lot has >= 2 observations AND all lots share the same
## multiset of time points. Single-observation (release-only) lots, or staggered
## / unbalanced entry, make it FALSE -> route to .montes_core.
.m1_is_clean_balanced <- function(model, time_name) {
  group_name <- names(lme4::getME(model, "cnms"))[1]
  mf <- stats::model.frame(model)
  ## single-obs / release-only lots, or unequal time grids -> FALSE
  .clean_balanced(mf[[group_name]], as.numeric(mf[[time_name]]))
}

## The fixed-slope (M1) time column, or NA if the fixed part is not a single
## numeric time covariate. Maps the one non-intercept fixed TERM to its
## model-frame column via the terms object (not the coefficient name, which for
## a factor / logical is e.g. "grpB" / "flagTRUE" and names no column), and
## requires that column to be numeric. A 2-level factor or a logical covariate
## also yields one non-intercept coefficient but is NOT a time design -> NA,
## and the model follows the EMS path. The column must also VARY WITHIN at
## least one level of a grouping factor: a covariate constant within every
## level (a between-group covariate, e.g. y ~ z + (1 | g)) carries no
## within-lot slope information, is not a time design -> NA, EMS path.
## The test itself is .fixed_time_column() (design-detect.R). It accepts any
## number of grouping factors: the coverage verbs' newdata guard and
## extrapolation warning use it on nested and crossed fixed-slope models too.
## ti_lmm() refuses the multi-factor fixed-slope designs up front
## (.multi_factor_fixed_slope()).
.m1_time_name <- function(model) {
  covars <- setdiff(names(lme4::fixef(model)), "(Intercept)")
  .fixed_time_column(lme4::getME(model, "flist"), stats::model.frame(model),
                     attr(stats::terms(model, fixed.only = TRUE), "term.labels"),
                     length(covars))
}

## TI ROUTING predicate: a fixed-slope model (no random slope, one numeric
## covariate varying within lots; see .m1_time_name) that is NOT clean balanced
## (single-observation lots, or staggered / unequal time grids). ti_lmm routes
## its tolerance interval to the Montes ANOVA closed form (anova-mls).
.m1_not_clean_balanced <- function(model) {
  if (.has_random_slope(model)) return(FALSE)
  time_name <- .m1_time_name(model)
  if (is.na(time_name)) return(FALSE)
  !.m1_is_clean_balanced(model, time_name)
}

## CI / PI WARNING predicate: a fixed-slope model with AT LEAST ONE
## single-observation lot. Narrower than the routing predicate: the validation
## study found the EMS CI / PI mildly anti-conservative on single-observation
## designs (E4) but not on staggered designs whose lots all have >= 2
## observations (V2, worst cell 0.943). Separate from the routing predicate on
## purpose: the TI stays on anova-mls for every non-clean-balanced design.
.m1_has_single_obs_lot <- function(model) {
  if (.has_random_slope(model)) return(FALSE)
  if (is.na(.m1_time_name(model))) return(FALSE)
  any(table(lme4::getME(model, "flist")[[1]]) < 2L)
}

## The Hoffman-Kringle one-way detector: no random slope, an intercept-only
## fixed part (no covariates), and exactly one random-intercept grouping factor.
.is_oneway_intercept_only <- function(model) {
  if (.has_random_slope(model)) return(FALSE)
  identical(names(lme4::fixef(model)), "(Intercept)") &&
    length(lme4::getME(model, "cnms")) == 1L
}

## Normalize .gpq_core output to the slope-path row schema (the cross-engine
## output contract is handled at the unify step), with the per-row
## limitation_flag and its note (.note_gpq_limitation, once per call per
## flag). `boundary` is NA: the GPQ
## method has no fitted-boundary notion (frac_boundary is an internal MC
## diagnostic, reported in the diagnostics).
.gpq_rows <- function(g, design, sides = NULL, singular, route = "rs", blocks = "G5") {
  sides_v <- if ("sides" %in% names(g)) g$sides else rep_len(sides, nrow(g))
  out <- data.frame(
    time = g$time, type = "TI", estimate = g$estimate,
    lower = g$lower, upper = g$upper,
    content = g$content, conf = g$conf, df = g$df_resid,
    sides = sides_v,
    design = design, method = "gpq",
    singular = singular, boundary = NA,
    ## GPQ audit fields carried through (-> attr(.,"diagnostics") at unify)
    tau2_med = g$tau2_med, s2e_med = g$s2e_med, frac_boundary = g$frac_boundary,
    n_na_draws = g$n_na_draws,
    mc_se_lower = g$mc_se_lower, mc_se_upper = g$mc_se_upper,
    K = g$K, df_resid = g$df_resid, phi1 = g$phi1, c_resid = g$c_resid,
    gpq_two_sided = g$gpq_two_sided,
    construction = ifelse(sides_v == "two.sided", paste0("gpq-", g$gpq_two_sided), "gpq"),
    limitation_flag = .gpq_limitation_flag(g$conf, sides_v, g$c_resid, route = route,
                                           two_sided = g$gpq_two_sided),
    stringsAsFactors = FALSE
  )
  ## per-call (not per-row) Monte-Carlo provenance
  for (a in c("gpq_seed", "rng_kind", "mc_sections")) attr(out, a) <- attr(g, a)
  two <- sides_v == "two.sided"
  .note_gpq_limitation(out$limitation_flag, sides_v, g$conf, g$c_resid,
                       two_sided = if (any(two)) g$gpq_two_sided[two][1] else "approx",
                       route = route)
  ## the random-slope route's failing cells that no sign identifies (two-sided
  ## group mean, numbers$unflagged): class b on every such row of the block
  if (route == "rs") {
    tgt <- ifelse(g$c_resid == 0, "group_mean", "observation")
    .note_unflagged("gpq_rs:two_sided", blocks, unique(tgt),
                    rows = function(sd, lg, tg) sides_v == sd & .level_group(g$conf) == lg & tgt == tg)
  }
  out
}

## The per-row limitation flags of the GPQ rows and their notes are in
## validation-policy.R (.gpq_limitation_flag, .note_gpq_limitation), from the
## validation evidence.

## Random-slope tolerance interval: GPQ at every requested time point, for
## both targets and all sides (one .gpq_core call over all t0). `forced` is TRUE
## when the user passed method = "gpq"; it only sets route_reason.
##
## route_reason now has two values: "auto" (the dispatcher chose GPQ, which it
## always does for a random slope) and "method" (method = "gpq" was passed).
## The 0.2.0 values ("none", "singular", "df_unavailable", "group_mean_target")
## described why the closed form was or was not used; with the closed form
## gone there is no per-t0 or per-fit choice left to report. The field is kept
## so code reading attr(., "diagnostics")$route_reason still finds it.
.ti_slope_path <- function(model, newdata, content, conf, target, sides,
                           forced, seed, M, two_sided = "approx") {
  fe <- lme4::fixef(model)
  time_var <- setdiff(names(fe), "(Intercept)")
  if (length(time_var) != 1L) {
    .abort("Intervals for a random-slope model need exactly one fixed covariate, a continuous ",
           "one (for example ~ 1 + time). This model has a different fixed part, so no ",
           "interval is returned.",
           class = "reintervals_error_unsupported")
  }
  t0s <- if (is.null(newdata)) stats::model.frame(model)[[time_var]][1] else
    newdata[[time_var]]
  if (is.null(t0s) || !length(t0s)) {
    .abort("`newdata` has no column '", time_var, "', so the evaluation time is unknown. Add a ",
           "numeric column '", time_var, "' with the time point(s) at which the interval is wanted.",
           class = "reintervals_error_input")
  }

  singular <- .is_singular(model)   # NA when the check failed
  yts <- .model_yts(model, time_var)
  c_resid <- if (target == "observable") 1 else 0       # future-obs vs batch-mean
  g <- .gpq_core(yts$y, yts$time, yts$batch, t0 = t0s,
                 content = content, conf = conf, sides = sides,
                 c_resid = c_resid, M = M, seed = seed, two_sided = two_sided)
  out <- .gpq_rows(g, design = .slope_design(model), sides = sides,
                   singular = singular, blocks = .design_blocks_of(model))
  .note_M(M)
  rownames(out) <- NULL
  attr(out, "M") <- as.integer(M)
  out$route_reason <- if (forced) "method" else "auto"
  out
}

## ---- GPQ on a random-intercept model (method = "gpq"; step 13b) -------------
## The random-intercept sub-class of Oliva-Aviles & Hauser (2025), their
## sections 4.1 (one-way; = Liao, Lin & Iyer 2005) and 4.3 (random intercept,
## fixed slope): one grouping factor with a random intercept only; X0 = the
## fixed-effect columns other than the intercept (condition (a) then holds with
## X_Z = the intercept column, A = 1); W = (X0, Z) of full column rank
## (condition (b), checked in .gpq_prepare_ri). Returns NULL when eligible, else
## the reason (an error message).
.gpq_ri_ineligible <- function(model) {
  cnms <- lme4::getME(model, "cnms")
  if (length(cnms) != 1L || !identical(unname(cnms[[1]]), "(Intercept)")) {
    return(sprintf(paste0("method = \"gpq\" is not available for this model. The method of ",
                          "Oliva-Aviles & Hauser (2025) needs a single random factor, and ",
                          "this model has %d random-effect terms. Use method = \"auto\"."),
                   length(cnms)))
  }
  w <- stats::weights(model)
  if (!is.null(w) && any(abs(w - 1) > 0)) {
    return(paste0("method = \"gpq\" is not available for a model fitted with weights, ",
                  "because the method assumes the same residual variance for every ",
                  "observation. Refit without weights, or use method = \"auto\"."))
  }
  NULL
}

## The random-intercept GPQ tolerance interval at the newdata rows, every
## (P, conf, sides) combination on one draw set. target "observable" ->
## c_resid = 1 (over = "observation"); "true_value" -> c_resid = 0
## (over = "group_mean", the lot-mean distribution).
.ti_ri_gpq_path <- function(model, newdata, content, conf, target, sides, seed, M,
                            two_sided = "approx") {
  why <- .gpq_ri_ineligible(model)
  if (!is.null(why)) .abort(why, class = "reintervals_error_method")
  X  <- lme4::getME(model, "X")
  X0 <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  y  <- as.numeric(lme4::getME(model, "y"))
  off <- model@resp$offset
  if (length(off) == length(y)) y <- y - off
  pre <- .gpq_prepare_ri(y, X0, lme4::getME(model, "flist")[[1]])
  fx <- .fixed(model, newdata)
  L0 <- fx$L[, colnames(X0), drop = FALSE]
  pts <- lapply(seq_len(nrow(L0)), function(i) as.numeric(L0[i, ]))
  c_resid <- if (target == "observable") 1 else 0
  g <- .gpq_run(pre, pts, content = content, conf = conf, sides = sides,
                c_resid = c_resid, M = M, seed = seed, two_sided = two_sided)
  rows <- .gpq_rows(g, design = .model_class(model), singular = .is_singular(model),
                    route = "ri")
  rows$time <- NULL
  nd <- fx$newdata[rep(seq_len(nrow(L0)), length.out = nrow(rows)), , drop = FALSE]
  out <- cbind(nd, rows); rownames(out) <- NULL
  for (a in c("gpq_seed", "rng_kind", "mc_sections")) attr(out, a) <- attr(g, a)
  attr(out, "M") <- as.integer(M)
  out$route_reason <- "method"
  .note_M(M)
  out
}

## method = "reml-mls" (the random-slope REML closed-form MLS tolerance
## interval) was removed in 1.0.0.
.reml_mls_defunct <- function() {
  .abort("method = \"reml-mls\" is not available. For random-slope models use ",
         "method = \"auto\" or method = \"gpq\", the generalized pivotal quantity interval ",
         "of Oliva-Aviles & Hauser (2025). For other models use method = \"auto\".",
         class = "reintervals_error_defunct")
}

## Fixed-slope single-obs / staggered route -> the Montes ANOVA/MLS closed form.
.ti_m1_montes_path <- function(model, newdata, content, conf, sides, time_name) {
  yts <- .model_yts(model, time_name)
  t0s <- if (is.null(newdata)) yts$time[1] else newdata[[time_name]]
  if (is.null(t0s) || !length(t0s)) {
    .abort("`newdata` has no column '", time_name, "', so the evaluation time is unknown. Add a ",
           "numeric column '", time_name, "' with the time point(s) at which the interval is wanted.",
           class = "reintervals_error_input")
  }
  .montes_core(yts$y, yts$time, yts$batch, t0 = t0s,
               content = content, conf = conf, sides = sides)
}

## ti_lmm()'s refusal of a random-intercept model with more than one grouping
## factor and a fixed slope (reintervals_error_design), in the words of the
## off-catalog tolerance-interval error.
.refuse_multi_factor_fixed_slope <- function(model) {
  flist <- lme4::getME(model, "flist")
  tn <- .m1_time_name(model)
  if (!.multi_factor_fixed_slope(flist, tn)) return(invisible(NULL))
  type <- classify_design(flist, stats::nobs(model))$type
  lab <- if (type %in% c("nested", "crossed")) .mffs_design_label(type)
         else paste0(.design_label(type), ", with a fixed time slope")
  ## the new-group-mean interval needs the closed-form catalog (nested, crossed)
  avail <- if (type %in% c("nested", "crossed"))
    "ci_lmm(), pi_lmm() and new_group_mean_lmm()"
  else "ci_lmm() and pi_lmm()"
  .abort(sprintf(paste0("Tolerance intervals are not available for this design (%s in ",
                        "`%s`): the method needs a single grouping factor. ",
                        "%s accept this model, but the validation studies did not include ",
                        "it. Details: vignette(\"validation-summary\")."), lab, tn, avail),
         class = "reintervals_error_design")
}

#' Tolerance interval for a linear mixed model
#'
#' One of the four interval verbs. The method depends on the random and fixed
#' effects of the fitted model and on the tolerance target (`over`). The validation
#' class of each method is in `vignette("validation-summary")`. The methods are:
#'
#' * **Random slope.** The generalized-pivotal-quantity (GPQ) interval of
#'   Oliva-Aviles & Hauser (2025), for both targets (`over = "observation"` and
#'   `"group_mean"`), two-sided and one-sided, on every fit (singular included);
#'   the two-sided `gpq_two_sided = "content"` limit adapts Algorithm 2 of
#'   Chen & van der Vaart (2022) to the GPQ draws (see
#'   [lmm_interval_control()]).
#'   It is a Monte-Carlo interval: set `lmm_interval_control(seed = )` for
#'   reproducibility (see Details); the default `M = 20000` is the size used
#'   in the validation studies. `attr(., "diagnostics")$route_reason` is `"auto"`, or
#'   `"method"` when `method = "gpq"` was passed. `method = "reml-mls"` is defunct
#'   and signals an error of class `reintervals_error_defunct`.
#' * **Random intercept + fixed slope.** Clean balanced -> EMS engine; single-
#'   observation / staggered / unbalanced -> the Montes ANOVA/MLS closed form.
#' * **Intercept-only one-way** (`y ~ 1 + (1 | g)`, one grouping factor, no
#'   covariates), balanced or not -> the Hoffman & Kringle (2005) closed form
#'   (`"anova-mls"`). `method = "ems-mls"` gives the Francq et
#'   al. (2019) interval instead; the two coincide on balanced data with a
#'   non-singular fit and differ on singular or unbalanced data.
#' * **Any other random-intercept model, no fixed slope** (one-way with
#'   covariates, nested, crossed) -> EMS engine.
#' * **`method = "gpq"` on a random-intercept model** (never chosen by
#'   `"auto"`; `r .class_word("method (ti_lmm)", "gpq (random intercept)")`,
#'   validation study 2: for single observations it met the validation criteria with
#'   `gpq_two_sided = "content"`, and one-sided with the default `"approx"`; the
#'   coverage of the two-sided `"approx"` interval and of the group-mean target was
#'   too low in some designs, see the known limitations below). The same GPQ
#'   engine, on the random-intercept members of the Oliva-Aviles & Hauser
#'   (2025) class (their sections 4.1 and 4.3; the two-sided
#'   `gpq_two_sided = "content"` limit adapts Algorithm 2 of Chen & van der
#'   Vaart (2022) to the GPQ draws); on the
#'   one-way model its
#'   pivots are those of Liao, Lin & Iyer (2005). Eligible fits: exactly one
#'   grouping factor with a random intercept only (`(1 | g)`); any fixed
#'   effects (time, covariates, factors), provided the columns other than
#'   the intercept, `X0`, together with the lot indicators `Z` form a matrix
#'   `W = (X0, Z)` of full column rank (the paper's conditions (a) and (b);
#'   a covariate constant within every lot fails it); no prior weights; and
#'   a positive residual df `n - q - K` (`q` = number of columns of `X0`, `K`
#'   = number of lots). Single-observation lots are allowed. Other designs
#'   (two or more random factors: nested, crossed) signal
#'   `reintervals_error_method`; a non-positive residual df signals
#'   `reintervals_error_residual_df`. Both targets are available:
#'   `over = "observation"` (content distribution `N(theta, tau2 + s2e)`) and
#'   `over = "group_mean"` (`N(theta, tau2)`, the distribution of lot means;
#'   for a random-intercept model this target exists only with
#'   `method = "gpq"`). The rows carry `method = "gpq"` and the GPQ
#'   diagnostics (`gpq_seed`, `rng_kind`, `mc_se_lower`, `mc_se_upper`, `M`,
#'   `n_na_draws`, ...). The GPQ carries the uncertainty of the predicted
#'   mean through its pivots, where the closed forms use a variance term.
#'
#' For slope models the between-group variance `V_G(t0)` is quadratic in the
#' time covariate, so evaluating at a `t0` outside the observed time range is
#' an extrapolation of that quadratic. The interval is still computed, but every
#' verb ([ti_lmm()], [ci_lmm()], [pi_lmm()], [new_group_mean_lmm()],
#' [lmm_predict()]) and the raw engines [ti_gpq_raw()] and [ti_anova_raw()] signal
#' one warning of class `reintervals_warning_extrapolation` per call when any
#' requested `t0` lies outside the observed time range, naming those `t0` values
#' and the range: the interval assumes the linear (fixed-slope) model, or the
#' quadratic-in-`t0` between-group variance (random slope), holds beyond the
#' data. For slope models `newdata` must contain the time variable as a numeric,
#' finite, non-missing column (otherwise an error of class
#' `reintervals_error_input` naming the variable); other columns are ignored.
#'
#' @details
#' **Monte-Carlo (GPQ) intervals.** Within one call, the GPQ pivot draws are
#' generated once and reused for every time point in `newdata` and for both
#' limits (common random numbers): for a given seed and `M`, the limits at a
#' time point are identical whatever other time points are requested, and in
#' any order. The seed used is in `attr(., "diagnostics")$gpq_seed` and the
#' RNG kind in `$rng_kind`; passing
#' `control = lmm_interval_control(seed = <gpq_seed>, M = <same M>)` under the
#' same RNG kind reproduces the interval exactly (with `seed = NULL`, one seed
#' is drawn from the caller's RNG stream, so `set.seed()` before the call also
#' reproduces it; see [lmm_interval_control()]). The diagnostics also carry the
#' Monte-Carlo standard error of each limit, `mc_se_lower` and `mc_se_upper`
#' (`NA` on the infinite side of a one-sided interval), computed by MC
#' sections (`mc_sections = 20` consecutive groups of draws; the standard
#' error is the standard deviation of the 20 section limits over
#' `sqrt(20)`). The MC SE is the run-to-run jitter of the Monte-Carlo
#' computation, not statistical uncertainty: a limit within approximately 2 MC
#' SE of a specification limit has a seed-dependent pass/fail.
#'
#' **Vectorised calls.** `P`, `level` (or `alpha`) and `sides` accept vectors;
#' the result is their full cross product with the time points (see Value).
#' With the GPQ one call draws the pivots once and solves for the
#' between-lot variance once per time point, then evaluates every content,
#' confidence and side on those same draws, each row with its own Monte-Carlo
#' SE. With an explicit `seed`, each row is identical to the scalar call with
#' that `P`, `level` and `sides`. With `seed = NULL` a vectorised call draws
#' one seed (one draw set) for all its rows, whereas separate scalar calls each
#' draw their own seed, so the equality holds only with an explicit seed. The
#' closed-form engines compute each combination with their scalar code.
#' Warnings are signaled once per call (validation notices at most once per
#' session; see section "Validation classes" in [lmm_interval_control()]).
#' Every GPQ row (random slope and random intercept, the GPQ new-group mean and
#' [ti_gpq_raw()]) reports the number of draws `M`
#' in the diagnostics.
#'
#' On a random-slope model the GPQ requires
#' every lot to have at least two distinct time points and otherwise signals
#' an error of class `reintervals_error_time_points` (the random-intercept GPQ
#' has no such requirement). The GPQ interval works
#' from the per-lot OLS fits of the raw data and ignores the fitted
#' random-effects structure: on an independent (`||`) random-slope fit it is the
#' same as on the correlated (unstructured) fit of the same data.
#'
#' @section Pairs of content and confidence:
#' The validation studies ran tolerance intervals at these pairs of content `P`
#' and confidence `level`: `r .tested_pairs_text()`. At any other pair the
#' interval is computed in the same way, but its rows are class c, for every
#' method, side and target, with one `reintervals_validation_message` per session
#' for each function and pair (`option = "P and level"`; the condition carries
#' `P`, `level` and the `tested_pairs`).
#' `options(reintervals.validation_messages = FALSE)` silences the message only.
#' [ti_anova_raw()] and [ti_gpq_raw()] follow the same rule. The classes in the
#' next sections are those at the studied pairs.
#'
#' @section Known limitation (GPQ limits):
#' GPQ tolerance-interval rows record `attr(., "diagnostics")$limitation_flag`;
#' at a studied pair the flagged rows are class b in `validation_class`, and
#' `attr(., "validation_notes")` names the designs with low coverage for each flag
#' and the lowest coverage (the interval is unchanged). The class of a default is
#' not signaled; `method = "gpq"` on a random-intercept model, which is not a
#' default, signals one `reintervals_validation_warning` per session.
#' The flags are set only for the side, target and confidence
#' where the validation studies found low coverage. At a pair that was not
#' studied, a confidence below 0.95 takes the flags of 0.90, any other those of
#' 0.95, and the row is class c:
#' * random-slope models and [ti_gpq_raw()], one-sided rows (validation study 1):
#'   `"gpq_one_sided_lowconf"` (confidence 0.90, either target),
#'   `"gpq_one_sided_group_mean"` (confidence 0.95,
#'   `over = "group_mean"`, `c_resid = 0` in [ti_gpq_raw()]) and
#'   `"gpq_one_sided_observation"` (confidence 0.95, observation
#'   target: the upper limit only); lowest coverage
#'   `r .warn_text_example("gpq_rs")`. `r .gpq_rs_two_sided_text(end = "")`;
#' * random-intercept models (`method = "gpq"`, validation study 2):
#'   `"gpq_ri_group_mean"` (`over = "group_mean"`, every side, both
#'   `gpq_two_sided` values; the one-way design was tested with two
#'   observations per group) and `"gpq_ri_observation"` (two-sided
#'   `gpq_two_sided = "approx"`, observation target, on fixed-slope designs;
#'   `"content"` passes there). The one-sided observation-target limits had no low
#'   coverage in validation study 2 and carry no flag.
#'
#' Rows outside these cases have `limitation_flag = NA`.
#'
#' @section Where low coverage cannot be detected from the data:
#' In a few designs a default tolerance interval had low coverage in the
#' validation studies, and nothing in the data shows whether a given fit is
#' concerned, because that depends on the true variances. Every row of the
#' default in these designs is class b, for the side, target and confidence
#' concerned. A validation note says why, and no warning is given. The
#' intervals are:
#' * the two-sided interval for a fixed time slope with unbalanced lots
#'   (`anova-mls`);
#' * the two-sided interval for nested grouping factors with a covariate that
#'   varies within groups (`ems-mls`);
#' * the two-sided random-slope GPQ interval with `over = "group_mean"` at
#'   confidence 0.95 (also [ti_gpq_raw()] with `c_resid = 0`).
#'
#' In all other designs a default is class b only where the call or the fit
#' shows that low coverage was found. See `vignette("validation-summary")`,
#' section "Where low coverage cannot be detected from the data".
#'
#' @section Known limitation (two-sided MLS tolerance interval under extrapolation):
#' On random-intercept models the two-sided `ems-mls` and `anova-mls`
#' intervals (auto or forced) can have low coverage at an evaluation point beyond
#' the observed range of the time covariate (or of another numeric
#' covariate), typically with a small between-lot variance. When some
#' evaluation point lies beyond the observed range of a numeric covariate,
#' the two-sided rows there are class b, and the note (`limitation =
#' "ti_mls_extrapolation"`, not signaled for the default) gives
#' the coverage of the default in the designs of validation study 2 with low
#' coverage (`r .warn_text_example("ti_auto")`) and names `method = "gpq"` with
#' `lmm_interval_control(gpq_two_sided = "content")` as validated for this
#' case, and `reroute = TRUE` as available but not validated. A forced engine that
#' `"auto"` would not use
#' (`method = "ems-mls"` on a one-way or non-clean-balanced fixed-slope
#' model, `method = "anova-mls"` on a clean balanced one) is not a default: its
#' two-sided rows are class b
#' (`r .units_text("method (ti_lmm)", "forced ems-mls")` for each forced
#' engine) and its one-sided rows class c (never simulated), each with one
#' `reintervals_validation_warning` per session.
#' Every two-sided row of these intervals reports in `attr(., "diagnostics")`:
#' * `ti_R`, the variance of the predicted mean at the evaluation point over
#'   the estimated total variance: on `ems-mls` rows
#'   `var_mean / sigma2_t` (`var_mean = x0' V x0`, the fixed-effect variance of
#'   the predicted mean; `sigma2_t = sum_j k_j EMS_j`); on `anova-mls` rows
#'   `1 / n_E = VhatYh / Vhat_Y` (the Montes / Hoffman-Kringle variance of the
#'   center over the content variance);
#' * `ti_df_T`, the Satterthwaite df of `sigma2_t` from the expected-mean-square
#'   decomposition, `(sum_j k_j EMS_j)^2 / sum_j (k_j EMS_j)^2 / df_j`, for both
#'   engines (`NA` when the decomposition is unavailable);
#' * `rerouted` and `reroute_reason` (see `reroute` in
#'   [lmm_interval_control()]): `FALSE` / `NA` unless `reroute = TRUE`.
#'
#' One-sided rows carry `NA` (`reroute_reason = "not_applicable"`), as do the GPQ
#' rows (random slope, `method = "gpq"`). `ti_R` and `ti_df_T` are
#' diagnostics only: validation study 2 validated no warning threshold on them.
#'
#' @section Availability:
#' Tolerance intervals require a closed-form variance decomposition. They are
#' available for one-way, nested, and crossed-with-interaction random-intercept
#' designs, the fixed-slope stability design, and random-slope models. For a
#' design without such a decomposition (two crossed factors with no interaction
#' term, three grouping factors other than two crossed factors with their
#' interaction, or four or more grouping factors), [ti_lmm()] and
#' [new_group_mean_lmm()] signal an error; [ci_lmm()] and [pi_lmm()] remain
#' available for those models; their rows are class c, with a
#' `reintervals_design_warning` on every call, because the validation studies did
#' not simulate these designs.
#'
#' The fixed-slope design has one grouping factor. A random intercept with
#' nested or crossed grouping factors and a fixed slope (one numeric covariate
#' varying within groups) is refused by [ti_lmm()] for every method, with an
#' error of class `reintervals_error_design`; [ci_lmm()] and [pi_lmm()] are
#' computed for it, and [new_group_mean_lmm()] on nested and
#' crossed-with-interaction designs. The validation studies did not simulate these
#' designs: on nested and crossed-with-interaction designs the rows of the
#' three verbs are class c, with a `reintervals_design_warning` on every call
#' (class
#' `r .option_class("design (ci_lmm, pi_lmm, new_group_mean_lmm)", "nested random intercepts with a fixed time slope")`),
#' and on crossed designs without interaction [ci_lmm()] and [pi_lmm()] signal the
#' design warning above.
#'
#' On any other design outside the simulated set (see [ci_lmm()]), for
#' example a random intercept with a within-group covariate and another
#' covariate, the tolerance interval is computed; its rows are class c, with
#' a `reintervals_design_warning` on every call naming the design.
#'
#' @param model A fitted `lmerMod`.
#' @param newdata Row(s) giving the fixed-effect combination(s); the time column
#'   supplies the evaluation point(s). `NULL` uses the first model-frame row.
#' @param P Content proportion (the population fraction covered). Default 0.95
#'   (pharma stability work typically passes `P = 0.99`). A vector of unique
#'   values (no `NA`) gives one block of rows per value (see Value). The studied
#'   pairs of `P` and confidence are in section "Pairs of content and confidence".
#' @param over What the interval covers: `"observation"` (default; a proportion
#'   `P` of future observations --- the ordinary tolerance interval) or
#'   `"group_mean"` (a proportion `P` of new group means --- the batch-mean
#'   tolerance interval; random-slope models, and random-intercept models
#'   with `method = "gpq"`).
#' @param alpha,level The confidence, as a mutually-exclusive pair: give at most
#'   one. `level` is `1 - alpha`; default `alpha = 0.05`. A vector of unique
#'   values gives one block of rows per value.
#' @param sides `"two.sided"` (default), `"lower"` or `"upper"`, or a vector
#'   of them (unique; one block of rows per side). One-sided
#'   tolerance limits: `anova-mls` uses Hoffman's (2010) one-sided limit;
#'   `ems-mls` uses the package's extension of it, validated by simulation;
#'   random-slope models use the one-sided GPQ limit. See [reintervals-models].
#' @param method `"auto"` (default) chooses the algorithm by structure; one of
#'   `"ems-mls"`, `"anova-mls"`, `"gpq"` forces it and errors if incompatible
#'   with the model. `"anova-mls"` is available for fixed-slope models and for
#'   intercept-only one-way models (Hoffman-Kringle); `"gpq"` for random-slope
#'   models and, validated with limitations (validation study 2), for random-intercept
#'   models with a single random factor (see the eligibility rule above).
#'   `"reml-mls"` is defunct and errors.
#' @param control [lmm_interval_control()] tuning: the GPQ `seed` / `M`, the
#'   two-sided GPQ construction `gpq_two_sided`, and `reroute` with its
#'   thresholds (not validated, validation study 2).
#'
#' @inherit ci_lmm return
#' @seealso [ci_lmm()], [pi_lmm()], [new_group_mean_lmm()], [lmm_predict()],
#'   [reintervals-models].
#' @references Oliva-Aviles C, Hauser P (2025). Tolerance intervals under a class of unbalanced linear mixed models.
#'   *Technometrics* 67(2):193-202.
#'   \doi{10.1080/00401706.2024.2407324}
#'
#'   Liao CT, Lin TY, Iyer HK (2005). One- and two-sided tolerance intervals
#'   for general balanced mixed models and unbalanced one-way random models.
#'   *Technometrics* 47(3):323-335. \doi{10.1198/004017005000000102}
#'
#'   Hoffman D (2010). One-sided tolerance limits for balanced and
#'   unbalanced random effects models. *Technometrics* 52(3):303-312.
#'   \doi{10.1198/TECH.2010.09171}
#'
#'   Hoffman D, Kringle R (2005). Two-sided tolerance intervals for
#'   balanced and unbalanced random effects models. *Journal of
#'   Biopharmaceutical Statistics* 15(2):283-293. \doi{10.1081/BIP-200048826}
#' @examples
#' # intercept-only one-way -> Hoffman-Kringle (anova-mls)
#' fh <- lme4::lmer(conc ~ 1 + (1 | run), data = hk_assay)
#' ti_lmm(fh, P = 0.95, level = 0.90)
#' # random intercept + fixed slope (clean balanced) -> EMS engine
#' fi <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
#' ti_lmm(fi, newdata = data.frame(Days = 0))
#' # random slope -> GPQ (both targets), with the default M = 20000 draws
#' fs <- lme4::lmer(Reaction ~ Days + (1 + Days | Subject), data = lme4::sleepstudy)
#' ti_lmm(fs, newdata = data.frame(Days = 5),
#'        control = lmm_interval_control(seed = 1))
#' ti_lmm(fs, newdata = data.frame(Days = 5), over = "group_mean",
#'        control = lmm_interval_control(seed = 1))
#' @export
ti_lmm <- function(model, newdata = NULL, P = 0.95,
                   over = c("observation", "group_mean"),
                   alpha = NULL, level = NULL,
                   sides = "two.sided",
                   method = "auto", control = lmm_interval_control()) {
  old_verb <- .verb_enter("ti_lmm")
  on.exit(.verb_leave(old_verb), add = TRUE)
  .assert_lmm(model)
  .assert_control(control)
  over   <- .match_choice(over, c("observation", "group_mean"), "over")
  ## the validation notes of this call (validation-notices.R)
  vn <- .vn_open()
  on.exit(.vn_close(vn), add = TRUE)
  ## "reml-mls" stays in the list only so the defunct error below can fire
  if (identical(method, "reml-mls")) .reml_mls_defunct()
  method <- .match_choice(method, c("auto", "ems-mls", "anova-mls", "gpq"), "method")
  ## B3: P, level / alpha and sides may be vectors; the output is their full
  ## cross product with t0 (t0 fastest, then sides, then P, then level).
  sides  <- .resolve_sides(sides)
  ## boundary: public alpha/level -> internal `conf` (gamma); public `P` is the
  ## content proportion passed straight to the engines as `content`.
  conf   <- 1 - .resolve_alpha(alpha, level, vector = TRUE)
  if (length(P) > 1L) {
    .check_unit_vector(P, "P")
  } else if (!is.numeric(P) || length(P) != 1L || is.na(P) || P <= 0 || P >= 1) {
    .abort("`P`, the content proportion, must be a number strictly between 0 and 1, or a ",
           "vector of distinct such numbers.",
           class = "reintervals_error_input")
  }
  seed <- control$seed
  M    <- control$M
  two_sided <- .gpq_two_sided_value(control)
  target <- if (over == "observation") "observable" else "true_value"

  ## nested / crossed random intercepts with a fixed slope: refused for every
  ## method, before any computation (.multi_factor_fixed_slope, design-detect.R)
  if (!.has_random_slope(model)) .refuse_multi_factor_fixed_slope(model)

  ## ---- random slope present -> GPQ (both targets, all sides) -----------------
  ## one GPQ call: one draw set and one tau2 solve per t0 for every combination
  if (.has_random_slope(model)) {
    if (!method %in% c("auto", "gpq")) {
      .abort(sprintf("method = \"%s\" is not available for tolerance intervals of a ", method),
             "random-slope model. Use method = \"auto\" or method = \"gpq\".",
             class = "reintervals_error_method")
    }
    .slope_newdata_guard(model, newdata)
    out <- .ti_slope_path(model, newdata = newdata, content = P, conf = conf,
                          target = target, sides = sides,
                          forced = method == "gpq", seed = seed, M = M,
                          two_sided = two_sided)
    out <- .ti_step13b_na(out)
    .note_uncovered_design(model)   # a design outside the simulated set
    .note_untested_pair("ti_lmm", P, conf)
    return(.vn_finalize(.unify_intervals(out, model, kind = "ti", P_value = out$content), vn))
  }

  ## ---- random intercept only -------------------------------------------------
  time_name <- .m1_time_name(model)
  is_m1 <- !is.na(time_name)

  ## method = "gpq": the random-intercept member of the Oliva-Aviles & Hauser
  ## (2025) class (step 13b; validated with limitations), both targets, all sides, one draw
  ## set for every combination. Never chosen by "auto".
  if (method == "gpq") {
    .slope_newdata_guard(model, newdata)
    out <- .ti_ri_gpq_path(model, newdata = newdata, content = P, conf = conf,
                           target = target, sides = sides, seed = seed, M = M,
                           two_sided = two_sided)
    out <- .ti_step13b_na(out)
    .note_uncovered_design(model)   # a design outside the simulated set
    .note_untested_pair("ti_lmm", P, conf)
    return(.vn_finalize(.unify_intervals(out, model, kind = "ti", P_value = out$content), vn))
  }

  ## batch-mean tolerance on the auto / MLS routes: GPQ-only (random slope, or
  ## method = "gpq" on an eligible random-intercept model)
  if (over == "group_mean") {
    .abort(sprintf(paste0("A tolerance interval for group means (over = \"group_mean\") is not ",
                          "available with method = \"%s\" for this random-intercept model. With a ",
                          "single random factor, use method = \"gpq\", which is %s. Other options: ",
                          "over = \"observation\"%s."),
                   method, .class_word("method (ti_lmm)", "gpq (random intercept)"),
                   if (is_m1) ", or new_group_mean_lmm() for the mean of one new group" else ""),
           class = "reintervals_error_unsupported")
  }

  ## fixed-slope models: newdata time column check + extrapolation warning
  ## (a no-op without a time covariate)
  .slope_newdata_guard(model, newdata)

  ## Fixed-slope single-obs / staggered -> Montes ANOVA; else EMS. `method` can
  ## force. (.m1_not_clean_balanced is the routing predicate; the coverage-verb
  ## warning uses the narrower .m1_has_single_obs_lot.) The route depends on the
  ## model and `method` only, never on P / level / sides.
  hk <- .is_oneway_intercept_only(model) && method %in% c("auto", "anova-mls")
  use_montes <- FALSE
  if (!hk) {
    use_montes <- .m1_not_clean_balanced(model)
    if (method == "anova-mls") {
      if (!is_m1) {
        .abort("method = \"anova-mls\" needs a single grouping factor, with either no covariate ",
               "or one fixed time slope. This model has another structure. Use method = \"auto\".",
               class = "reintervals_error_method")
      }
      use_montes <- TRUE
    }
    if (method == "ems-mls") use_montes <- FALSE
  }
  ## a forced MLS engine that the auto route would not use (step 13b: the
  ## forced-engine units fail; one-sided forced limits were never simulated)
  auto_engine <- if (.is_oneway_intercept_only(model) || .m1_not_clean_balanced(model))
    "anova-mls" else "ems-mls"
  engine <- if (hk || use_montes) "anova-mls" else "ems-mls"
  if (method %in% c("ems-mls", "anova-mls") && engine != auto_engine) {
    .note_ti_forced(engine, auto_engine, sides, conf,
                    fixed_slope_unbalanced = is_m1 && .m1_not_clean_balanced(model))
  }
  ## the auto route's failing cells that no sign identifies (numbers$unflagged):
  ## class b on every row of the route in their design block, side and
  ## confidence group (an explicit method equal to the auto engine is the auto route)
  if (engine == auto_engine)
    .note_unflagged(paste0("ti_auto:", engine), .design_blocks_of(model), over,
                    rows = function(sd, lg, tg) function(o) o$sides == sd & .level_group(o$level) == lg)

  ## the scalar engine of the route, for one (P, conf, sides) combination
  native <- function(P, conf, sides) {
    if (hk) {
      ## Intercept-only one-way -> Hoffman-Kringle (the slope-free branch of the
      ## anova-mls core), unless method = "ems-mls" asks for Francq.
      ## one-sided: Hoffman's (2010) published limit (see .montes_core)
      out <- .montes_core(as.numeric(lme4::getME(model, "y")), time = NULL,
                          lot = lme4::getME(model, "flist")[[1]], t0 = NULL,
                          content = P, conf = conf, sides = sides)
      out$singular <- .is_singular(model)   # report the fit's flag, like the other verbs
      out                                   # carries anova-mls
    } else if (use_montes) {
      .ti_m1_montes_path(model, newdata = newdata, content = P, conf = conf,
                         sides = sides, time_name = time_name)  # carries anova-mls
    } else {
      ## one-sided EMS TI: the package's extension of Hoffman (2010), validated by
      ## simulation (see ti_francq)
      .ti_ems(model, newdata = newdata, level = P, conf = conf, target = target,
              sides = sides)
    }
  }
  tag <- if (hk || use_montes) NULL else "ems-mls"
  combos <- .combo_grid(sides = sides, P = P, level = conf)
  if (nrow(combos) == 1L) {
    out <- native(P, conf, sides)
    out$gpq_two_sided <- "not_applicable"     # a closed-form route: no GPQ
    out$construction <- engine
    ## step 13b: R, df_T_hat, the extrapolation warning, reroute
    out <- .ti_step13b(out, model, newdata, P_row = rep(P, nrow(out)), n_combos = 1L,
                       control = control, target = target)
    .note_uncovered_design(model)
    .note_untested_pair("ti_lmm", P, conf)
    return(.vn_finalize(.unify_intervals(out, model, kind = "ti", P_value = P,
                                         method_tag = tag), vn))
  }
  ## vectorised: loop the scalar engine over the combinations (warnings once)
  blocks <- .loop_combos(nrow(combos), function(j)
    native(combos$P[j], combos$level[j], combos$sides[j]))
  P_row <- unlist(Map(function(b, p) rep(p, nrow(b)), blocks, combos$P))
  out <- .bind_natives(blocks)
  out$gpq_two_sided <- "not_applicable"
  out$construction <- engine
  out <- .ti_step13b(out, model, newdata, P_row = P_row, n_combos = nrow(combos),
                     control = control, target = target)
  .note_uncovered_design(model)
  .note_untested_pair("ti_lmm", P, conf)
  .vn_finalize(.unify_intervals(out, model, kind = "ti", P_value = P_row, method_tag = tag), vn)
}
