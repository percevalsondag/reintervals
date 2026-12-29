#' reintervals: intervals for linear mixed models
#'
#' Confidence, prediction, tolerance, and new-group-mean (CInew / new-batch-mean)
#' intervals for linear mixed models fitted with [lme4::lmer()], returned through
#' one uniform tidy interface. The interval engine is selected automatically
#' from the fitted model's structure, and `method =` and
#' [lmm_interval_control()] change it or its construction.
#'
#' @section The four interval verbs:
#' \describe{
#'   \item{[ci_lmm()]}{confidence interval for the mean.}
#'   \item{[pi_lmm()]}{prediction interval for a future observation.}
#'   \item{[ti_lmm()]}{tolerance interval (content `P`); `over = "group_mean"`
#'     gives the batch-mean tolerance interval.}
#'   \item{[new_group_mean_lmm()]}{the CInew / new-batch-mean interval (an
#'     interval for the true mean of one new group: a new innermost cell, or a
#'     new lot at `t0`).}
#' }
#' [lmm_predict()] is a `predict()`-style wrapper over the four, selected by
#' `interval =`. [lmm_interval_control()] supplies the GPQ tuning (seed, `M`)
#' the confidence- and prediction-interval df rules (`ci_df`, `slope_ci_df`,
#' `pi_df`) and the prediction and new-group-mean constructions
#' (`slope_pi_method`, `ngm_method`, `slope_ngm_method`). The defaults follow
#' the validation studies (some defaults are themselves validated with
#' limitations); every value is validated, validated with limitations or not
#' validated (`vignette("validation-summary")`).
#' Every verb returns the same `lmm_interval` data frame (see [ci_lmm()] for the
#' column/attribute contract).
#'
#' @section Engine and scope map:
#' The engine is chosen from the fitted model's structure and can differ
#' between the verbs (full mapping in `vignette("choosing-an-interval")`;
#' design tags in [reintervals-models]). Engines: `"ems-mls"`
#' (expected-mean-square / modified large-sample), `"anova-mls"` (unweighted
#' lot-mean ANOVA: Montes et al. with a fixed slope, Hoffman & Kringle without
#' one), `"reml"` (REML-based t-interval, random-slope CI / PI),
#' `"fv-anova"` (per-lot OLS fitted values, lot-mean ANOVA: the random-slope
#' new-group mean), `"gpq"` (generalized pivotal quantity, Monte Carlo; every
#' random-slope tolerance interval).
#' \tabular{lllll}{
#'   **model / situation** \tab **CI** \tab **PI** \tab **TI** \tab
#'     **new-group mean** \cr
#'   random intercept, one-way, intercept only (`y ~ 1 + (1 | g)`) \tab
#'     `ems-mls` \tab `ems-mls` \tab `anova-mls` (Hoffman & Kringle) \tab
#'     `anova-mls` \cr
#'   random intercept, one-way with covariates \tab `ems-mls` \tab `ems-mls`
#'     \tab `ems-mls` \tab `ems-mls` (Gm) \cr
#'   random intercept, nested \tab `ems-mls` \tab `ems-mls` \tab `ems-mls`
#'     \tab `ems-mls` (Gm) \cr
#'   random intercept, crossed with interaction \tab `ems-mls` \tab `ems-mls`
#'     \tab `ems-mls` \tab `ems-mls` (Gv) \cr
#'   crossed random intercepts without their interaction, three grouping factors
#'     other than crossed with interaction, or 4+ grouping factors \tab
#'     `ems-mls` \tab `ems-mls` \tab error \tab error \cr
#'   random intercept, nested or crossed, + fixed slope \tab `ems-mls` \tab
#'     `ems-mls` \tab error \tab `ems-mls` \cr
#'   random intercept + fixed slope, clean balanced \tab `ems-mls` \tab
#'     `ems-mls` \tab `ems-mls` \tab `anova-mls` \cr
#'   random intercept + fixed slope, single-observation / staggered \tab
#'     `ems-mls` \tab `ems-mls` \tab `anova-mls` \tab `anova-mls` \cr
#'   random slope (any fit, singular included) \tab `reml` \tab `reml` \tab
#'     `gpq` (both `over` targets, all sides) \tab `fv-anova` \cr
#' }
#' Every random-slope tolerance interval is GPQ (Monte Carlo; default
#' `M = 20000`, the size of the validation studies). The REML closed-form
#' tolerance interval (`method = "reml-mls"`) was removed in 1.0.0 in favor
#' of GPQ.
#' The random-intercept confidence
#' interval uses the Kenward-Roger standard error (\pkg{pbkrtest}) with the
#' Kenward-Roger df capped at the containment df (`A - 1` one-way or
#' nested, `min(A, B) - 1` crossed, `K - 1` fixed slope); the prediction
#' interval uses the Francq et al. (2019) center and variance with a package
#' df rule, the Francq df capped at the same containment df; the
#' random-slope confidence interval uses `K - 1` df.
#'
#' **One-sided intervals** (`sides = "lower"` / `"upper"`) are available from
#' every verb. CI, PI, and new-group mean keep the two-sided center, variance,
#' and df with `t_{1 - alpha}` (except the GPQ new-group-mean arm, whose
#' limits are GPQ quantiles). One-sided tolerance limits: `anova-mls` uses
#' Hoffman's (2010) one-sided limit; `ems-mls` uses the package's extension of
#' Hoffman's limit to the Francq bound
#' (`r .class_word("method (ti_lmm)", "auto: ems-mls")`); random-slope
#' models use the one-sided GPQ limit. See [reintervals-models].
#'
#' **Scope.** General fixed effects are supported for random-intercept
#' models; random-slope models are supported for a single continuous covariate (the
#' stability design). The two tier-2 direct engines [ti_anova_raw()] and
#' [ti_gpq_raw()] compute from raw `(y, time, group)` vectors without a fit.
#'
#' @section Validation:
#' Every selectable option value is verified on continuous integration
#' against a published example, an independent implementation, an analytic
#' result, or an exact composition of verified values. The published examples
#' reproduced include the Francq, Lin & Hoyer (2019) worked numbers, the
#' Montes-Burdick-Leblond (2019) Appendix A tolerance interval `(57.25, 75.41)`
#' and the GPQ content variance of the Oliva-Aviles & Hauser (2025) closed form
#' (`tau^2 = 8.439`); the random-slope interval arithmetic is also pinned to
#' committed regression values (~1e-9). Coverage was studied by simulation; see
#' `vignette("validation-summary")`.
#'
#' @keywords internal
"_PACKAGE"
