#' Mixed-model classes reintervals computes intervals for
#'
#' `reintervals` covers four linear-mixed-model classes: random intercepts
#' (one-way, nested, or crossed; general fixed effects), a random intercept with
#' a fixed slope, and a random intercept with a correlated or independent random
#' slope (single grouping factor, fixed part `~ 1 + time`). The interval verbs
#' ([ci_lmm()], [pi_lmm()], [ti_lmm()], [new_group_mean_lmm()]) detect the class
#' from the fitted model and route to the engine selected for it
#' (engine map: [reintervals], `vignette("choosing-an-interval")`); the class is
#' reported back, route-independently, in the `design` column of the result.
#' This page records the mapping from each model definition to its `design` tag.
#'
#' @section Model classes:
#'
#' \tabular{lll}{
#'   **lme4 formula** \tab **`design` tag** \tab **description** \cr
#'   `y ~ 1 + (1 | g)` (and nested/crossed) \tab `random_intercept` \tab random
#'     intercept only \cr
#'   `y ~ time + (1 | g)` \tab `random_intercept_fixed_slope` \tab random
#'     intercept with a fixed (population) slope \cr
#'   `y ~ time + (1 + time | g)` \tab `random_slope_correlated` \tab random
#'     intercept and random slope, correlated \cr
#'   `y ~ time + (1 | g) + (0 + time | g)` \tab `random_slope_independent` \tab
#'     random intercept and random slope, independent \cr
#' }
#'
#' @section Random-intercept topology (the `grouping` attribute):
#' For random-intercept models (no random slope) the one-way / nested / crossed
#' topology is reported separately in `attr(result, "grouping")`
#' (`"oneway"`, `"nested"`, or `"crossed"`); it is `NA` for random-slope models.
#'
#' @section Extrapolation in time (slope models):
#' For the random-slope and fixed-slope models the between-group variance
#' `V_G(t0) = z0' Sigma z0` is quadratic in the time covariate. Evaluating an
#' interval at a time point outside the observed range therefore extrapolates
#' that quadratic (and, for the fixed-slope model, the linear trend). The
#' interval is still returned, with one warning of class
#' `reintervals_warning_extrapolation` per call naming the out-of-range `t0`
#' values and the observed range.
#'
#' @section Df fallback:
#' When a Satterthwaite-type df rule cannot be computed (typically a singular
#' fit, or a covariance of the variance components that is not positive
#' definite) the package uses the containment df instead: the random-intercept
#' CI with `ci_df = "satterthwaite"` and PI with `pi_df = "francq-satterthwaite"`,
#' the crossed new-group-mean Satterthwaite df (the default `ngm_method`), the
#' random-slope PI (the default `slope_pi_method = "reml"`), and the random-slope
#' CI and new-group mean with `slope_ci_df = "hessian-satterthwaite"` /
#' `slope_ngm_method = "reml"`. Each such call signals one warning of class
#' `reintervals_warning_df_fallback` (a child of `reintervals_warning_fallback`)
#' naming the verb, the df used, and the reason when known. The 1.0.0 defaults
#' `ci_df = "capped-kr"`, `pi_df = "capped"`, `slope_ci_df = "k-minus-1"` and
#' `slope_ngm_method = "fv-anova"` do not fall back (the capped PI uses the
#' containment df whenever it is the smaller, a fallback included), and the
#' other arms never fall back.
#'
#' @section Optimizer convergence:
#' Results inherit the convergence of the [lme4::lmer()] fit: at lme4's default
#' optimizer settings this moves interval limits by up to about 1e-4 of the
#' interval's half-width (measured on the package's test fixtures), below any
#' reported precision; tighter optimizer settings in [lme4::lmerControl()]
#' (for example `optCtrl = list(xtol_rel = 1e-12, ftol_rel = 1e-15)`) remove it.
#'
#' @section new_group_mean (CInew / new-batch-mean):
#' [new_group_mean_lmm()] is the CInew / new-batch-mean interval --- a
#' prediction interval for the mean of one new, as-yet-unobserved group/batch
#' (the prediction interval with the residual component removed). It is listed
#' here under both names so it is discoverable as "CInew" or "new batch mean".
#'
#' @section One-sided intervals:
#' Every verb accepts `sides = "lower"` or `"upper"`.
#' \itemize{
#'   \item Confidence, prediction, and new-group-mean intervals: the same center,
#'     variance, and df as the two-sided interval, with `t_{1 - alpha}` in place
#'     of `t_{1 - alpha/2}` (every engine except the GPQ new-group-mean arm,
#'     `slope_ngm_method = "gpq"`, whose limits are GPQ quantiles).
#'   \item Tolerance intervals, `anova-mls` (Hoffman-Kringle one-way and Montes
#'     fixed slope): Hoffman's (2010) one-sided limit
#'     `Yhat -/+ (z_P sqrt(U) + z_{1-alpha} sqrt(Vhat(Yhat)))`, with the same MLS
#'     bound `U` as the two-sided interval (Montes et al. 2019, Eqs. 2-3, 6-7).
#'   \item Tolerance intervals, `ems-mls` (Francq): the same structure with
#'     Francq's MLS bound on the total variance and `Vhat = V_F` --- the
#'     package's extension of Hoffman (2010), validated by simulation.
#'   \item Tolerance intervals, random slope: the one-sided GPQ limit
#'     (Oliva-Aviles & Hauser 2025), the lower or upper beta-quantile of the
#'     generalized pivotal quantity, on every fit including singular ones
#'     (`r .class_word("method (ti_lmm)", "auto: gpq (random slope)")` at
#'     `M = 20000`, both targets; see [ti_lmm()], "Known limitation (GPQ
#'     limits)").
#' }
#' @references Hoffman D (2010). One-sided tolerance limits for balanced and
#'   unbalanced random effects models. *Technometrics* 52(3):303-312.
#'   \doi{10.1198/TECH.2010.09171}
#'
#' @seealso [ci_lmm()], [pi_lmm()], [ti_lmm()], [new_group_mean_lmm()],
#'   [lmm_predict()], [ti_anova_raw()], [ti_gpq_raw()].
#' @name reintervals-models
NULL
