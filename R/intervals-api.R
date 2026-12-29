# =============================================================================
# The public verbs ci_lmm, pi_lmm, ti_lmm, new_group_mean_lmm. Plus the
# lmm_predict wrapper and lmm_interval_control. These are thin wrappers: they
# take the shared arguments, dispatch to the right engine, and tag the result
# with its method, design, and grouping. The numbers are the engine's own; the
# wrappers don't change them.
# =============================================================================

#' Tuning controls for the interval engines
#'
#' Tuning knobs only --- the RNG seed and Monte-Carlo size used when the
#' GPQ algorithm runs, the degrees-of-freedom rules of the confidence and
#' prediction intervals, and the constructions of the prediction and
#' new-group-mean intervals. The engine is chosen by the `method` argument of
#' the verbs; these options choose the construction, and `reroute = TRUE`,
#' `slope_ngm_method` and `slope_pi_method` can change the engine named in the
#' `method` column.
#'
#' @section Defaults and validation classes:
#' The default of each choice argument is its first value.
#' `vignette("validation-summary")` describes the validation studies, and
#' lists where every value was tested and the coverage measured there. Every
#' value is in one of three classes:
#' * **validated** (class a): coverage met the validation criteria everywhere
#'   the value was tested.
#' * **validated with limitations** (class b): coverage was too low in at least
#'   one design.
#' * **not validated** (class c): the value did not meet the criteria for its
#'   use, or was never simulated: `reroute = TRUE`, `pi_df = "ratio-guard"` with
#'   `pi_df_ratio` outside \[1.25, 1.5\], `M` below 20000. The rows where it
#'   applies are class c.
#'
#' A non-default option of class b is class b on every row, whatever the
#' design, for the sides (and, for tolerance intervals, the target and the
#' confidence) where the studies found low
#' coverage. Its warning carries `limitation = "<option>:<value>"`.
#' Defaults are classed by region: a default is class b only where the studies
#' found low coverage, and on every row of a design where that region cannot be
#' detected from the data. The validation note names the designs with low
#' coverage (model, side, confidence, number of groups or lots, extrapolation)
#' and the lowest coverage.
#'
#' Section "Validation classes" below describes how the classes reach the
#' user.
#'
#' The classes and tested designs below are read from the package's
#' validation evidence (the internal table built from the study decision
#' files).
#'
#' Each option applies to one model structure and verb:
#' `ci_df` to [ci_lmm()] on random-intercept models (including the fixed-slope
#' design), `slope_ci_df` to [ci_lmm()] on random-slope models, `pi_df` to
#' [pi_lmm()] on random-intercept models, `slope_pi_method` to [pi_lmm()] on
#' random-slope models, `ngm_method` to [new_group_mean_lmm()] on
#' random-intercept models, `slope_ngm_method` to [new_group_mean_lmm()] on
#' random-slope models, `gpq_two_sided` to the two-sided GPQ tolerance
#' intervals and `reroute` to the two-sided MLS tolerance interval of
#' random-intercept models. Elsewhere an option is a no-op, never an error, so
#' one control object can be reused across models and verbs; so is a
#' new-group-mean option that is not defined for the design (`"hts"` on anything
#' but an intercept-only one-way model with at least three groups,
#' `"classical"` on unbalanced groups): the default is computed. The
#' diagnostics of every confidence, prediction and new-group-mean interval
#' record each option as `ci_df_rule`, `slope_ci_df_rule`, `pi_df_rule`,
#' `ngm_arm`, `slope_ngm_arm` and `slope_pi_arm`: the value applied, or
#' `"not_applicable"`; `df` is the df actually used. The `method` column is
#' the engine that computed the row (`"ems-mls"`, `"anova-mls"`, `"reml"`,
#' `"fv-anova"`, `"gpq"`); the `construction` column is the option or rule actually
#' used on the row, after
#' defaults, caps, guards, fallbacks and reroute (see [ci_lmm()], Value).
#'
#' @section Validation classes:
#' Every verb ([ci_lmm()], [pi_lmm()], [ti_lmm()], [new_group_mean_lmm()],
#' [lmm_predict()]) and the raw engines [ti_gpq_raw()] and [ti_anova_raw()]
#' report the validation class of each row in the `validation_class` column
#' of the result, next to `construction`: `"a"` (validated), `"b"`
#' (validated with limitations) or `"c"` (not validated). The class comes from
#' the validation evidence, as follows; a row takes the worst class of every
#' source that applies to it (c, then b, then a).
#'
#' | Source | Class | Signal |
#' |:-------|:------|:-------|
#' | A default at a tested level, validated there | `"a"` | none |
#' | A default at a tested level where the studies found low coverage (for example `slope_pi_method = "reml"`, or `ngm_method = "package"` with few lots), or in a design where that region cannot be detected from the data | `"b"` | none |
#' | A level outside the tested set, or a non-default option at a level other than 0.95 | `"c"` | one message per session for each verb, option and level |
#' | A tolerance interval at a pair of content and confidence (`P`/`level`) other than the studied pairs `r .tested_pairs_text()` | `"c"` | one message per session for each function and pair |
#' | A requested non-default option (in `control` or by `method`) that is validated with limitations or not validated | its class | one warning per session for each option and value, on the first call that returns a row of class b or c for it |
#' | A design outside the simulated set | `"c"` | one warning on every call |
#' | A refused design or option | --- | an error |
#'
#' `attr(x, "validation_notes")` holds the text of each distinct reason (the designs
#' with low coverage, the lowest coverage, the alternative); it
#' is empty exactly when every row is class a. Printing a result adds one
#' footer line when some row is class b or c, with the number of rows of each
#' class.
#'
#' The messages have class `reintervals_validation_message`;
#' `options(reintervals.validation_messages = FALSE)` (default `TRUE`)
#' silences them and nothing else: the classes, the notes and the warnings
#' are unchanged. The warnings have class `reintervals_validation_warning`,
#' and those of a design outside the simulated set also
#' `reintervals_design_warning`; they carry the fields of their reason
#' (`option` and `value`, or `limitation` and `evidence`, `level`, `design`).
#' The warning for an option validated with limitations is one line with the
#' worst case; the note of the result lists every design with low coverage. A
#' call whose rows are all class a gives no warning, and the next call that
#' returns a row of class b or c still warns.
#' A notice shown once per session is not shown again in the same R session
#' for the same key, whatever the model or the evaluation point.
#'
#' @param seed Optional integer seed for the GPQ draws (reproducibility / GxP
#'   traceability). One seed and one draw set serve the whole call, including
#'   every `P`, `level` and `sides` of a vectorised call. With the default `NULL`, one integer seed is drawn from the
#'   caller's RNG stream (`sample.int(.Machine$integer.max, 1L)`), so a
#'   `set.seed()` before the call still controls the result; this advances the
#'   caller's stream by exactly one draw. The GPQ draws then run under that seed
#'   (or under the supplied one) and the caller's RNG state is restored
#'   afterwards. Either way the seed actually used is reported as
#'   `attr(., "diagnostics")$gpq_seed`, and the RNG kind in effect
#'   (the value of [RNGkind()]) as `$rng_kind`. Reproducibility contract:
#'   `lmm_interval_control(seed = <gpq_seed>)` with the same `M`, under the same
#'   `rng_kind`, returns an identical interval.
#' @param M Number of GPQ Monte-Carlo realizations, an integer `>= 2000`.
#'   Default 20000, the size of every GPQ interval in the validation studies.
#'   A value below 20000 is **not validated**: the GPQ rows are class c, with
#'   one `reintervals_validation_warning` per session for each value (it runs
#'   faster, with a larger Monte-Carlo error); a value above 20000 is not
#'   reported, since a
#'   larger `M` only reduces the Monte-Carlo error of the same interval. Values below 2000 are an error: the
#'   Monte-Carlo standard error of each limit (`mc_se_lower`, `mc_se_upper` in
#'   the diagnostics) is computed from 20 MC sections of consecutive draws, and
#'   below 2000 a section has fewer than 100 draws, too few for a 0.99 tail
#'   quantile. The MC SE is the run-to-run jitter of the Monte-Carlo
#'   computation, not statistical uncertainty: a limit within approximately 2
#'   MC SE of a specification limit has a seed-dependent pass/fail. `M` need
#'   not be divisible by 20.
#' @param ci_df Denominator-df rule for the confidence interval ([ci_lmm()]) on
#'   random-intercept models. Default `"capped-kr"` (a construction of this package;
#'   validation study 2): the Kenward-Roger standard error (`pbkrtest::vcovAdj()`)
#'   with `df = min(df_KR, df_C)`, `df_KR` the Kenward-Roger df
#'   (`pbkrtest::Lb_ddf()`) and `df_C` the containment df below, on every row;
#'   `df_method` is `"containment"` on the rows where the cap binds
#'   (`df_C < df_KR` beyond a floating-point tie, as for `ci_cap_binds`) and
#'   `"kenward-roger"` elsewhere. A Kenward-Roger
#'   computation that fails on a fit (`vcovAdj()` or `Lb_ddf()` errors, or a
#'   non-finite or non-positive df) is an error of class
#'   `reintervals_error_numerical`, never a silent fallback (it did not occur
#'   in validation study 2). Other values:
#'   `"satterthwaite"` (`r .class_word("ci_df", "satterthwaite")`;
#'   Satterthwaite with the observed-information covariance of the variance
#'   components, falling back to the containment df when it is unavailable,
#'   as on a singular fit, or below 1),
#'   `"kenward-roger"` (`r .class_word("ci_df", "kenward-roger")`; Kenward &
#'   Roger 1997 as implemented in \pkg{pbkrtest}: KR standard error and KR df)
#'   and `"containment"` (`r .class_word("ci_df", "containment")`; the
#'   containment df alone with the unadjusted standard error: the smallest df of a
#'   random term, each fixed-effect column that is constant within a
#'   factor's levels costing one df there --- `A - 1` one-way and nested,
#'   `A - 2` with one between-group covariate, `min(A, B) - 1` crossed, `K - 1`
#'   for the fixed-slope design). Where the default was tested:
#'   `r .tested_text("ci_df", "capped-kr")` (the designs are described in
#'   `vignette("validation-summary")`). The df source is reported in
#'   `attr(., "diagnostics")$df_method`. Every random-intercept CI row reports
#'   `df_KR` (the KR df with `"kenward-roger"` and `"capped-kr"`, `NA`
#'   otherwise), `df_C` and `ci_cap_binds` (`TRUE`/`FALSE` on `"capped-kr"`
#'   rows, `NA` otherwise) in `attr(., "diagnostics")`; `ci_cap_binds` is
#'   `TRUE` when `df_C < df_KR` beyond a floating-point tie
#'   (`|df_KR - df_C| <= 1e-8 * max(1, df_C)` is a tie: the df is the same
#'   and the row keeps the uncapped label); random-slope CI rows
#'   report them as `NA`. Not applied to random-slope models (see
#'   `slope_ci_df`).
#' @param slope_ci_df Denominator-df rule for the confidence interval
#'   ([ci_lmm()]) on random-slope models. Default `"k-minus-1"` (validation study 1;
#'   `r .class_word("slope_ci_df", "k-minus-1")`; selected by the validation study 1 rule
#'   in `r .h2_selection_text()` groups of designs): `K - 1`, `K` lots, with the
#'   unadjusted standard error. The
#'   `K - 1` df is the package's construction: in a balanced design (every lot
#'   at the same time points) the GLS mean line is the mean of the `K` per-lot
#'   OLS lines, so the t pivot on `K - 1` df is exact; off balance it rests on
#'   the validation studies. Chow & Shao (1991) give the random-batch
#'   stability model and their own bound (weighted least squares with a normal
#'   quantile, or t on `k - 2` df for few batches), not this df. Other
#'   values: `"hessian-satterthwaite"`
#'   (`r .class_word("slope_ci_df", "hessian-satterthwaite")`; the generalized
#'   Satterthwaite df from the observed-information covariance of the variance
#'   components, falling back to `K - 2` when it is unavailable or below 1;
#'   reported as `df_rule = "satterthwaite"` / `"containment"`) and
#'   `"kenward-roger"` (`r .class_word("slope_ci_df", "kenward-roger")`;
#'   \pkg{pbkrtest} `vcovAdj()` + `Lb_ddf()` on the random-slope fit, with the
#'   KR-adjusted standard error; a failed KR df is an error). Where it was tested:
#'   `r .tested_text("slope_ci_df", "k-minus-1")`. `df_rule` reports the option. Not
#'   applied to
#'   random-intercept models (see `ci_df`).
#' @param pi_df Denominator-df rule for the prediction interval ([pi_lmm()]) on
#'   random-intercept models. Default `"capped"` (a construction of this package;
#'   validation study 2): the Francq et al. (2019) center and variance with
#'   `df = min(df_F, df_C)` on every row. Other values:
#'   `"francq-satterthwaite"`
#'   (`r .class_word("pi_df", "francq-satterthwaite")`; the Francq et al. 2019
#'   generalized Satterthwaite df, with the containment df as its fallback on
#'   a singular fit or a df below 1), `"containment"`
#'   (`r .class_word("pi_df", "containment")`; the same variance with the
#'   containment df of `ci_df = "containment"`) and `"ratio-guard"`
#'   (`df = min(df_F, df_C)` when `df_F / df_C >= pi_df_ratio` and `df_F`
#'   otherwise; validated for `pi_df_ratio` between 1.25 and 1.5, the two
#'   passing tested values, not validated outside; `pi_df_ratio = 2` fails).
#'   `df_F` is the Francq df after its own containment fallback (so
#'   `df_F = df_C` on a fallback and the guard never fires there) and `df_C`
#'   the containment df. Where the default was tested:
#'   `r .tested_text("pi_df", "capped")`. Every random-intercept PI row reports, in
#'   `attr(., "diagnostics")`, `df_F`, `df_C` and two flags:
#'   `pi_guard_fired`, whether the condition of the option holds, so whether the df
#'   used is `min(df_F, df_C)` (`TRUE` on every `"capped"` row;
#'   `df_F / df_C >= pi_df_ratio` on `"ratio-guard"` rows; `NA` with the other
#'   options), and `pi_cap_binds`, `df_C < df_F` beyond a floating-point tie
#'   (the same tie rule as `ci_cap_binds`), whether the containment df is
#'   the smaller of the two (on `"capped"` and `"ratio-guard"` rows; `NA` with the
#'   other options), the counterpart of `ci_cap_binds`. Random-slope PI rows
#'   report all four fields as `NA`. There is no Kenward-Roger prediction
#'   interval: KR adjusts fixed-effect contrasts only, and the prediction
#'   variance includes estimated variance components. Not applied to
#'   random-slope models (see `slope_pi_method`).
#' @param ngm_method New-group-mean construction ([new_group_mean_lmm()]) on
#'   random-intercept models: `"package"` (default; the constructions are in
#'   [new_group_mean_lmm()];
#'   `r .class_word("ngm_method", "package")`: on fixed-slope designs with
#'   few lots its rows are class b, see
#'   [new_group_mean_lmm()]). Other values:
#'   `"broad-inference"` (`r .class_word("ngm_method", "broad-inference")`;
#'   a prediction of a new group's mean in the broad inference space, the
#'   inference to the whole population of random effects defined by McLean,
#'   Sanders & Stroup 1991; the variance and its df are the package's
#'   construction, derived in the header of `R/ngm-arms.R`:
#'   `W = V_F` plus the REML estimates of every between-group variance
#'   component, with the Satterthwaite df `2 W^2 / (g' A g)`, `g` the gradient
#'   of `W` in the variance components and `A` their observed-information
#'   covariance; when that df cannot be computed (no covariance of the
#'   variance components, e.g. a singular fit) or is not finite or not
#'   positive, the limits are `NA` and `ngm_df_failed = TRUE`, with no
#'   fallback; any positive df, including one below 1, is used as is in
#'   `qt()`; every random-intercept design the default accepts),
#'   `"hts"` (`r .class_word("ngm_method", "hts")`; the Higgins, Thompson &
#'   Spiegelhalter 2009 prediction interval, adapted by the package from a
#'   meta-analysis to a raw-data one-way model:
#'   `mu +/- t_{I-2} sqrt(sigma2_L + V_F)`, with the REML between-group variance
#'   in place of their DerSimonian-Laird `tau^2`; intercept-only one-way models
#'   with `I >= 3` groups) and `"classical"`
#'   (`r .class_word("ngm_method", "classical")`, where it was tested: balanced
#'   intercept-only one-way models; the prediction interval for a
#'   single future observation of Meeker, Hahn & Escobar (2017, Section 4.7,
#'   eq. 4.7) applied by the package to the group means,
#'   `Ybar +/- t_{I-1} S_L sqrt(1 + 1/I)`, which predicts a new group's sample
#'   mean and is therefore conservative for its true mean;
#'   intercept-only one-way models with balanced groups, where it equals the
#'   default).
#' @param slope_ngm_method New-group-mean construction on random-slope models.
#'   Default `"fv-anova"` (a construction of this package; validation study 1;
#'   `r .class_word("slope_ngm_method", "fv-anova")`): `Ybar_fit +/- t_{K-1} S_L sqrt(1 + 1/K)` on the
#'   per-lot OLS fitted values at `t0`, `K` lots; in a balanced design the
#'   exact t prediction interval for a new lot's fitted value at `t0`, whose
#'   variance `V_G + sigma^2 h(t0)` exceeds that of the new lot's true mean, so
#'   it is conservative for the new-group mean, by `sigma^2 h(t0)` in
#'   expectation, and cannot truncate. It needs two distinct time points per lot (otherwise
#'   an error of class `reintervals_error_time_points`) and uses the per-lot
#'   OLS fits, not the fitted random-effects structure (an independent `||`
#'   fit gives the same interval as the correlated fit). Other values:
#'   `"reml"` (`r .class_word("slope_ngm_method", "reml")`;
#'   `mu(t0) +/- t(nu_G) sqrt(V_F + V_G)`, `nu_G` the Satterthwaite df of
#'   `V_G` alone, falling back to `K - 2`; it accepts lots with a single time
#'   point), `"broad-inference"`
#'   (`r .class_word("slope_ngm_method", "broad-inference")`; a prediction
#'   of a new lot's mean in the broad inference space of McLean, Sanders &
#'   Stroup 1991, who define that space; the variance and its df are the
#'   package's construction, derived in the header of `R/ngm-arms.R`:
#'   the same center and variance `W = V_F + V_G` as `"reml"`, with the
#'   Satterthwaite df of the whole `W`, `2 W^2 / (g' A g)`; when the df cannot
#'   be computed or is not positive, the limits are `NA` and
#'   `ngm_df_failed = TRUE`, with no fallback) and `"gpq"`
#'   (`r .class_word("slope_ngm_method", "gpq")`; a generalized prediction
#'   interval: the generalized prediction step of Lin & Liao (2006), as given
#'   in Krishnamoorthy & Mathew (2009, Section 12.2.2, eq. 12.2.11; general
#'   setting Section 12.2.4, eq. 12.2.15), on the Oliva-Aviles & Hauser (2025)
#'   pivots, `R_mu(t0) + Z_new sqrt(R_VG(t0))` with `Z_new` an independent
#'   N(0, 1) draw, limits its quantiles; an extension, Lin & Liao treating
#'   balanced models only; the GPQ
#'   `seed` and `M` apply, with the same seed contract, common random numbers
#'   across `t0` and Monte-Carlo SE as [ti_lmm()]; needs two distinct time
#'   points per lot). Where it was tested:
#'   `r .tested_text("slope_ngm_method", "fv-anova")`.
#' @param slope_pi_method Prediction-interval construction ([pi_lmm()]) on
#'   random-slope models. Default `"reml"` (validation study 2: no option passes,
#'   and `"reml"` is kept;
#'   `r .class_word("slope_pi_method", "reml")`): the Francq et al.
#'   (2019, eq. 21/23) interval, extended by the package to random slopes,
#'   `mu(t0) +/- t(nu_T) sqrt(V_F + V_G(t0) + sigma^2)`, with the REML variance
#'   function at `t0` and the Hessian-Satterthwaite df `nu_T`, falling back to
#'   containment as described under `slope_ci_df`. On every random-slope fit
#'   its rows are class b (the note of `"slope_pi_method:reml"`; see
#'   [pi_lmm()]). Other values: `"fv-anova"`
#'   (`r .class_word("slope_pi_method", "fv-anova")`; a construction of this
#'   package) is the `slope_ngm_method = "fv-anova"` construction with the pooled
#'   within-lot residual variance `S2_E` added:
#'   `Ybar_fit +/- t_df sqrt(S_L^2 (1 + 1/K) + S2_E)` on the per-lot OLS fitted
#'   values at `t0`, with the Satterthwaite df of the two mean squares,
#'   `W^2 / [(S_L^2 (1 + 1/K))^2 / df_L + S2_E^2 / (n - 2K)]`; `df_L`, reported
#'   as `fv_df_lots`, is the effective df of `S_L^2` when the lots' fitted values
#'   have unequal variances `v_k = max(VG_hat, 0) + a_k S2_E` (`a_k` the leverage
#'   of lot `k` at `t0`, `VG_hat = S_L^2 - mean(a_k) S2_E`):
#'   `tr(AV)^2 / tr((AV)^2)`, `A = (I - J/K) / (K - 1)`, `V = diag(v_k)`, which
#'   is `K - 1` in a balanced design and smaller otherwise. It is conservative
#'   by `sigma^2 h(t0)` in a balanced design; it needs two distinct time points
#'   per lot and `n > 2K` (otherwise an error of class
#'   `reintervals_error_time_points`), and uses the per-lot OLS fits, not the
#'   fitted random-effects structure. `"hybrid"`
#'   (`r .class_word("slope_pi_method", "hybrid")`) uses `"fv-anova"` when the
#'   fit is singular (`lme4::isSingular()` is `TRUE`, or the check failed and
#'   the fit is treated as singular) and `"reml"` otherwise, including on
#'   non-singular fits whose variance-parameter covariance is unavailable
#'   (containment df fallback). It never errors where `"reml"` computes: on a
#'   singular fit where the fv-anova interval is infeasible (a lot with fewer
#'   than two distinct time points, no residual df, fewer than two lots, or a
#'   zero variance) it uses `"reml"` with a warning of class
#'   `reintervals_warning_hybrid_fallback`, and its rows record why in
#'   `slope_pi_route_reason` (`NA` when there was no fallback). Where it was tested:
#'   `r .tested_text("slope_pi_method", "reml")`. `method` names the
#'   engine that computed each row (`"reml"` or `"fv-anova"`; a `"hybrid"`
#'   row carries the one it used), `construction` the construction
#'   (`"reml"`, `"fv-anova"`, `"hybrid:fv-anova"`, `"hybrid:reml"`), and
#'   `slope_pi_arm` the option value.
#' @param gpq_two_sided Construction of the two-sided GPQ tolerance interval
#'   ([ti_lmm()] with the GPQ, random slope and random intercept, both targets;
#'   [ti_gpq_raw()]). Default `"approx"`, Liao, Lin & Iyer (2005,
#'   eq. 2) = Oliva-Aviles & Hauser (2025, eq. 1): `T +/- z_{(1+P)/2} R_zeta`,
#'   `T` the median of the GPQ draws of the mean, `R_zeta` the
#'   `level`-quantile of the draws of `sqrt(tau2 + c s2e + var(T))`; Liao, Lin
#'   & Iyer (2005) build it from the Wald & Wolfowitz (1946) and Howe (1969)
#'   approximations to the content criterion.
#'   `"content"` (`r .class_word("gpq_two_sided", "content")`:
#'   in validation study 2 it passes for every random-slope interval and for every
#'   random-intercept interval of single observations, and fails for the
#'   random-intercept group-mean target, see [ti_lmm()]) solves that criterion, eq.
#'   (1) of
#'   Liao, Lin & Iyer (2005), directly, draw by draw. It adapts Algorithm 2
#'   of Chen & van der Vaart (2022, Section 3.1), which does this for
#'   posterior draws around the posterior mean, to GPQ draws (the Liao, Lin &
#'   Iyer 2005 and Oliva-Aviles & Hauser 2025 pivots) around the GPQ median,
#'   including random-slope models at an extrapolated `t0`: for draw `k`, with
#'   `R_theta_k` and `v_k = max(0, R_tau2_k + c R_s2e_k)`, `h_k >= 0` is the
#'   half-width for which `[T - h_k, T + h_k]` holds content `P` of
#'   `N(R_theta_k, v_k)` (`h_k = |T - R_theta_k|` when `v_k = 0`); the interval
#'   is `T +/- h`, `h` the `level`-quantile of the `h_k`. Same draws, center,
#'   seed contract and Monte-Carlo SE (MC sections) as `"approx"`. One-sided
#'   intervals are unaffected; rows record the option in
#'   `attr(., "diagnostics")$gpq_two_sided` (`"not_applicable"` on one-sided rows
#'   and on the closed-form intervals). References below.
#' @param pi_df_ratio Threshold of `pi_df = "ratio-guard"`: the guard fires
#'   when `df_F / df_C >= pi_df_ratio`. A single finite number `> 1`; default
#'   1.5. Validated between 1.25 and 1.5 (validation study 2); outside that range
#'   `"ratio-guard"` is not validated. Ignored by the other `pi_df` values.
#' @param reroute `TRUE` or `FALSE` (default). **Not validated** (validation study
#'   2: `r .rule54_text()`), a construction of this package: with `TRUE`, each
#'   two-sided `ems-mls` / `anova-mls` tolerance-interval row of a
#'   random-intercept model with `R > ti_reroute_R` and
#'   `df_T_hat >= ti_reroute_dfT` is computed instead with `method = "gpq"`
#'   and `gpq_two_sided = "content"`, when the fit is eligible for the
#'   random-intercept GPQ (one random factor, no prior weights; see
#'   [ti_lmm()]). Those rows carry `method = "gpq"`,
#'   `construction = "gpq-content"`, the GPQ diagnostics and
#'   `route_reason = "reroute"`, and equal the explicit `method = "gpq"`,
#'   `gpq_two_sided = "content"` call with the same `seed` and `M` (with
#'   `seed = NULL`, one seed is drawn from the caller's stream, only when some row
#'   is replaced, and reported as `gpq_seed`). On a fit that is not eligible no row
#'   is replaced and `reroute_reason` is
#'   `"the Monte-Carlo interval is not available for this model"`. Where it applies (a two-sided MLS tolerance interval
#'   on a random-intercept model) the two-sided rows are class c, with one
#'   `reintervals_validation_warning` per session.
#' @param ti_reroute_R,ti_reroute_dfT Thresholds of `reroute = TRUE`
#'   (defaults 0.25 and 20): non-negative numbers, `Inf` allowed. Not
#'   validated (validation study 2 tested `ti_reroute_dfT` = 15, 20 and 30; none passed).
#' @return An `lmm_interval_control` list (passed to a verb's `control`
#'   argument); a list with elements `seed`, `M`, `ci_df`, `slope_ci_df`,
#'   `pi_df`, `ngm_method`, `slope_ngm_method`, `slope_pi_method`,
#'   `gpq_two_sided`, `pi_df_ratio`, `reroute`, `ti_reroute_R` and
#'   `ti_reroute_dfT`.
#' @references Chow S-C, Shao J (1991). Estimating drug shelf-life with
#'   random batches. *Biometrics* 47(3):1071-1079. \doi{10.2307/2532659}
#'
#'   Francq BG, Lin D, Hoyer W (2019). Confidence, prediction, and tolerance
#'   in linear mixed models. *Statistics in Medicine* 38(30):5603-5622.
#'   \doi{10.1002/sim.8386}
#'
#'   Kenward MG, Roger JH (1997). Small sample inference for fixed effects
#'   from restricted maximum likelihood. *Biometrics* 53(3):983-997.
#'   \doi{10.2307/2533558}
#'
#'   Higgins JPT, Thompson SG, Spiegelhalter DJ (2009). A re-evaluation of
#'   random-effects meta-analysis. *Journal of the Royal Statistical Society
#'   Series A* 172(1):137-159. \doi{10.1111/j.1467-985X.2008.00552.x}
#'
#'   Chen XG, van der Vaart AW (2022). Bayesian tolerance regions, with an
#'   application to linear mixed models. arXiv:2209.08496.
#'   \doi{10.48550/arXiv.2209.08496}
#'
#'   Howe WG (1969). Two-sided tolerance limits for normal populations, some
#'   improvements. *Journal of the American Statistical Association*
#'   64(326):610-620. \doi{10.1080/01621459.1969.10500999}
#'
#'   Krishnamoorthy K, Mathew T (2004). One-sided tolerance limits in balanced
#'   and unbalanced one-way random models based on generalized confidence
#'   intervals. *Technometrics* 46(1):44-52. \doi{10.1198/004017004000000103}
#'
#'   Krishnamoorthy K, Mathew T (2009). *Statistical Tolerance Regions:
#'   Theory, Applications, and Computation*. Wiley. \doi{10.1002/9780470473900}
#'
#'   Liao CT, Lin TY, Iyer HK (2005). One- and two-sided tolerance intervals
#'   for general balanced mixed models and unbalanced one-way random models.
#'   *Technometrics* 47(3):323-335. \doi{10.1198/004017005000000102}
#'
#'   Lin TY, Liao CT (2006). A beta-expectation tolerance interval for general
#'   balanced mixed linear models. *Computational Statistics & Data Analysis*
#'   50:911-925. \doi{10.1016/j.csda.2004.11.007}
#'
#'   McLean RA, Sanders WL, Stroup WW (1991). A unified approach to mixed
#'   linear models. *The American Statistician* 45(1):54-64.
#'   \doi{10.1080/00031305.1991.10475767}
#'
#'   Meeker WQ, Hahn GJ, Escobar LA (2017). *Statistical Intervals: A Guide
#'   for Practitioners and Researchers*. Second edition. Wiley.
#'   \doi{10.1002/9781118594841}
#'
#'   Oliva-Aviles C, Hauser P (2025). Tolerance intervals under a class of unbalanced linear mixed models.
#'   *Technometrics* 67(2):193-202. \doi{10.1080/00401706.2024.2407324}
#'
#'   Wald A, Wolfowitz J (1946). Tolerance limits for a normal distribution.
#'   *The Annals of Mathematical Statistics* 17:208-215.
#'   \doi{10.1214/aoms/1177730981}
#' @seealso [ci_lmm()], [ti_lmm()], [ti_gpq_raw()],
#'   `vignette("validation-summary")`.
#' @examples
#' lmm_interval_control(seed = 1, M = 5000)
#' lmm_interval_control(ci_df = "kenward-roger")
#' lmm_interval_control(slope_ci_df = "hessian-satterthwaite", pi_df = "containment")
#' lmm_interval_control(ngm_method = "broad-inference",
#'                      slope_ngm_method = "reml")
#' lmm_interval_control(slope_pi_method = "hybrid")
#' lmm_interval_control(gpq_two_sided = "content")
#' lmm_interval_control(pi_df = "ratio-guard", pi_df_ratio = 1.5)
#' lmm_interval_control(ci_df = "satterthwaite")
#' lmm_interval_control(reroute = TRUE, seed = 1)
#' @export
lmm_interval_control <- function(seed = NULL, M = 20000L,
                                 ci_df = c("capped-kr", "satterthwaite",
                                           "kenward-roger", "containment"),
                                 slope_ci_df = c("k-minus-1", "hessian-satterthwaite",
                                                 "kenward-roger"),
                                 pi_df = c("capped", "francq-satterthwaite",
                                           "containment", "ratio-guard"),
                                 ngm_method = c("package", "broad-inference", "hts",
                                                "classical"),
                                 slope_ngm_method = c("fv-anova", "reml",
                                                      "broad-inference", "gpq"),
                                 slope_pi_method = c("reml", "fv-anova", "hybrid"),
                                 gpq_two_sided = c("approx", "content"),
                                 pi_df_ratio = 1.5,
                                 reroute = FALSE,
                                 ti_reroute_R = 0.25, ti_reroute_dfT = 20) {
  ## each choice argument as match.arg (default = first choice, partial
  ## matching), with an invalid value an error of class reintervals_error_input
  ## naming the argument and its allowed values
  old_verb <- .verb_enter("lmm_interval_control", own = TRUE)
  on.exit(.verb_leave(old_verb), add = TRUE)
  ch <- formals(sys.function())
  ci_df       <- .match_control_arg(ci_df, eval(ch$ci_df), "ci_df")
  slope_ci_df <- .match_control_arg(slope_ci_df, eval(ch$slope_ci_df), "slope_ci_df")
  pi_df       <- .match_control_arg(pi_df, eval(ch$pi_df), "pi_df")
  ngm_method  <- .match_control_arg(ngm_method, eval(ch$ngm_method), "ngm_method")
  slope_ngm_method <- .match_control_arg(slope_ngm_method, eval(ch$slope_ngm_method),
                                         "slope_ngm_method")
  slope_pi_method <- .match_control_arg(slope_pi_method, eval(ch$slope_pi_method),
                                        "slope_pi_method")
  gpq_two_sided <- .match_control_arg(gpq_two_sided, eval(ch$gpq_two_sided),
                                      "gpq_two_sided")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
                           abs(seed) > .Machine$integer.max)) {
    .abort("`seed` must be NULL or a single number between -2147483647 and 2147483647.",
           class = "reintervals_error_input")
  }
  ## M >= 2000: the MC standard error splits the draws into 20 MC sections, and
  ## below 2000 a section has fewer than 100 draws, too few for a 0.99 tail quantile
  if (!is.numeric(M) || length(M) != 1L || is.na(M) || !is.finite(M) ||
        M != round(M) || M < 2000) {
    .abort("`M`, the number of Monte-Carlo draws, must be a single integer of at least 2000. ",
           "With fewer draws the Monte-Carlo error of the limits cannot be estimated reliably. ",
           "The default is 20000.",
           class = "reintervals_error_input")
  }
  ## the numeric step-13b controls: pi_df_ratio > 1; the reroute thresholds
  ## >= 0 (Inf allowed: the predicate never fires)
  if (!is.numeric(pi_df_ratio) || length(pi_df_ratio) != 1L || is.na(pi_df_ratio) ||
        !is.finite(pi_df_ratio) || pi_df_ratio <= 1) {
    .abort("`pi_df_ratio` must be a single finite number greater than 1.",
           class = "reintervals_error_input",
           data = list(argument = "pi_df_ratio"))
  }
  for (nm in c("ti_reroute_R", "ti_reroute_dfT")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0) {
      .abort(sprintf("`%s` must be a single number, zero or greater (Inf is allowed).", nm),
             class = "reintervals_error_input",
             data = list(argument = nm))
    }
  }
  if (!is.logical(reroute) || length(reroute) != 1L || is.na(reroute)) {
    .abort("`reroute` must be TRUE or FALSE.", class = "reintervals_error_input",
           data = list(argument = "reroute"))
  }
  structure(list(seed = seed, M = as.integer(M), ci_df = ci_df,
                 slope_ci_df = slope_ci_df, pi_df = pi_df,
                 ngm_method = ngm_method, slope_ngm_method = slope_ngm_method,
                 slope_pi_method = slope_pi_method,
                 gpq_two_sided = gpq_two_sided,
                 pi_df_ratio = as.numeric(pi_df_ratio),
                 reroute = reroute,
                 ti_reroute_R = as.numeric(ti_reroute_R),
                 ti_reroute_dfT = as.numeric(ti_reroute_dfT)),
            class = "lmm_interval_control")
}

## A numeric step-13b control (pi_df_ratio, ti_reroute_*) or
## `reroute`, with its default when the control predates the option (a
## hand-built list).
.ctl_value <- function(control, opt) {
  v <- control[[opt]]
  if (!is.null(v)) return(v)
  switch(opt, pi_df_ratio = 1.5,
         reroute = FALSE, ti_reroute_R = 0.25, ti_reroute_dfT = 20,
         .abort_internal("unknown option '", opt, "'"))
}

## match.arg(arg, choices) for an lmm_interval_control() argument: the same
## value (first choice when `arg` is the full choice vector, partial matching),
## but an invalid value is an error of class reintervals_error_input whose
## message names the argument and lists its allowed values.
.match_control_arg <- function(arg, choices, name) {
  .match_choice(arg, choices, name)
}

## ---- interval arms (lmm_interval_control options) ----------------------------
## The df / construction arms of lmm_interval_control(), with their defaults
## (the first value of each choice vector; selected in validation steps 13 and
## 13b). Each arm applies to one (model structure, verb) cell; anywhere else it
## is a no-op, recorded as "not_applicable" in the diagnostics field
## `<option>_rule`, so one control object can be reused across a simulation
## grid. The new-group-mean arms record the arm in `ngm_arm` / `slope_ngm_arm`.
## The validation class of a non-default value, and its warning, follow the
## evidence (.note_arms, validation-policy.R).
.df_arms <- list(
  ci_df       = list(default = "capped-kr", rule = "ci_df_rule"),
  slope_ci_df = list(default = "k-minus-1", rule = "slope_ci_df_rule"),
  pi_df       = list(default = "capped", rule = "pi_df_rule"),
  ngm_method  = list(default = "package", rule = "ngm_arm"),
  slope_ngm_method = list(default = "fv-anova", rule = "slope_ngm_arm"),
  slope_pi_method = list(default = "reml", rule = "slope_pi_arm")
)

## The arm value of `opt` from a control object, or its default when the
## control predates the option (a hand-built list).
.arm_value <- function(control, opt) {
  v <- control[[opt]]
  if (is.null(v)) .df_arms[[opt]]$default else v
}

## Which arms apply to this model and verb: named character, option -> value
## for the applied arms only. A new-group-mean arm that is not defined for the
## design (e.g. ngm_method = "hts" on a nested fit, "classical" on unbalanced
## groups) is not applied: the default runs and the option is recorded as
## "not_applicable".
.applied_arms <- function(model, kind, control) {
  rs <- .has_random_slope(model)
  opts <- if (kind == "CI") (if (rs) "slope_ci_df" else "ci_df")
          else if (kind == "PI") (if (rs) "slope_pi_method" else "pi_df")
          else if (kind == "new_group_mean") (if (rs) "slope_ngm_method" else "ngm_method")
          else character(0)
  out <- stats::setNames(vapply(opts, function(o) .arm_value(control, o), ""), opts)
  if ("ngm_method" %in% names(out) && !.ngm_arm_applies(model, out[["ngm_method"]])) {
    out <- out[names(out) != "ngm_method"]
  }
  out
}

## Diagnostics fields for every arm: the applied value or "not_applicable".
.arm_rules <- function(applied) {
  out <- lapply(names(.df_arms), function(o)
    if (o %in% names(applied)) applied[[o]] else "not_applicable")
  stats::setNames(out, vapply(.df_arms, function(a) a$rule, ""))
}

## lmm_interval_control(gpq_two_sided): the two-sided GPQ tolerance-interval
## construction ("approx" when the control predates the option). It applies to
## the two-sided rows of the GPQ tolerance-interval routes only; every other
## TI row records "not_applicable" in diagnostics$gpq_two_sided.
.gpq_two_sided_value <- function(control) {
  v <- control$gpq_two_sided
  if (is.null(v)) "approx" else v
}

## alpha / level as a mutually-exclusive pair.
## Returns alpha. both -> error; neither -> 0.05; level -> 1 - level.
## vector = TRUE (the verbs, B3): alpha / level may be a vector of unique
## values, each in (0, 1), no NA; a length-1 input is validated as before.
.resolve_alpha <- function(alpha, level, vector = FALSE) {
  if (!is.null(alpha) && !is.null(level)) {
    .abort("Both `alpha` and `level` were given. Supply only one of them (level = 1 - alpha).",
           class = "reintervals_error_input")
  }
  if (is.null(alpha) && is.null(level)) return(0.05)
  nm <- if (!is.null(level)) "level" else "alpha"
  v  <- if (!is.null(level)) level else alpha
  if (vector && length(v) > 1L) {
    .check_unit_vector(v, nm)
  } else if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0 || v >= 1) {
    .abort(sprintf("`%s` must be a number strictly between 0 and 1%s.", nm,
                   if (vector) ", or a vector of distinct such numbers" else ""),
           class = "reintervals_error_input")
  }
  if (!is.null(level)) 1 - level else alpha
}

## A vector of unique values strictly inside (0, 1), no NA (B3: P, level,
## alpha of the verbs).
.check_unit_vector <- function(v, nm) {
  if (!is.numeric(v) || !length(v) || anyNA(v) || any(v <= 0 | v >= 1) ||
        anyDuplicated(v)) {
    .abort(sprintf(paste0("`%s` must be a number strictly between 0 and 1, or a vector of ",
                          "distinct such numbers without missing values."), nm),
           class = "reintervals_error_input")
  }
  invisible(v)
}

## `sides` of a verb or engine (B3): one or more of "two.sided", "lower",
## "upper" (unique, no NA; partial matching as match.arg), kept in the order
## given. The formal default is the single value "two.sided"; the result
## depends only on the value passed, never on whether it was supplied.
.resolve_sides <- function(sides) {
  choices <- c("two.sided", "lower", "upper")
  if (!is.character(sides) || !length(sides) || anyNA(sides)) {
    .abort("`sides` must be one or more of \"two.sided\", \"lower\", \"upper\".",
           class = "reintervals_error_input")
  }
  out <- .match_choice(sides, choices, "sides", several = TRUE)
  if (length(out) != length(sides) || anyDuplicated(out)) {
    .abort("`sides` must be one or more of \"two.sided\", \"lower\", \"upper\", each given once.",
           class = "reintervals_error_input")
  }
  out
}

## Run f(j) for every combination j of a vectorised call (B3, the engines
## without a vectorised core), with each warning signaled once per call: a
## warning whose class and message were already signaled by an earlier
## combination is muffled (the first occurrence propagates in place).
.loop_combos <- function(n, f) {
  seen <- character(0)
  withCallingHandlers(lapply(seq_len(n), f), warning = function(w) {
    key <- paste(c(class(w), conditionMessage(w)), collapse = "\r")
    if (key %in% seen) invokeRestart("muffleWarning")
    seen <<- c(seen, key)
  })
}

## Row-bind the native frames of the combinations of a vectorised call (B3).
## Attributes: those in `per_row` (per-call scalars or per-t0 vectors of the
## scalar engine that depend on the combination, e.g. the anova-mls C1, C2, U,
## n_E) become row-aligned vectors; `df_fallback_reason` is the union; every
## other attribute must be the same in every block (per call) and is kept once.
.per_row_attrs <- c("n_E", "U", "C1", "C2")
.bind_natives <- function(blocks, per_row = .per_row_attrs) {
  out <- do.call(rbind, blocks); rownames(out) <- NULL
  skip <- c("names", "row.names", "class")
  nms <- unique(unlist(lapply(blocks, function(b) setdiff(names(attributes(b)), skip))))
  for (a in nms) {
    vals <- lapply(blocks, attr, a)
    if (a %in% per_row) {
      attr(out, a) <- unlist(Map(function(v, b) rep_len(v, nrow(b)), vals, blocks))
    } else if (a == "df_fallback_reason") {
      attr(out, a) <- unique(unlist(vals))
    } else if (all(vapply(vals, identical, logical(1), vals[[1]]))) {
      attr(out, a) <- vals[[1]]
    } else {
      .abort_internal("attribute '", a, "' differs between the levels or sides of one call")
    }
  }
  out
}

## defensive front-door class check (clear error at the door).
.assert_lmm <- function(model) {
  if (!inherits(model, "lmerMod")) {
    .abort("`model` must be a linear mixed model fitted with lme4::lmer().",
           class = "reintervals_error_input")
  }
  invisible(TRUE)
}

## route-independent model-class tag (the `design` column vocabulary). Keyed on
## the random/fixed STRUCTURE, not the engine that computed the interval, so a
## given model gets the same design tag whichever route ran (kills oneway-vs-fixed-slope).
.model_class <- function(model) {
  cnms <- lme4::getME(model, "cnms")
  has_slope <- any(vapply(cnms, function(t) any(t != "(Intercept)"), logical(1)))
  if (has_slope) {
    return(if (length(cnms) == 1L) "random_slope_correlated"
           else "random_slope_independent")
  }
  fe <- lme4::fixef(model)
  if (length(setdiff(names(fe), "(Intercept)")) == 1L) {
    return("random_intercept_fixed_slope")
  }
  "random_intercept"
}

## The model class (.model_class()) in words, for messages.
.model_words <- function(model) {
  switch(.model_class(model),
         random_slope_correlated = , random_slope_independent = "random-slope model",
         random_intercept_fixed_slope = "random-intercept model with a fixed slope",
         "random-intercept model")
}

## the random-INTERCEPT topology (oneway/nested/crossed), moved off `design`
## into its own attribute. Defined only for models with NO random slope; NA
## otherwise.
.grouping_of <- function(model) {
  cnms <- lme4::getME(model, "cnms")
  has_slope <- any(vapply(cnms, function(t) any(t != "(Intercept)"), logical(1)))
  if (has_slope) return(NA_character_)
  ## a failed classification is NA with its reason kept (attr "reason"), which
  ## .unify_intervals() records as diagnostics$grouping_reason
  tryCatch(.design_of(model)$type, error = function(e)
    structure(NA_character_, reason = paste0("the grouping structure could not be identified: ",
                                             conditionMessage(e))))
}

## interval-kind tag for the `type` column (always lower-case / snake).
.type_tag <- function(kind) {
  switch(kind, CI = , ci = "ci", PI = , pi = "pi", TI = , ti = "ti",
         new_group_mean = "new_group_mean", tolower(kind))
}

## Per-row diagnostics of the step-13b arms: CI rows df_KR, df_C,
## ci_cap_binds; PI rows df_F, df_C, pi_guard_fired, pi_cap_binds; TI rows
## ti_R, ti_df_T, rerouted, reroute_reason.
.step13b_cols <- c("df_KR", "df_C", "ci_cap_binds", "df_F", "pi_guard_fired",
                   "pi_cap_binds",
                   "ti_R", "ti_df_T", "rerouted", "reroute_reason")

## Value columns an engine may emit; everything else in the native frame is an
## eval-point (predictor) column. "time" is the slope/raw engines' generic
## placeholder -- renamed to the actual covariate when a model is in hand.
.value_cols <- c("time", "type", "estimate", "lower", "upper", "level", "conf",
                 "content", "P", "sides", "df", "se", "method", "construction",
                 "validation_class", "design",
                 "singular", "boundary", "vg_floored", "tau2_med", "s2e_med",
                 "frac_boundary", "K", "df_resid", "phi1", "c_resid", "n_E",
                 "df_method", "route_reason", "df_rule", "W", "mls_bound",
                 "n_na_draws", "mc_se_lower", "mc_se_upper", "ci_df_rule",
                 "slope_ci_df_rule", "pi_df_rule", "ngm_arm", "slope_ngm_arm",
                 "ngm_df_failed", "vc_cov_route", "vc_cov_reason",
                 "df_fallback_reason", "slope_pi_arm", "slope_pi_route_reason",
                 "fv_df_lots", "gpq_two_sided", "limitation_flag",
                 .step13b_cols)

## The output unifier. Maps any engine's native frame to the single tidy
## contract; relabels only, never recomputes. Universal columns, in order:
##   <eval cols...>, type, estimate, lower, upper, level, P, sides, method,
##   construction, validation_class, design, singular, boundary, vg_floored
## `construction` is the arm or rule actually used on the row (native column
## `construction`; the engine tag `method` when the route sets none).
## `validation_class` is "a" here, with attr(, "validation_notes") empty; a
## verb sets both from its validation notes (.vn_finalize,
## validation-notices.R).
## Engine-specific diagnostics (df, se, beta_hat, GPQ audit, ...) go to
## attr(.,"diagnostics"). `model = NULL` serves the raw engines (design taken
## from the native row, grouping NA, the generic "time" eval column kept).
.unify_intervals <- function(native, model, kind, P_value = NA_real_,
                             method_tag = NULL, verb = NULL) {
  n <- nrow(native)
  ## NaN guard: an engine must never hand back a NaN estimate or limit (NA is
  ## allowed: e.g. a validation arm whose df failed reports NA limits; +/-Inf is
  ## a one-sided limit).
  for (col in c("estimate", "lower", "upper")) {
    bad <- which(is.nan(native[[col]]))
    if (length(bad)) {
      if (is.null(verb)) verb <- switch(tolower(kind), ci = "ci_lmm()", pi = "pi_lmm()",
                                        new_group_mean = "new_group_mean_lmm()",
                                        ti = "ti_lmm()", kind)
      .abort(verb, ": `", col, "` could not be computed (NaN) in row(s) ",
             paste(bad, collapse = ", "), ", so no interval is returned. Check the fit for ",
             "variance components at zero and for extreme values of the response or time.",
             class = "reintervals_error_numerical",
             data = list(verb = verb, column = col, rows = bad),
             named = FALSE)
    }
  }
  ## eval-point columns (predictors); rename the generic "time" to the covariate
  eval_df <- native[, setdiff(names(native), .value_cols), drop = FALSE]
  if ("time" %in% names(native)) {
    tv <- if (!is.null(model)) {
      setdiff(names(lme4::fixef(model)), "(Intercept)")[1]
    } else "time"
    eval_df[[tv]] <- native$time
  }

  level_out  <- if (kind %in% c("ti", "TI")) native$conf else native$level
  method_out <- if ("method" %in% names(native)) native$method else method_tag
  design_out <- if (!is.null(model)) .model_class(model)
                else if ("design" %in% names(native)) native$design else NA_character_
  pick <- function(col) if (col %in% names(native)) native[[col]] else rep(NA, n)
  singular_out <- if ("singular" %in% names(native)) native$singular
                  else rep(if (is.null(attr(native, "singular"))) FALSE
                           else as.logical(attr(native, "singular"))[1], n)
  ## a failed lme4::isSingular() is reported as singular = NA, never FALSE
  sing_check <- if (!is.null(model)) .singular_status(model)$check else NA_character_
  if (!is.na(sing_check)) singular_out <- rep(NA, n)

  core <- data.frame(
    type = .type_tag(kind), estimate = native$estimate,
    lower = native$lower, upper = native$upper,
    level = level_out,
    ## P_value: one value, or one per row (a vectorised ti_lmm call)
    P = rep_len(if (kind %in% c("ti", "TI")) P_value else NA_real_, n),
    sides = if ("sides" %in% names(native)) native$sides else rep("two.sided", n),
    method = method_out,
    construction = if ("construction" %in% names(native)) native$construction
                   else method_out,
    validation_class = rep("a", n),
    design = design_out,
    singular = singular_out, boundary = pick("boundary"),
    vg_floored = pick("vg_floored"), stringsAsFactors = FALSE
  )
  out <- cbind(eval_df, core); rownames(out) <- NULL

  ## diagnostics -> attribute (off the core shape, still retrievable)
  diag <- list()
  for (cn in c("df", "df_method", "df_rule", "ci_df_rule", "slope_ci_df_rule",
               "pi_df_rule", "ngm_arm", "slope_ngm_arm", "slope_pi_arm", "ngm_df_failed",
               "W", "se", "tau2_med", "s2e_med",
               "frac_boundary", "K", "df_resid", "phi1", "c_resid",
               "route_reason", "mls_bound", "n_na_draws", "mc_se_lower",
               "mc_se_upper", "vc_cov_route", "vc_cov_reason", "df_fallback_reason",
               "slope_pi_route_reason", "fv_df_lots", "gpq_two_sided",
               "limitation_flag", .step13b_cols)) {
    if (cn %in% names(native)) diag[[cn]] <- native[[cn]]
  }
  for (a in c("beta_hat", "n_E", "U", "Vhat_Y", "C1", "C2", "pi_df_fallback",
              "gpq_seed", "rng_kind", "mc_sections", "M")) {
    v <- attr(native, a); if (!is.null(v)) diag[[a]] <- v
  }
  if (!is.na(sing_check)) diag$singular_check <- sing_check
  grp <- if (!is.null(model)) .grouping_of(model) else NA_character_
  if (!is.null(attr(grp, "reason"))) diag$grouping_reason <- attr(grp, "reason")
  attr(out, "diagnostics") <- diag
  attr(out, "grouping") <- as.vector(grp)
  attr(out, "validation_notes") <- character(0)
  class(out) <- c("lmm_interval", "data.frame")
  out
}

#' @export
print.lmm_interval <- function(x, ...) {
  kind <- if (length(unique(x$type)) == 1L) unique(x$type) else "mixed"
  cat(sprintf("<lmm_interval> %s  (method = %s, construction = %s, design = %s)\n",
              kind, paste(unique(x$method), collapse = "/"),
              paste(unique(x$construction), collapse = "/"),
              paste(unique(x$design), collapse = "/")))
  core <- as.data.frame(x)[, !names(x) %in% c("design", "method", "construction"),
                           drop = FALSE]
  print(core, row.names = FALSE, ...)
  if (any(stats::na.omit(x$singular)) || any(stats::na.omit(x$boundary)) ||
        any(stats::na.omit(x$vg_floored))) {
    cat("Note: some rows come from a fit with a variance component at or near zero. ",
        "See the columns singular, boundary and vg_floored.\n", sep = "")
  }
  d <- attr(x, "diagnostics")
  if (length(d)) cat("Computation details (degrees of freedom, method used): ",
                     "attr(x, \"diagnostics\").\n", sep = "")
  vc <- x$validation_class
  cnt <- vapply(c("c", "b"), function(k) sum(vc %in% k), integer(1))
  cnt <- cnt[cnt > 0L]
  if (length(cnt)) {
    w <- c(c = "not validated (class c)", b = "validated with limitations (class b)")
    cat(sprintf(paste0("Validation: %s. Reasons: attr(x, \"validation_notes\"). ",
                       "Details: vignette(\"validation-summary\").\n"),
                paste(sprintf("%d row(s) %s", cnt, w[names(cnt)]), collapse = ", ")))
  }
  invisible(x)
}

#' Confidence interval for the mean of a population, from a linear mixed model
#'
#' One of the four interval verbs ([ci_lmm()], [pi_lmm()], [ti_lmm()],
#' [new_group_mean_lmm()]). `ci_lmm()` gives a confidence interval for the mean
#' response at `newdata`. The method depends on the random structure:
#' random-intercept
#' designs (including a fixed slope) use the expected-mean-square engine;
#' random-slope designs use a REML-based t-interval (`"reml"`). See [reintervals] and
#' `vignette("choosing-an-interval")` for the engine map, [reintervals-models]
#' for the design tags, and [lmm_predict()] for the unified entry point.
#'
#' @param model A fitted `lmerMod` (from [lme4::lmer()]).
#' @param newdata Row(s) giving the fixed-effect combination(s) to evaluate at.
#'   `NULL` uses the first model-frame row.
#' @param alpha,level The interval confidence, as a mutually-exclusive pair: give
#'   at most one. `level` is `1 - alpha`; the default is `alpha = 0.05` (95%).
#'   A vector of unique values (no `NA`) gives one block of rows per value (see
#'   Value). The validation studies tested the defaults of [ci_lmm()],
#'   [pi_lmm()] and [new_group_mean_lmm()] at confidence
#'   `r .tested_levels_text()` (0.95 in validation studies 1 and 2, the others in validation study
#'   3); at each tested level a default takes its class at that level
#'   (see Validation in [ci_lmm()]). Any
#'   other level (including one between tested levels) is not validated: the
#'   interval is computed, its rows are class c, and one message of class
#'   `reintervals_validation_message` is shown per session for each verb and
#'   untested level.
#' @param sides `"two.sided"` (default), `"lower"` or `"upper"`, or a vector
#'   of them (unique; one block of rows per side, see Value). A
#'   one-sided interval keeps the two-sided interval's center, variance, and df
#'   and uses `t_{1 - alpha}` in place of `t_{1 - alpha/2}` (except the GPQ
#'   new-group mean, whose limits are GPQ quantiles).
#' @param method `"auto"` (default) chooses the algorithm by structure; one of
#'   `"ems-mls"`, `"anova-mls"` (new-group mean only), `"reml"` (random-slope
#'   models) forces that method and errors if it is incompatible with the model.
#'   With `"reml"` the options of `lmm_interval_control()` choose the construction;
#'   the `method` column names the engine that computed each row
#'   (`"fv-anova"` for the default random-slope new-group mean).
#' @param control An [lmm_interval_control()] object (the GPQ `seed` and `M`,
#'   the df rules `ci_df`, `slope_ci_df` and `pi_df`, the random-slope
#'   prediction construction `slope_pi_method`, and the new-group-mean options
#'   `ngm_method` and `slope_ngm_method`; an option that does not apply to
#'   the model or verb is ignored and recorded as `"not_applicable"` in the
#'   diagnostics).
#'
#' @return An `lmm_interval` object (a data frame), one row per evaluation point
#'   for scalar `level` and `sides` (and `P`, for [ti_lmm()]). With vector
#'   arguments there is one row per combination of evaluation point x `sides` x
#'   `P` x `level`, the full cross product, in this order: the evaluation point
#'   varies fastest, then `sides`, then `P`, then `level`, each in the order
#'   given; the `sides`, `P` and `level` columns identify each row, and every
#'   per-row diagnostic is row-aligned. Columns, in order:
#'   \itemize{
#'     \item the eval-point column(s), named by the actual model predictor(s)
#'       (e.g. the time covariate for a slope model, or each `newdata` column);
#'     \item `type` (`"ci"`, `"pi"`, `"ti"`, or `"new_group_mean"`), `estimate`,
#'       `lower`, `upper`;
#'     \item `level` (the confidence, `1 - alpha`); `P` (content proportion ---
#'       the value for `ti`, `NA` for the coverage intervals); `sides`;
#'     \item `method`, the engine that computed the row: `"ems-mls"`,
#'       `"anova-mls"`, `"reml"` (the REML variance function of a
#'       random-slope fit: every random-slope confidence row, the
#'       `"reml"` prediction rows, the `"reml"` and `"broad-inference"`
#'       new-group-mean rows), `"fv-anova"` (the per-lot OLS lines of a
#'       random-slope fit: the `"fv-anova"` new-group-mean rows, the
#'       default, and the `"fv-anova"` prediction rows, also when chosen by
#'       `slope_pi_method = "hybrid"`), or `"gpq"` (every GPQ row, including
#'       `slope_ngm_method = "gpq"`);
#'     \item `construction`, the option or rule actually used on the row after
#'       defaults, caps, guards, fallbacks and reroute: on random-intercept
#'       confidence rows `"capped-kr"`, `"satterthwaite"`, `"kenward-roger"` or
#'       `"containment"`, and on prediction rows `"capped"`,
#'       `"francq-satterthwaite"`, `"containment"` or `"ratio-guard"`, each with
#'       the suffix `":containment"` where a cap, guard or fallback replaced its
#'       df by the containment df (e.g. `"capped-kr:containment"` where
#'       `df_C < df_KR`); on random-intercept new-group-mean rows
#'       `"package:<df_rule>"` (e.g. `"package:anova-satterthwaite"`) or the option
#'       (`"broad-inference"`,
#'       `"hts"`, `"classical"`); on random-slope rows `"k-minus-1"`,
#'       `"hessian-satterthwaite"`, `"kenward-roger"` (confidence), `"reml"`,
#'       `"fv-anova"`, `"hybrid:fv-anova"`, `"hybrid:reml"` (prediction),
#'       `"fv-anova"`, `"reml"`, `"broad-inference"`, `"gpq"` (new-group
#'       mean), with `":containment"` where the Hessian-Satterthwaite df fell
#'       back; on tolerance rows `"ems-mls"`, `"anova-mls"`, `"gpq-approx"`,
#'       `"gpq-content"` (two-sided GPQ) or `"gpq"` (one-sided GPQ); a row replaced
#'       by `reroute = TRUE` is `"gpq-content"`;
#'     \item `validation_class`, the validation class of the row: `"a"`
#'       (validated), `"b"` (validated with limitations) or `"c"` (not
#'       validated), the worst class of every source that applies to the row
#'       (see section "Validation classes" in [lmm_interval_control()]);
#'     \item `design` (the model class, whatever the method; see
#'       [reintervals-models]);
#'     \item the per-row flags `singular`, `boundary`, `vg_floored`.
#'       `boundary` is advisory (the interval does not depend on it): on the random-slope
#'       confidence, prediction and new-group-mean rows computed from the
#'       fitted variance components (every option but `"gpq"` and `"fv-anova"`)
#'       it is `TRUE` when some random-effect variance is below
#'       `1e-4` times the total variance, every term on the response scale
#'       (the intercept variance, the slope variance times the population
#'       variance of the observed times, and the residual variance), so it does
#'       not depend on the units of the response or of time; it is `FALSE` or
#'       `NA` on the other rows. `vg_floored` is `TRUE` when the between-lot
#'       variance at the evaluation point was computed as negative and set to
#'       zero. This variance cannot be negative on a valid fit, so the column
#'       is a guard against a numerically degenerate fit; it is `FALSE` or
#'       `NA` otherwise.
#'   }
#'   `attr(., "diagnostics")` is a list of engine-specific extras (degrees of
#'   freedom `df`; for the random-intercept confidence interval its source
#'   `df_method` --- `"satterthwaite"`, `"containment"`, or `"kenward-roger"`;
#'   for the random-slope tolerance interval the GPQ `route_reason`; for the
#'   random-slope confidence, prediction and new-group-mean intervals
#'   `vc_cov_route`, how the observed-information covariance of the variance
#'   parameters behind their Satterthwaite dfs was obtained --- `"default"`
#'   (the numerical REML Hessian at numDeriv's default relative step), `"retry-d1e-3"`
#'   (the default Hessian left the valid region, e.g. a strong
#'   intercept-slope correlation, and a retry with a 0.1% first step that stayed
#'   inside it was used) or `"unavailable"` (a singular fit, on which no
#'   Hessian is computed, as on the random-intercept path; no valid covariance;
#'   or, on a fit with a variance parameter below about 1.8e-5 of the residual
#'   variance, a covariance whose dfs changed by more than 1e-3 relative when
#'   the Hessian step was halved, or no valid covariance at all; the default
#'   dfs fall back to containment and
#'   `"broad-inference"` reports `NA` limits); the Hessian is taken on
#'   the variance parameters divided by the residual variance, so this field and
#'   every df are unchanged by the units of the response or of time; next to it
#'   `vc_cov_reason`, why that covariance is unavailable --- `NA` when it was
#'   obtained, else a phrase: `"singular fit: a variance component is estimated
#'   as zero"`, `"lme4::isSingular() failed, so the fit is treated as
#'   singular"`, `"the likelihood could not be evaluated near the estimates"`
#'   (the default and the retried Hessian both left the
#'   valid region of the variance parameters), `"the uncertainty of the variance
#'   components could not be computed reliably"` (the half-step check failed or,
#'   on a fit with a variance parameter below about 1.8e-5 of the residual
#'   variance, the Hessian gave no valid covariance), or `"the uncertainty of the
#'   variance components could not be computed"` (the Hessian is not positive
#'   definite or cannot be inverted); for the confidence, prediction
#'   and new-group-mean intervals (random intercept and random slope)
#'   `df_fallback_reason`,
#'   per row, why the default Satterthwaite df fell back to containment (e.g.
#'   a singular fit, `"the computed value is below 1"`, `"the computed value is
#'   not a finite number"`, or the `vc_cov_reason`; for `ngm_method =
#'   "broad-inference"`, why its df could not be formed, the
#'   rows with `NA` limits), `NA` where it did not, and `NA` with the options that
#'   have no fallback (`slope_ci_df = "kenward-roger"` / `"k-minus-1"`,
#'   `slope_ngm_method = "fv-anova"` / `"broad-inference"` / `"gpq"` and the
#'   `"fv-anova"` prediction rows; the `"reml"` new-group-mean and prediction
#'   rows carry the reason); on GPQ rows
#'   the number of draws `M`; standard
#'   error `se`; and any GPQ / ANOVA intermediates);
#'   `attr(., "grouping")` is the random-intercept topology (`"oneway"`,
#'   `"nested"`, `"crossed"`, or `NA` for slope models);
#'   `attr(., "validation_notes")` is a character vector with the text of each
#'   distinct reason for a class b or c row (the designs with low coverage and the
#'   lowest coverage), empty when every row is class a.
#'
#' @section Validation:
#' The default df rules are the ones selected in validation (validation studies 1 and
#' 2; `vignette("validation-summary")`): `ci_df = "capped-kr"` on
#' random-intercept models (Kenward-Roger standard error, df capped at the
#' containment df; it needs \pkg{pbkrtest}, an import) and
#' `slope_ci_df = "k-minus-1"` on random-slope models; both met the validation
#' criteria everywhere they were tested, including the fixed-slope designs with
#' single-observation lots, where the coverage of the Satterthwaite df of Francq,
#' Lin & Hoyer (2019) was too low. A non-default option of class b is class b on
#' every row, for the sides where the studies found low coverage, with a note naming
#' the designs and one `reintervals_validation_warning` per session (see section
#' "Validation
#' classes" in [lmm_interval_control()]).
#'
#' Validation studies 1 and 2 ran every confidence, prediction and new-group-mean
#' interval at confidence 0.95. Validation study 3 tested the defaults of the three
#' coverage verbs ([ci_lmm()], [pi_lmm()], [new_group_mean_lmm()]) at
#' `r .levels13c_text()`, from the stored replicates of the two studies. The
#' class of a default can differ by level: here
#' `r .level_classes_text(c("ci_df", "slope_ci_df"))`. At a tested level
#' other than 0.95, a default of class b there makes the rows of that level
#' class b, for the requested sides where it is class b, with a note naming
#' the level, the designs with low coverage at that level and the lowest coverage;
#' the 0.95 classes of the defaults are not carried over to the other levels.
#' The defaults are never signaled. The other options were not in the scope of
#' validation study 3: away from 0.95 their rows are class c, with one
#' `reintervals_validation_message` per session for each verb, option and level.
#' At any other `level` (or `alpha`) the three coverage verbs compute the
#' interval with the same construction and df; its rows are class c, with
#' one `reintervals_validation_message` per session for each verb and level
#' (`option = "level"`; the condition carries the untested `level` and the
#' `tested_levels`). The design warnings do not depend on the level.
#' [ti_lmm()] follows the same rule for pairs of content and confidence.
#'
#' The validation studies did not simulate these random-intercept designs, for which
#' the package has no variance decomposition: two crossed factors without their
#' interaction, three
#' grouping factors other than two crossed factors with their interaction
#' (e.g. three-level nesting, `(1 | a) + (1 | a:b) + (1 | a:b:c)`), and four or
#' more grouping factors. On these designs [ci_lmm()] and [pi_lmm()] compute
#' the interval, its rows are class c, and they signal one
#' `reintervals_design_warning` (also a `reintervals_validation_warning`) on
#' every call. The same warning, naming the design, is signaled by
#' [ci_lmm()], [pi_lmm()] and
#' [new_group_mean_lmm()] on a random intercept with nested or
#' crossed-with-interaction grouping factors and a fixed slope (one numeric
#' covariate varying within groups), which the validation studies did not simulate
#' either.
#'
#' More generally, every verb signals this warning, on every call and naming
#' the design, when the model's design is outside the simulated set: the
#' `r nrow(.validation_evidence$covered_designs)` design classes of the
#' `r .validation_evidence$meta$design$n_cells` designs simulated in the validation
#' studies. A design class is the random-effect structure, the fixed part
#' (intercept only, one between-group covariate, one within-group covariate,
#' or a fixed time slope, read from the column space of the fixed-effects
#' model matrix: `y ~ 0 + f` with `f` a factor is the design `y ~ 1 + f`)
#' and, where the choice of the method depends on it, the balance.
#' For example, a random intercept with a within-group covariate and another
#' covariate is class c with this warning. The covered classes are listed in
#' `vignette("validation-summary")`. A verb that refuses a design keeps its
#' error.
#'
#' @seealso [pi_lmm()], [ti_lmm()], [new_group_mean_lmm()], [lmm_predict()],
#'   [reintervals-models].
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
#' ci_lmm(fm, newdata = data.frame(Days = 0))
#' @export
ci_lmm <- function(model, newdata = NULL, alpha = NULL, level = NULL,
                   sides = "two.sided",
                   method = "auto", control = lmm_interval_control()) {
  old_verb <- .verb_enter("ci_lmm")
  on.exit(.verb_leave(old_verb), add = TRUE)
  .assert_lmm(model)
  .assert_control(control)
  ## B3: level / alpha and sides may be vectors (full cross product with the
  ## evaluation points)
  sides <- .resolve_sides(sides)
  ## boundary: public alpha/level -> internal coverage `level` (1 - alpha).
  lvl <- 1 - .resolve_alpha(alpha, level, vector = TRUE)
  .coverage_verb(model, newdata, kind = "CI", level = lvl, sides = sides,
                 method = method, control = control)
}

#' Prediction interval for a future observation of a linear mixed model
#'
#' One of the four interval verbs ([ci_lmm()], [pi_lmm()], [ti_lmm()],
#' [new_group_mean_lmm()]). `pi_lmm()` gives a prediction interval for one future
#' observation at `newdata`. The choice of the method and the arguments are as for
#' [ci_lmm()].
#'
#' @inheritParams ci_lmm
#' @inherit ci_lmm return
#' @section Validation:
#' On random-intercept models the default `pi_df = "capped"` (the Francq et
#' al. 2019 center and variance, df capped at the containment df) met every
#' validation criterion in validation study 2. The coverage of the uncapped df of
#' Francq, Lin & Hoyer (2019), `"francq-satterthwaite"`, was too low with few
#' top-level groups and a dominant between-group variance; it is class b. On
#' random-slope
#' models no construction passed (validation study 2) and the default stays
#' `slope_pi_method = "reml"`. On random-intercept designs without a variance
#' decomposition and on nested or crossed-with-interaction random intercepts with a
#' fixed
#' slope (see [ci_lmm()]) the rows are class c with a
#' `reintervals_design_warning` on every call, as on every other design
#' outside the simulated set.
#' At a confidence level the validation studies did not test (they tested
#' `r .tested_levels_text("pi_lmm")`), the rows are class c, with one
#' `reintervals_validation_message` per session (see [ci_lmm()]). By level
#' and side, `r .level_classes_text(c("pi_df", "slope_pi_method"))`.
#' @section Known limitation (random-slope prediction interval):
#' At confidence 0.95, on every random-slope fit (singular or not), the
#' default `slope_pi_method = "reml"` is class b, for the sides where it is
#' class b at 0.95 (all three), with the note of `"slope_pi_method:reml"` in
#' `attr(x, "validation_notes")`; as a default it signals nothing. Low coverage at
#' 0.95 also occurred on non-singular fits
#' (`r .slope_pi_95_text()`). The note names the designs with low coverage in
#' validation studies 1 and 2 for the requested sides with the lowest coverage, the
#' coverage on singular fits in validation study 1, and the alternative
#' `slope_pi_method = "hybrid"` (fv-anova on singular fits, `"reml"`
#' otherwise) with its own designs with low coverage
#' (`r .warn_text_example("slope_pi")`). The interval is unchanged. At
#' `r .levels13c_text()` the class of `"reml"` comes from the results at that level
#' (validation study 3), where low coverage also occurred on non-singular fits: the
#' rows
#' of every random-slope fit are class b at that level, for the sides where
#' `"reml"` is class b there, and the note names the level, the designs and the
#' lowest coverage.
#' @seealso [ci_lmm()], [ti_lmm()], [new_group_mean_lmm()], [lmm_predict()],
#'   [reintervals-models].
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
#' pi_lmm(fm, newdata = data.frame(Days = 0))
#' @export
pi_lmm <- function(model, newdata = NULL, alpha = NULL, level = NULL,
                   sides = "two.sided",
                   method = "auto", control = lmm_interval_control()) {
  old_verb <- .verb_enter("pi_lmm")
  on.exit(.verb_leave(old_verb), add = TRUE)
  .assert_lmm(model)
  .assert_control(control)
  ## B3: level / alpha and sides may be vectors (full cross product with the
  ## evaluation points)
  sides <- .resolve_sides(sides)
  ## boundary: public alpha/level -> internal coverage `level` (1 - alpha).
  lvl <- 1 - .resolve_alpha(alpha, level, vector = TRUE)
  .coverage_verb(model, newdata, kind = "PI", level = lvl, sides = sides,
                 method = method, control = control)
}

#' New-group-mean (CInew / new-batch-mean) interval
#'
#' One of the four interval verbs: an interval for the mean of one new,
#' as-yet-unobserved group/batch (the CInew / new-batch-mean interval). Its
#' coverage is `level`/`alpha`, so it carries no content `P` (unlike
#' [ti_lmm()]).
#'
#' @section Target:
#' The target is the **true** mean of a new innermost cell: a new group in a
#' one-way design, a new B-within-A cell in a nested design, a new (a, b) cell
#' in a crossed design; for the fixed-slope and random-slope designs, the true
#' mean of a new lot at `t0`.
#'
#' @section Constructions:
#' The interval is `center +/- t_df * sqrt(W)`, with `W`, `df` and the rule
#' reported in `attr(., "diagnostics")` (`W`, `df`, `df_rule`):
#' \itemize{
#'   \item fixed slope (one grouping factor, any balance): the unweighted
#'     lot-mean (Montes) center `Yhat(t0)` with
#'     `W = S2_L (1 + 1/I) + S2_E (t0 - tbar)^2 / S_tt` and a Satterthwaite df
#'     on the two mean squares (`df_rule = "anova-satterthwaite"`, method
#'     `"anova-mls"`);
#'   \item intercept-only one-way: the unweighted mean of group means with
#'     `W = S2_L (1 + 1/I)` and `df = I - 1` (`"anova-single"`,
#'     `"anova-mls"`);
#'   \item nested, and one-way with other fixed effects:
#'     `W = V_F + sum_j k_j EMS_j` over the random terms (REML-implied expected
#'     mean squares, synthesis coefficients when unbalanced) with the top
#'     factor's df `A - 1` (`"top-factor"`, `"ems-mls"`);
#'   \item crossed with interaction: the same `W`, with a Satterthwaite df in
#'     which `V_F` is attached to the two main-effect terms
#'     (`"satterthwaite-vf"`, `"ems-mls"`), falling back to the containment df
#'     `min(A, B) - 1` (`"containment"`) when that df is undefined or below 1;
#'   \item random slope, `slope_ngm_method = "reml"` (the default `"fv-anova"` is
#'     under *Options and validation*): the
#'     REML-based t-interval
#'     \eqn{\mu(t_0) \pm t_{\nu_G}\sqrt{V_F + V_G}} (`"reml"`), with
#'     \eqn{\nu_G} the Satterthwaite df of \eqn{V_G} alone, falling back to
#'     the containment df `K - 2` (`"containment"`) when it is unavailable or
#'     below 1 (the Satterthwaite df of \eqn{V_F + V_G}, usually larger,
#'     is the option `slope_ngm_method = "broad-inference"`).
#' }
#' A design without a closed-form variance decomposition (two crossed factors
#' without their interaction term, three grouping factors other than two
#' crossed factors with their interaction, or four or more grouping factors) is
#' an error.
#' One-sided intervals (`sides = "lower"` / `"upper"`) use the same center, `W`,
#' and df with `t_{1 - alpha}`.
#'
#' @section Options and validation:
#' [lmm_interval_control()] selects the construction: `ngm_method`
#' (`"package"`, the default, `"broad-inference"`, `"hts"`, `"classical"`) on
#' random-intercept models and `slope_ngm_method` (`"fv-anova"`, the default,
#' `"reml"`, `"broad-inference"`, `"gpq"`) on
#' random-slope models (see there for the formulas and the class of each
#' value). The option used is recorded as `attr(., "diagnostics")$ngm_arm` /
#' `$slope_ngm_arm` and in the `construction` column. The option `"gpq"` reports
#' `df = NA`, the Monte-Carlo SE of each limit (`mc_se_lower`, `mc_se_upper`)
#' and `gpq_seed`; `"broad-inference"` (both models) reports `ngm_df_failed`.
#' The random-slope default `"fv-anova"` needs two distinct time points per
#' lot (an error of class `reintervals_error_time_points` otherwise; `"reml"`
#' accepts such lots).
#'
#' On a random intercept with nested or crossed-with-interaction grouping
#' factors and a fixed slope (one numeric covariate varying within groups),
#' which the validation studies did not simulate, the interval is computed, its rows
#' are class c, and it signals a `reintervals_design_warning` on every call,
#' naming the design (see [ci_lmm()]), as on every other design outside the
#' simulated set.
#' At a confidence level the validation studies did not test (they tested
#' `r .tested_levels_text("new_group_mean_lmm")`), the rows are class c, with
#' one `reintervals_validation_message` per session (see [ci_lmm()]). By level
#' and side, `r .level_classes_text(c("ngm_method", "slope_ngm_method"))`.
#'
#' @section Known limitation (fixed-slope designs with few lots):
#' The random-intercept default `ngm_method = "package"` is
#' `r .class_word("ngm_method", "package")` at confidence 0.95: on a fixed-slope model (random intercept, one time covariate)
#' with at most `r .warn_text_example("ngm_lots")` lots its rows are class b
#' (note `"ngm_method:package"`) for the sides where validation study 1 found low
#' coverage; the note names the designs and the lowest coverage
#' (`r .warn_text_example("ngm_range")`). At `r .levels13c_text()` the lot count and
#' the designs are those with low coverage at that level (validation study 3; the
#' largest lot count with low coverage is `r .level_ngm_lots_text()`), for the
#' sides where `"package"` is class b at that level. The classes of the other
#' options are listed in [lmm_interval_control()].
#'
#' @inheritParams ci_lmm
#' @inherit ci_lmm return
#' @seealso [ci_lmm()], [pi_lmm()], [ti_lmm()], [lmm_predict()],
#'   [reintervals-models].
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 + Days | Subject),
#'                  data = lme4::sleepstudy)
#' new_group_mean_lmm(fm, newdata = data.frame(Days = 5))
#' @export
new_group_mean_lmm <- function(model, newdata = NULL, alpha = NULL, level = NULL,
                               sides = "two.sided",
                               method = "auto",
                               control = lmm_interval_control()) {
  old_verb <- .verb_enter("new_group_mean_lmm")
  on.exit(.verb_leave(old_verb), add = TRUE)
  .assert_lmm(model)
  .assert_control(control)
  ## B3: level / alpha and sides may be vectors (full cross product with the
  ## evaluation points)
  sides <- .resolve_sides(sides)
  ## boundary: public alpha/level -> internal coverage `level` (1 - alpha).
  lvl <- 1 - .resolve_alpha(alpha, level, vector = TRUE)
  .coverage_verb(model, newdata, kind = "new_group_mean", level = lvl,
                 sides = sides, method = method, control = control)
}

## shared body for the three coverage verbs: dispatch via the engine entry
## (.interval_lmm) then stamp harmonized provenance. method tags: slope ->
## "reml" (already on the row; "reml-mls" until 1.0.0); EMS -> "ems-mls".
.coverage_verb <- function(model, newdata, kind, level, sides, method, control) {
  ## the validation notes of this call (validation-notices.R)
  vn <- .vn_open()
  on.exit(.vn_close(vn), add = TRUE)
  if (identical(method, "reml-mls") && .has_random_slope(model)) {
    .abort("method = \"reml-mls\" is not available for confidence, prediction and ",
           "new-group-mean intervals of a random-slope model. Use method = \"auto\" or ",
           "method = \"reml\" (t intervals from the REML fit).",
           class = "reintervals_error_method")
  }
  if (!identical(method, "auto")) {
    ok <- if (.has_random_slope(model)) "reml"
          else if (kind == "new_group_mean" && .ngm_uses_anova(model)) "anova-mls"
          else "ems-mls"
    if (!method %in% ok) {
      .abort(sprintf("method = \"%s\" is not available for this interval on a %s. ",
                     method, .model_words(model)),
             sprintf("Use method = \"auto\" or method = \"%s\".", ok),
             class = "reintervals_error_method")
    }
  }
  ## slope models: newdata must carry a usable time column; warn (once) when a
  ## requested t0 lies outside the observed time range
  .slope_newdata_guard(model, newdata)
  ## The 0.2.0 warnings on the single-observation fixed-slope CI / PI and on
  ## the Francq PI with few top-level groups described the 0.2.0 defaults; in
  ## 1.0.0 those regions are part of the class-b warnings of the arms that
  ## fail there (ci_df = "satterthwaite", pi_df = "francq-satterthwaite"),
  ## and the new defaults pass there (validation-policy.R).
  applied <- .applied_arms(model, kind, control)
  ## the arm classes of steps 13 and 13b hold at confidence 0.95 (the rows at
  ## 0.95); the other levels are .note_level_classes() below
  at95 <- .has_level(level, 0.95)
  if (at95) .note_arms(applied, sides, control)
  ## B3: one row per evaluation point x sides x level (evaluation point
  ## fastest, then sides, then level). The GPQ new-group-mean arm evaluates
  ## every combination on one draw set (one call); the other engines loop
  ## their scalar code over the combinations, with warnings once per call.
  combos <- .combo_grid(sides = sides, level = level)
  gpq_vec <- kind == "new_group_mean" &&
    identical(unname(applied["slope_ngm_method"]), "gpq")
  if (nrow(combos) == 1L || gpq_vec) {
    out <- .interval_lmm(model, newdata = newdata, kind = kind, level = level,
                         sides = sides, control = control, applied = applied)
  } else {
    blocks <- .loop_combos(nrow(combos), function(j)
      .interval_lmm(model, newdata = newdata, kind = kind,
                    level = combos$level[j], sides = combos$sides[j],
                    control = control, applied = applied))
    out <- .bind_natives(blocks)
  }
  ## a design outside the simulated set (a design the verb refuses keeps its
  ## error only: the notes are resolved on a finished result)
  .note_uncovered_design(model)
  ## a confidence level at which the validation studies did not run the verb
  .note_untested_level(kind, level)
  ## the classes of the arms at the step-13c levels (0.80, 0.90, 0.99)
  .note_level_classes(model, kind, applied, sides, level)
  .warn_df_fallback(out, model, kind, applied)
  if (at95) .note_default_limitations(model, kind, applied, sides, out)
  if (kind == "new_group_mean" && identical(unname(applied["slope_ngm_method"]), "gpq"))
    .note_M(control$M)
  ## the arm or rule actually used on each row; `method` is the engine that
  ## computed the row (e.g. "fv-anova" on the per-lot OLS rows), as set by it
  out$construction <- .construction_coverage(out, model, kind, applied)
  ## the step-13b CI / PI diagnostics, NA where the engine does not set them
  ## (random-slope rows: ci_df / pi_df do not apply)
  new_cols <- switch(kind, CI = c("df_KR", "df_C", "ci_cap_binds"),
                     PI = c("df_F", "df_C", "pi_guard_fired", "pi_cap_binds"), character(0))
  for (cn in setdiff(new_cols, names(out)))
    out[[cn]] <- if (cn %in% c("ci_cap_binds", "pi_guard_fired", "pi_cap_binds")) NA else NA_real_
  ## the df arm of every option: the value applied here, or "not_applicable"
  for (r in names(rules <- .arm_rules(applied))) out[[r]] <- rules[[r]]
  tag <- if (.has_random_slope(model)) NULL else "ems-mls"   # slope row already tagged
  .vn_finalize(.unify_intervals(out, model, kind = kind, method_tag = tag), vn)
}

## The `construction` column of a coverage-verb result: the arm (or the rule
## of the default construction) actually used on each row, with
## ":containment" where a cap, guard or fallback replaced the arm's df by the
## containment df.
##   random intercept CI: "capped-kr", "satterthwaite", "kenward-roger",
##     "containment" (+ ":containment")
##   random intercept PI: "capped", "francq-satterthwaite", "containment",
##     "ratio-guard" (+ ":containment")
##   random intercept NGM: "package:<df_rule>" (the 0.2.0 constructions) or
##     the arm ("broad-inference", "hts", "classical")
##   random slope CI: "k-minus-1", "hessian-satterthwaite" (+ ":containment"),
##     "kenward-roger"
##   random slope PI: "reml" (+ ":containment"), "fv-anova", "hybrid:fv-anova",
##     "hybrid:reml" (+ ":containment")
##   random slope NGM: "fv-anova", "reml" (+ ":containment"),
##     "broad-inference", "gpq"
.construction_coverage <- function(out, model, kind, applied) {
  n <- nrow(out)
  col <- function(cn) if (cn %in% names(out)) out[[cn]] else rep(NA, n)
  sfx <- function(arm, cont) ifelse(cont %in% TRUE & arm != "containment",
                                    paste0(arm, ":containment"), arm)
  if (.has_random_slope(model)) {
    opt <- switch(kind, CI = "slope_ci_df", PI = "slope_pi_method",
                  new_group_mean = "slope_ngm_method")
    arm <- applied[[opt]]
    cont <- col("df_rule") %in% "containment"
    if (kind == "PI") {
      used <- ifelse(col("method") %in% "fv-anova", "fv-anova", "reml")
      base <- if (arm == "hybrid") paste0("hybrid:", used) else used
      return(sfx(base, cont & used == "reml"))
    }
    return(sfx(rep(arm, n), cont))
  }
  if (kind == "CI") {
    arm <- applied[["ci_df"]]
    return(sfx(rep(arm, n), col("df_method") %in% "containment"))
  }
  if (kind == "PI") {
    ## the cap or guard replaced the Francq df by df_C (pi_cap_binds, beyond a
    ## tie: .df_cap_binds), or the Francq df fell back to df_C
    arm <- applied[["pi_df"]]
    cont <- (col("pi_guard_fired") %in% TRUE & col("pi_cap_binds") %in% TRUE) |
      !is.na(col("df_fallback_reason"))
    return(sfx(rep(arm, n), cont))
  }
  arm <- if ("ngm_method" %in% names(applied)) applied[["ngm_method"]] else "package"
  if (arm == "package") paste0("package:", col("df_rule")) else rep(arm, n)
}

#' Unified interface to the four interval verbs
#'
#' A predict-style wrapper over the four interval verbs ([ci_lmm()], [pi_lmm()],
#' [ti_lmm()], [new_group_mean_lmm()]), selected by `interval`. This is a plain
#' function, not an S3 method --- it does not override `lme4`'s
#' `predict.merMod`.
#'
#' @inheritParams ti_lmm
#' @param interval Which interval: `"confidence"`, `"prediction"`, `"tolerance"`,
#'   or `"new_group_mean"`.
#' @param P,over Content proportion and tolerance target; honored only for
#'   `interval = "tolerance"` (forwarded to [ti_lmm()]; `P` may be a vector,
#'   as there). Supplying a non-default `P`/`over` with any other `interval` is
#'   an error.
#' @inherit ci_lmm return
#' @seealso [ci_lmm()], [pi_lmm()], [ti_lmm()], [new_group_mean_lmm()],
#'   [reintervals-models].
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)
#' lmm_predict(fm, interval = "confidence", newdata = data.frame(Days = 0))
#' @export
lmm_predict <- function(model,
                        interval = c("confidence", "prediction", "tolerance",
                                     "new_group_mean"),
                        newdata = NULL, P = 0.95,
                        over = c("observation", "group_mean"),
                        alpha = NULL, level = NULL,
                        sides = "two.sided",
                        method = "auto", control = lmm_interval_control()) {
  old_verb <- .verb_enter("lmm_predict")
  on.exit(.verb_leave(old_verb), add = TRUE)
  .assert_lmm(model)
  .assert_control(control)
  interval <- .match_choice(interval, eval(formals(sys.function())$interval), "interval")
  sides    <- .resolve_sides(sides)
  over     <- .match_choice(over, c("observation", "group_mean"), "over")
  if (interval != "tolerance" && (!isTRUE(all.equal(P, 0.95)) ||
        over != "observation")) {
    .abort("`P` and `over` apply only to tolerance intervals. Remove them, or use ",
           "interval = \"tolerance\".",
           class = "reintervals_error_input")
  }
  switch(interval,
    confidence     = ci_lmm(model, newdata, alpha, level, sides, method, control),
    prediction     = pi_lmm(model, newdata, alpha, level, sides, method, control),
    new_group_mean = new_group_mean_lmm(model, newdata, alpha, level, sides,
                                        method, control),
    tolerance      = ti_lmm(model, newdata, P = P, over = over, alpha = alpha,
                            level = level, sides = sides, method = method,
                            control = control)
  )
}
