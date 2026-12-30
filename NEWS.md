# reintervals 1.0.0

Development version, not yet on CRAN; preview builds report version 0.2.0.9000.

The 1.0.0 defaults and validation classes follow three simulation studies, each with
its design and pass rule fixed in writing before its results were seen; studies 2 and
3 were designed after the results of study 1. Study 1 covers the methods as published,
study 2 the 1.0.0 defaults on fresh data, and study 3 the confidence levels.
`vignette("validation-summary")` gives the designs, the decision rule, the
class of every option and the measured coverage of every limitation; its
numbers, the numbers below and those in the validation notes are computed from the
study decision files by `data-raw/validation/make_evidence.R`.

## Default changes (numbers change)

* **`ci_df = "capped-kr"` is the default** for the random-intercept
  confidence interval (was `"satterthwaite"`; validation study 2: it passes on
  every side, the 0.2.0 default and Kenward-Roger do not). The standard error
  is the Kenward-Roger one (`pbkrtest::vcovAdj()`) and the df is
  `min(df_KR, df_C)`, the Kenward-Roger df capped at the containment df.
  **What changes for users:** every random-intercept CI changes (KR standard
  error in place of the unadjusted one), and the CI is **wider where the cap
  binds** (54.1% of the validation-study-2 rows, a df tie with the containment df counting
  as not binding; median width ratio to Kenward-Roger 1.011,
  range 1.000-2.051, two-sided; 1.008, range 1.000-1.686, one-sided).
  **pbkrtest moves from Suggests to Imports.** A Kenward-Roger computation
  that fails on a fit (`vcovAdj()` or `Lb_ddf()` errors, or a non-finite df)
  stays an error of class `reintervals_error_numerical`, never a silent
  fallback; it did not occur on any of the 1,605,000 `capped-kr` rows of validation study
  2.
* **`pi_df = "capped"` is the default** for the random-intercept prediction
  interval (was `"francq-satterthwaite"`; validation study 2): the Francq et
  al. (2019) center and variance with `df = min(df_F, df_C)`. **What changes:**
  the PI is **wider where the cap binds** (75.9% of the validation-study-2 rows; median width
  ratio to the Francq df 1.099, range 1.001-1.753, two-sided; 1.076, range
  1.001-1.551, one-sided) and identical elsewhere.
* **`slope_ci_df = "k-minus-1"` is the default** for the random-slope
  confidence interval (was `"hessian-satterthwaite"`; validation study 1: all three
  options pass, and `"k-minus-1"` is the one selected in 24 of 29 groups of designs
  one-sided and
  23 of 29 two-sided). **What changes:** df = `K - 1`; the interval is
  usually slightly narrower (median width ratio 0.977, range 0.357-1.059,
  two-sided), much narrower where the Hessian-Satterthwaite df fell back to
  `K - 2` with few lots.
* **`slope_ngm_method = "fv-anova"` is the default** for the random-slope
  new-group-mean interval (was `"reml"`; validation study 1: the only option that
  passes).
  **What changes:** median width ratio to `"reml"` 1.009, range
  0.391-3.273, two-sided, and **a lot with fewer than two distinct time
  points is now an error** of class `reintervals_error_time_points` (the
  0.2.0 default accepted it; use `slope_ngm_method = "reml"` there, validated
  with limitations).
* Unchanged defaults: `slope_pi_method = "reml"` (validation study 2: no option
  passes), `ngm_method = "package"`, `gpq_two_sided = "approx"`, the choice of the
  tolerance interval (`method = "auto"`), `reroute = FALSE`.
* The tolerance intervals, the GPQ intervals and every call with an explicit option
  are unchanged (bit-identical to the development version before the
  switch, apart from the new `construction` column and the warnings).
* The `reintervals_warning_df_fallback` message now names the rule without
  calling it the default ("the Satterthwaite df could not be used").

## Messages, notes and errors

* **Messages, warnings, validation notes and errors are rewritten in plain
  language.** They say what happened, why it matters and what to do, name the
  design in observable terms, and give the lowest coverage with its nominal
  level. The warning for an option validated with limitations is one line with
  the worst case; `attr(x, "validation_notes")` holds the full list. The
  studies are called validation study 1 (methods as published), 2 (the 1.0.0
  defaults on fresh data) and 3 (confidence levels). The phrases in the
  `df_fallback_reason`, `vc_cov_reason`, `singular_check`,
  `grouping_reason`, `slope_pi_route_reason` and `reroute_reason` diagnostics
  changed too. The condition classes are unchanged, except as follows.
* **An invalid `sides`, `over`, `method` or `interval` is now an error of
  class `reintervals_error_input`** that names the argument and its valid
  values (it was an unclassed error of `match.arg()`).
* **A `control` that was not created with `lmm_interval_control()` is an error
  of class `reintervals_error_input`** in every function that takes one; a
  plain list was accepted before.
* **Errors name the function the user called**, for example
  `Error in ti_lmm()`, whichever internal computation raised them.
* **`ti_anova_raw()` reports the validation class and notes of the matching
  `ti_lmm()` call**: the two-sided interval on fixed-slope data and any
  two-sided interval beyond the observed time range are class b, and one-sided
  limits on clean balanced fixed-slope data are class c. It returned class a
  on every row before. `ti_gpq_raw()` already followed `ti_lmm()`.
* The note on two-sided tolerance intervals beyond the observed range of the
  covariate now takes its lowest coverage from the settings evaluated beyond
  the range only.

## Validation classes and warnings

* **Validation classes are reported in the result; targeted notices replace
  per-call warnings.** Every verb (`ci_lmm()`, `pi_lmm()`, `ti_lmm()`,
  `new_group_mean_lmm()`, `lmm_predict()`) and the raw engines return a
  `validation_class` column next to `construction`: `"a"` (validated), `"b"`
  (validated with limitations) or `"c"` (not validated), the worst class of
  every source that applies to the row. `attr(x, "validation_notes")` holds
  the text of each distinct reason (empty when every row is class a), and
  printing a result adds a footer line when some row is class b or c. The
  classes come from the same evidence as the warnings of the development
  versions. A default is never signaled, whatever its class. A confidence
  level outside the tested set, a non-default option at a level other than
  0.95, or a tolerance interval at a pair of content and confidence outside the
  tested pairs, gives one message of class `reintervals_validation_message` per
  session for each verb, option and level (or pair);
  `options(reintervals.validation_messages = FALSE)` silences these messages
  and nothing else. A requested non-default option of class b or c (in `control` or
  by `method`) gives one warning of class
  `reintervals_validation_warning` per session for each option and value. A
  design outside the simulated set gives a warning of class
  `reintervals_design_warning` (also a `reintervals_validation_warning`) on
  every call. Refused designs and options keep their errors. The condition
  classes `reintervals_warning_limitation` (now only the zero pooled
  within-lot residual sum of squares of the random-intercept GPQ) and
  `reintervals_warning_unvalidated` (removed) of the development versions
  no longer carry the validation classes. The section "Validation classes"
  of `?lmm_interval_control` has the table.
* **No design in which a default had low coverage is reported as class a.** In some
  designs nothing in the call or the fit shows that a default can have low coverage,
  because this depends on the true variances: the two-sided tolerance interval of
  `method = "auto"` with `anova-mls` on fixed-slope designs and with `ems-mls` on
  nested designs with a within-group covariate, and the two-sided random-slope GPQ
  group-mean
  interval at confidence 0.95 (also `ti_gpq_raw()` with
  `c_resid = 0`). Every row of these defaults in these designs is now class b, for
  the side, target and confidence concerned, silently, with a note saying why; the
  notes of the observable signs are kept. In other designs the same defaults are
  class b only where a sign shows it. The vignette section
  that describes them is *Where low coverage
  cannot be detected from the data*. The interval values are unchanged.
* Every non-default option value is now in one of three classes, computed from the
  study results: **validated** (class a), **validated with limitations** (class b on
  every row, whatever the design, for the sides, targets and confidence levels where
  the studies found low coverage, with a note naming the designs and the lowest
  coverage) and **not validated** (class c: `reroute = TRUE`,
  `pi_df = "ratio-guard"` with `pi_df_ratio` outside [1.25, 1.5], `M` below
  20000 (a larger `M` only reduces the Monte-Carlo error and is not
  reported), one-sided limits of a forced MLS engine). Defaults are classed by
  region: class b only where the studies found low coverage, and on every row of a
  design where that region cannot be detected from the data. For example
  `ci_df = "kenward-roger"` is class b; `slope_ci_df =
  "hessian-satterthwaite"`, `pi_df = "containment"` and `ngm_method =
  "classical"` are class a. The warning field `limitation` is
  `"<option>:<value>"`.
* Class b defaults (silent): the random-slope prediction interval
  on every random-slope fit (`limitation = "slope_pi_method:reml"`, with
  `slope_pi_method = "hybrid"` as the alternative); the
  random-intercept new-group mean on fixed-slope designs with few lots
  (`"ngm_method:package"`); the two-sided MLS tolerance interval at an
  evaluation point beyond the observed range of a covariate
  (`"ti_mls_extrapolation"`, which names `method = "gpq"` with
  `gpq_two_sided = "content"` as validated there and `reroute = TRUE` as not
  validated). A forced MLS engine that `"auto"` would not use is class b two-sided,
  class c one-sided, with one validation
  warning per session.
* `method = "gpq"` on random-intercept models and `gpq_two_sided =
  "content"` are validated with limitations (validation study 2); the GPQ limitation
  flags now come from the evidence, and the flagged rows are class b. New flags
  `"gpq_ri_group_mean"` (random-intercept group-mean target),
  `"gpq_ri_observation"` (two-sided `"approx"`, random intercept) and
  `"gpq_one_sided_observation"` (random-slope upper one-sided limits at
  confidence 0.95, validation study 1). The random-intercept one-sided
  observation-target limits pass in validation study 2 and carry no flag.
* **Removed:** the provisional MLS tolerance-interval predicate warning
  (`ti_R > ti_warn_R` and `ti_df_T >= ti_warn_dfT`; validation study 2
  validated no threshold), the controls `ti_warn_R` and `ti_warn_dfT` and the
  diagnostics field `ti_warn_fired`. `ti_R` and `ti_df_T` stay as
  diagnostics. The 0.2.0 warnings on the single-observation fixed-slope CI /
  PI and on the Francq PI with five or fewer top-level groups are removed:
  the new defaults pass there, and these designs are part of the class-b notes
  of `ci_df = "satterthwaite"` and `pi_df = "francq-satterthwaite"`.
* **New design warning on three designs** that the validation studies did not
  simulate: `ci_lmm()` and `pi_lmm()` (and
  `lmm_predict()` through them) on a random-intercept model that is crossed
  without its interaction term, has three grouping factors other than two
  crossed factors with their interaction (e.g. three-level nesting,
  `(1 | a) + (1 | a:b) + (1 | a:b:c)`), or has four or more grouping
  factors. Class c and one warning on every call, naming the design; the
  interval values are unchanged. `ti_lmm()` and `new_group_mean_lmm()` still
  signal an error of
  class `reintervals_error_design` on these designs.
* **New design warning on nested and
  crossed-with-interaction random intercepts with a fixed slope** (one numeric
  covariate varying within groups), which the validation studies did not simulate
  either: `ci_lmm()`, `pi_lmm()` and `new_group_mean_lmm()` (and
  `lmm_predict()` through them). Class c and one warning on every call,
  naming the design and pointing to `vignette("validation-summary")`; the
  interval values are
  unchanged. `ti_lmm()` refuses these designs (below).
* **Designs outside the simulated set now warn.** The hard-coded design
  checks above are replaced by a list of covered design classes: the 14 classes of
  the 305 designs of validation studies 1 and 2 (random-effect structure;
  intercept only, one between-group covariate, one within-group covariate or
  a fixed time slope, read from the column space of the fixed-effects model
  matrix, so that `y ~ 0 + f` with `f` a factor is the design `y ~ 1 + f`;
  balance where the choice of the method depends on it), computed by
  `data-raw/validation/make_evidence.R` and listed in
  `vignette("validation-summary")`. All four verbs report class c and signal
  `reintervals_design_warning` on every call, naming the design, on a
  model whose class is not in the list, for example a random intercept with
  a within-group covariate and another covariate, a nested random intercept
  with a between-group covariate, or a random slope with an added random
  intercept of another factor (six new class-c design rows). A verb that
  refuses a design keeps its error; the interval values are unchanged.
* **Confidence levels outside the simulated set are class c.** Validation studies 1
  and 2 ran every confidence, prediction and new-group-mean interval at confidence
  0.95. `ci_lmm()`, `pi_lmm()` and `new_group_mean_lmm()` (and
  `lmm_predict()` through them) report class c for the rows of a requested
  `level` (or `1 - alpha`) that is not a tested level, including a level
  between tested ones, with one `reintervals_validation_message` per session
  for each verb and level (option `"level"`); the condition
  carries the untested levels and the tested ones, read from the evidence
  (`data-raw/validation/make_evidence.R`, new class-c row "level"). The
  interval values are unchanged: the df does not depend on the level, which
  enters only through the t quantile.
* **Pairs of content and confidence outside the simulated set are class c.** The
  validation studies ran tolerance intervals at the pairs (`P`/`level`) 0.90/0.95,
  0.95/0.90, 0.95/0.95 and 0.99/0.95. `ti_lmm()` (and `lmm_predict()` through it),
  `ti_anova_raw()` and `ti_gpq_raw()` report class c for the rows at any other pair,
  for every method, side and target, with one `reintervals_validation_message` per
  session for each function and pair (option `"P and level"`; the condition carries
  the pair and the tested pairs, read from the evidence, new class-c row
  "P and level"). The interval values are unchanged.
* **Validation at confidence 0.80, 0.90 and 0.99 (validation study 3).** A third
  simulation study tested the six defaults of `ci_lmm()`, `pi_lmm()`
  and `new_group_mean_lmm()` at these levels by recomputing the stored
  validation study 1 and validation study 2 replicates (with new reruns where the decision needed
  them). These levels are now tested and are not class c by level.
  The class of a default can differ by level: `slope_ci_df = "k-minus-1"`
  (class a at 0.95) is validated with limitations at 0.80 (two-sided) and 0.90
  (lower side), and `slope_pi_method = "reml"` and `ngm_method = "package"`
  are validated with limitations at every tested level. The rows of a
  class-b default are class b, with a note naming the level, the designs with low
  coverage at that level and the lowest coverage; the 0.95 classes are not
  carried to the other levels. Non-default options away from 0.95 are class c,
  with one `reintervals_validation_message` per session. The classes are
  read from the evidence
  (`data-raw/validation/make_evidence.R`, tables `level_classes` and
  `level_warn`); the interval values are unchanged.
* **The random-slope prediction interval is class b on every random-slope fit
  at 0.95.** The limitation of `slope_pi_method = "reml"` (the default)
  at confidence 0.95 applied to singular fits only (`limitation =
  "slope_pi_singular"` in the release candidates). Low coverage at 0.95 also occurred on
  non-singular fits, so it now applies to every random-slope fit, for all three sides, as at 0.80, 0.90 and 0.99, with
  `limitation = "slope_pi_method:reml"`. The note names the designs with low
  coverage in validation studies 1 and 2 with the lowest coverage and keeps the
  validation study 1 coverage on singular fits and the `"hybrid"` alternative. These
  results are no longer listed under *Where low coverage cannot be
  detected from the data* in `vignette("validation-summary")`. The classes, regions and interval values
  are unchanged.

## New output column

* **`construction`**, a universal column of every result (after `method`):
  the option or rule actually used on the row after defaults, caps, guards,
  fallbacks and reroute, e.g. `"capped-kr"` / `"capped-kr:containment"`
  (cap binds), `"capped"` / `"capped:containment"`, `"k-minus-1"`,
  `"fv-anova"`, `"hybrid:fv-anova"`, `"package:anova-satterthwaite"`,
  `"anova-mls"`, `"gpq-approx"`, `"gpq-content"` (also on rows replaced by
  `reroute = TRUE`).
* **`method` names the engine that computed the row**: `"fv-anova"` on the
  random-slope rows computed from the per-lot OLS lines (the
  `slope_ngm_method = "fv-anova"` new-group-mean rows, the new default, and
  the `slope_pi_method = "fv-anova"` prediction rows, also when `"hybrid"`
  chose it), and `"gpq"` on the `slope_ngm_method = "gpq"` rows. Values are unchanged; the construction is
  in `construction`.

## Documentation

* New vignette "Validation summary": the three studies, the decision rule, the
  default per quantity with its evidence, the class and tested region of
  every option, the known limitations, three errata found in the literature,
  and the note that intervals are pointwise in `t0`.
* The validation evidence has eleven class-c "design" rows (tested region
  "not simulated"): the three designs above (option
  `design (ci_lmm, pi_lmm)`), the nested and crossed fixed-slope designs
  (option `design (ci_lmm, pi_lmm, new_group_mean_lmm)`) and the six other
  designs outside the simulated set (option `design (every verb)`).
  `data-raw/validation/make_evidence.R` generates every design of validation study 1
  (the designs of validation study 2 are a subset) with the study harness's
  generators,
  classifies its grouping factors with the package's design classifier, and
  stops if any design is one of the first five; 305 designs, 0 hits. It also fits
  every design and records its design class: the covered list
  (`data-raw/validation/out/covered_designs.csv`, 14 classes) that the
  design warning reads.
* Citation corrections from a provenance audit of every method (the
  register, `data-raw/validation/provenance_map.csv`, is checked against the
  code by `data-raw/validation/make_provenance.R`; neither is in the
  package). The negative-coefficient MLS bound is that of Ting, Burdick,
  Graybill, Jeyaratnam & Lu (1990), cited as given in Burdick & Graybill
  (1992, Section 3.3.2, eq. 3.3.4), extended by the package to the unbalanced
  synthesis. The generalized prediction step of `slope_ngm_method = "gpq"`
  is that of Lin & Liao (2006), as given in Krishnamoorthy & Mathew (2009,
  Section 12.2.2, eq. 12.2.11; general setting Section 12.2.4, eq. 12.2.15),
  on the Oliva-Aviles & Hauser (2025) pivots (an extension: Lin & Liao treat
  balanced models; was cited as the Krishnamoorthy & Mathew 2004 eq. 17
  pivot with `z_p` replaced by a normal draw). The two-sided
  `gpq_two_sided = "content"` limit is an adaptation of Algorithm 2 of Chen &
  van der Vaart (2022) to GPQ draws (was described as a construction of the
  package).
  No interval changes.
* New oracle test: Krishnamoorthy & Mathew (2004), Example 2 (sulfur; the
  (0.99, 0.95) upper tolerance limit for the true value, printed 4.9058 from
  10000 simulations) is reproduced by `ti_lmm(method = "gpq", over =
  "group_mean", sides = "upper")` within Monte-Carlo error (4.9051 at
  `M = 200000`).

* `ti_lmm()` refuses a random-intercept model with nested or crossed grouping
  factors and a fixed slope (one numeric covariate varying within groups),
  for every method, with an error of class `reintervals_error_design` that
  names the design and points to `vignette("validation-summary")`. These
  models used to reach the code for one factor with a fixed slope and stop with an
  unclassed base-R error. Confidence, prediction and new-group-mean interval
  values on them are unchanged (computed, bit for bit as before) and now
  are class c with the design warning (*Validation classes and warnings* above). No
  design of validation study 1 or 2 is of this kind: `make_evidence.R` checks the
  305 designs and stops if one is (0 hits).
* Attributions corrected (no interval changes). `slope_ci_df = "k-minus-1"`:
  the `K - 1` df is the package's construction, exact on balanced designs and
  class a from the studies; Chow & Shao (1991) are cited for the random-batch
  model and their own bound (WLS with a normal quantile, or t on `k - 2` df)
  only. The Chow & Shao test compares the package with exact `t_23` limits
  computed from the paper's Table 2 data, which the paper does not print: it
  is recorded as an analytic check, not an oracle. The broad-inference
  new-group-mean options cite McLean, Sanders & Stroup (1991) for the broad
  inference space only; the variance `W` and its df are the package's
  construction (derivation in `R/ngm-arms.R`). `ngm_method = "classical"`
  cites Meeker, Hahn & Escobar (2017, Section 4.7, eq. 4.7) in place of Hahn &
  Meeker (1991); applying that interval to the group means is the package's
  step and is conservative for the true-mean target.
* Three guards that no supported design is known to reach are documented as
  such in the code and kept with their direct unit tests: the Ting et al.
  branch of the MLS bound, the `V_G` floor of the random-slope path and the
  containment fallback of the crossed new-group-mean df.
* `vignette("choosing-an-interval")` lists the expert options (random-intercept
  `method = "gpq"`, the forced MLS engines, `reroute`,
  `ti_anova_raw()`, `ti_gpq_raw()`) and the refused nested or crossed
  fixed-slope designs, each with its validation class.

## Other changes since 0.2.0

Changes made on the way to 1.0.0 that the sections above do not cover. The
classes and warnings of the options named here are those of *Validation classes and warnings* above.

### Breaking changes

* R (>= 4.2) is now required (was R >= 4.1). The package's full test suite
  passes on R 4.2.3 with the dependency versions CRAN provides for it; R 4.1
  could not be tested, since CRAN no longer keeps binaries for it on Apple
  silicon.
* **`method = "reml-mls"` is defunct** for `ti_lmm()`: it signals an error of
  class `reintervals_error_defunct`. The REML closed-form MLS tolerance
  interval for random-slope models is replaced by the GPQ engine (Oliva-Aviles
  & Hauser 2025), which `method = "auto"` uses on every random-slope fit.
* **Every random-slope tolerance interval is now GPQ**: both targets
  (`over = "observation"` and `"group_mean"`), two- and one-sided, singular
  fits included. In 0.2.0 the future-observation target used the closed form
  on non-singular fits and for every one-sided interval, so **those numbers
  change**.
  `attr(., "diagnostics")$route_reason` now takes the values `"auto"` and
  `"method"` (the 0.2.0 values `"none"`, `"singular"`, `"df_unavailable"`
  and `"group_mean_target"` described the choice of the closed form, which no longer
  exists).
* **Tag rename:** the random-slope confidence and prediction intervals
  (`slope_pi_method = "reml"`) and the `slope_ngm_method = "reml"` /
  `"broad-inference"` new-group-mean rows report `method = "reml"` (was
  `"reml-mls"`, the name of the removed tolerance interval). Passing
  `method = "reml-mls"` to `ci_lmm()`, `pi_lmm()` or `new_group_mean_lmm()`
  on a random-slope model errors and names `"reml"`.
* **Default `M = 20000`** in `lmm_interval_control()` (was 10000), the GPQ
  size of the validation studies. GPQ results at the default therefore change.
* **GPQ numbers change (common random numbers).** The GPQ pivot draws are now
  generated once per call and reused for every time point in `newdata` (and
  both limits); before, each time point drew its own set, in turn. For a
  seeded call the first time point is unchanged and every later time point
  moves by Monte-Carlo noise. With `seed = NULL`, every GPQ number changes,
  because the draws now run under a seed taken from the ambient stream (see
  below).
* **A random-slope tolerance interval now errors when any lot has fewer than
  two distinct time points** (class `reintervals_error_time_points`): GPQ needs
  a per-lot slope. In 0.2.0 the removed `reml-mls` closed form handled such data
  for the future-observation target (the batch-mean target already errored).
  The error message suggests refitting without those lots or, if the
  between-lot slope variance is negligible, a random-intercept model with a
  fixed slope. The random-slope CI and the default (`"reml"`) PI accept such
  lots; the default new-group mean does not (see *Default changes* above).
* **`lmm_interval_control(M = )` below 2000 is an error** (class
  `reintervals_error_input`), as is a non-integer `M`. The Monte-Carlo
  standard error uses 20 MC sections, and below 2000 a section has fewer than
  100 draws.
* **A character time column in `newdata` is an error** for the fixed-slope
  `new_group_mean_lmm()` (class `reintervals_error_input`). It was coerced to
  numeric before (`"5"` taken as 5).

### New features

* **New data set `stability_rs`**: simulated stability data (6 lots, 7 time
  points, random intercept and random slope) for the examples. Its help page
  gives the generating model.
* **`ti_lmm(method = "gpq")` on random-intercept models** (validation study 2; the
  default is unchanged). The GPQ engine of Oliva-Aviles &
  Hauser (2025, Technometrics 67(2):193-202, doi:10.1080/00401706.2024.2407324)
  now also runs on the random-intercept members of its model class (their
  sections 4.1 and 4.3): one grouping factor with a random intercept only, any
  fixed effects with `W = (X0, Z)` of full column rank, single-observation
  lots allowed, residual df `n - q - K` > 0. Two- and one-sided, for both
  targets; `over = "group_mean"` (the lot-mean distribution) is new for
  random-intercept models and exists only with `method = "gpq"`. On the one-way
  model
  the pivots are those of Liao, Lin & Iyer (2005, Technometrics 47(3):323-335,
  doi:10.1198/004017005000000102), whose sulfur example is reproduced within
  Monte-Carlo error. Random-slope GPQ results are unchanged (bit-identical).
  Two or more random factors (nested, crossed) still signal
  `reintervals_error_method`. The diagnostics carry `M`.
* **`lmm_interval_control(gpq_two_sided = "content")`** (validation study 2). A
  two-sided GPQ tolerance interval that
  solves the content criterion of Liao, Lin & Iyer (2005, eq. 1) draw by draw
  (an adaptation of Algorithm 2 of Chen & van der Vaart 2022, with GPQ draws
  in place of posterior draws and the GPQ median as center),
  in place of their Wald & Wolfowitz (1946) / Howe (1969) approximation
  `T +/- z_{(1+P)/2} R_zeta` (Oliva-Aviles & Hauser 2025, eq. 1), which stays
  the default (`"approx"`, bit-identical). Every GPQ tolerance interval (random
  slope, random intercept, `ti_gpq_raw()`), two-sided only; the option
  is recorded per row in `attr(., "diagnostics")$gpq_two_sided`.
* **Guarded prediction and confidence intervals for random-intercept models**
  (constructions of this package; `pi_df = "capped"` and `ci_df = "capped-kr"` are
  now the
  defaults, see above).
  `lmm_interval_control(pi_df = "capped")` keeps the Francq center and
  variance with `df = min(df_F, df_C)` (`df_F` the Francq df after its
  fallback, `df_C` the containment df); `pi_df = "ratio-guard"` uses that df
  only when `df_F / df_C >= pi_df_ratio` (new control, default 1.5, must be
  > 1). `ci_df = "capped-kr"` uses the Kenward-Roger standard error with
  `df = min(df_KR, df_C)`. The diagnostics of every random-intercept PI row
  gain `df_F`, `df_C`, `pi_guard_fired` (whether its condition holds: `TRUE` on
  every
  `"capped"` row, `df_F / df_C >= pi_df_ratio` on `"ratio-guard"` rows) and
  `pi_cap_binds` (`df_C < df_F` with both options), and of every random-intercept CI
  row `df_KR`, `df_C` and `ci_cap_binds` (`NA` on random-slope rows). The
  constructions come from a post hoc training analysis of the data of validation study 1
  and were tested on fresh seeds in validation study 2.
* **`lmm_interval_control(reroute = TRUE)`** (a construction of this package;
  default `FALSE`). Two-sided `ems-mls` /
  `anova-mls` tolerance-interval rows of a random-intercept model with
  `R > ti_reroute_R` (default 0.25) and `df_T_hat >= ti_reroute_dfT` (default
  20) are computed with `method = "gpq"` and `gpq_two_sided = "content"` when
  the fit is eligible for the random-intercept GPQ, with the same seed / `M`
  contract as an explicit call; the rows carry `method = "gpq"`,
  `rerouted = TRUE` and `reroute_reason`. On an ineligible fit no row is replaced
  (`reroute_reason = "the Monte-Carlo interval is not available for this
  model"`). `reroute` applies to this
  tolerance interval only; the guarded PI and CI are the `pi_df` / `ci_df`
  values above.
* **Vectorised `P`, `level` / `alpha` and `sides`.** `ti_lmm()` accepts vectors
  of `P`, `level` (or `alpha`) and `sides`; `ci_lmm()`, `pi_lmm()`,
  `new_group_mean_lmm()` and `lmm_predict()` accept vectors of `level` (or
  `alpha`) and `sides`. Values must be unique, with no `NA`; each is validated
  as before. The result has one row per combination of evaluation point x
  `sides` x `P` x `level`, the full cross product, with the evaluation point
  varying fastest, then `sides`, then `P`, then `level` (each in the order
  given); the `P`, `level` and `sides` columns identify each row. `over` stays
  a single value. Scalar inputs give exactly the previous output. The
  default of `sides` is now the single value "two.sided" (it was the
  `match.arg()` choice vector, which meant the same); a vector of sides gives one
  block of rows per side.
* **One GPQ draw set per call.** A vectorised GPQ call (the random-slope
  tolerance interval, both targets, and the `slope_ngm_method = "gpq"` option) draws
  the pivots once and solves for the between-lot variance once per time
  point, then evaluates every content, confidence and side on those same
  draws; each row keeps its own Monte-Carlo SE. With an explicit `seed`, every
  row is identical to the corresponding scalar call. With `seed = NULL` a
  vectorised call draws one seed (one draw set), while separate scalar calls
  each draw their own, so the equality then holds only with an explicit seed.
  `gpq_seed`, `rng_kind` and `mc_sections` stay per call. The other engines
  compute each combination with their scalar code. Warnings (extrapolation,
  df fallback, option not validated, limitation, singular fit) are signaled once
  per call. Per-call diagnostics of the scalar anova-mls engine that depend on
  the combination or the time point (`n_E`, `U`, `C1`, `C2`) are row-aligned
  vectors in a vectorised call.
* **Degrees-of-freedom options** in `lmm_interval_control()`:
  - `ci_df = "containment"` (random-intercept CI): the containment df alone
    (the rank rule of the existing fallback) with the unadjusted standard
    error. `ci_df = "kenward-roger"` is a 0.2.0 option (its standard error
    is corrected, see *Bug fixes*).
  - `slope_ci_df` (random-slope CI), new: `"hessian-satterthwaite"` (the
    0.2.0 df, with its `K - 2` fallback), `"kenward-roger"` (pbkrtest
    `vcovAdj()` + `Lb_ddf()` on the random-slope fit, with the KR-adjusted
    standard error) and `"k-minus-1"` (`K - 1`, `K` lots, with the unadjusted
    standard error; now the default).
  - `pi_df` (random-intercept PI), new: `"francq-satterthwaite"` (the 0.2.0
    df) and `"containment"` (the same variance with the containment df).
    There is no Kenward-Roger prediction interval.

  Each option applies to one model structure and verb and is otherwise a
  no-op, so one control object can be reused across models. The diagnostics of
  every CI, PI and new-group mean record `ci_df_rule`, `slope_ci_df_rule` and
  `pi_df_rule`: the option applied, or `"not_applicable"`. Consequently
  `ci_df = "kenward-roger"` on a random-slope model is now ignored (it was an
  error); the random-slope Kenward-Roger option is `slope_ci_df = "kenward-roger"`.
  A failed Kenward-Roger df or variance under `slope_ci_df = "kenward-roger"`
  is an error naming the option (`reintervals_error_numerical`); this option never
  falls back to another df.
* **New-group-mean options** in `lmm_interval_control()` (recorded as
  `ngm_arm` / `slope_ngm_arm` in the diagnostics; an option not defined for the
  model or design is a no-op).
  - `ngm_method` (random intercept): `"package"` (default, the 0.2.0
    constructions); `"broad-inference"` (a prediction of a new group's mean
    in the broad inference space of McLean, Sanders & Stroup 1991; the
    variance and df are the package's construction: `W = V_F` plus every
    between-group variance component, Satterthwaite df on the variance scale;
    NA limits and
    `ngm_df_failed = TRUE`, no fallback, only when the df cannot be computed
    or is non-finite or not positive; a positive df below 1 is used as is);
    `"hts"` (the prediction interval of Higgins, Thompson & Spiegelhalter
    2009, extended by the package to the REML between-group variance of an
    intercept-only one-way model, `I >= 3`); `"classical"` (the
    single-future-observation interval of Meeker, Hahn & Escobar 2017,
    Section 4.7, eq. 4.7, applied by the package to the group means;
    intercept-only one-way, balanced, where it equals the default).
  - `slope_ngm_method` (random slope): `"reml"` (the 0.2.0 interval);
    `"broad-inference"` (a prediction of a new lot's mean in the broad
    inference space, the package's construction: the
    `"reml"` center and variance `V_F + V_G`, with the Satterthwaite df of
    the whole `V_F + V_G` instead of `V_G` alone; NA limits and
    `ngm_df_failed = TRUE`, no fallback, only when the df cannot be computed
    or is non-finite or not positive; a positive df below 1 is used as is);
    `"gpq"` (a
    generalized prediction interval on the GPQ tolerance-interval pivots, with
    the GPQ seed contract, common random numbers across `t0` and Monte-Carlo
    SE; the tolerance-interval draws are unchanged); `"fv-anova"`
    (a construction of this package on the per-lot OLS fitted values,
    `Ybar_fit +/- t_{K-1} S_L sqrt(1 + 1/K)`; now the default).
* **`slope_pi_method`** in `lmm_interval_control()`: the random-slope
  prediction interval. `"reml"` (default) is the 0.2.0 interval, unchanged
  bit for bit. `"fv-anova"` (a construction of this package) is the
  `slope_ngm_method = "fv-anova"` construction plus the pooled within-lot
  residual variance, `Ybar_fit +/- t_df sqrt(S_L^2 (1 + 1/K) + S2_E)`, with
  the Satterthwaite df of the two mean squares (`K - 1` and `n - 2K` df).
  `"hybrid"` uses `"fv-anova"` on a singular fit
  (or a failed singularity check) and `"reml"` otherwise. The option is
  recorded as `slope_pi_arm`, and the random-slope prediction rows carry the
  engine actually used in `method` (`"reml"` or `"fv-anova"`).
  The `"fv-anova"` df uses the effective (Satterthwaite) df of `S_L^2`,
  `tr(AV)^2 / tr((AV)^2)` with the per-lot variances
  `v_k = max(VG_hat, 0) + a_k S2_E` (`a_k` the lot's leverage at `t0`),
  reported as `fv_df_lots`: `K - 1` in balanced designs (identical results),
  smaller when the lots' leverages differ. The option
  `slope_ngm_method = "fv-anova"` keeps `K - 1`. `"hybrid"` never errors where
  `"reml"` computes: when the
  fv-anova interval is infeasible on a singular fit it uses `"reml"` with a
  warning of class `reintervals_warning_hybrid_fallback` (a
  `reintervals_warning_fallback`), and records why in `slope_pi_route_reason`.
* Random-slope prediction-interval rows now report `df_fallback_reason` in the
  diagnostics, per row, with the random-intercept semantics: why the default
  df fell back to containment (e.g. a singular fit), `NA` where it did not.
* **GPQ reproducibility contract.** Every GPQ interval (`ti_lmm()` on random-slope
  models and `ti_gpq_raw()`) records `gpq_seed`, the integer seed actually used,
  and `rng_kind`, the `RNGkind()` value in effect, in
  `attr(., "diagnostics")`. `lmm_interval_control(seed = <gpq_seed>)` with the
  same `M` under the same `rng_kind` returns an identical interval. With the
  default `seed = NULL`, one integer seed is drawn from the caller's stream (so
  `set.seed()` before the call still controls the result; the stream advances
  by exactly one draw) and the draws run under it, restoring the caller's RNG
  state afterwards.
* **Common random numbers across time points.** Within one call, a GPQ limit
  at a time point no longer depends on which other time points were requested
  or their order.
* **Monte-Carlo standard error of each GPQ limit**, `mc_se_lower` and
  `mc_se_upper` in the diagnostics (`NA` on the infinite side of a one-sided
  interval), by 20 MC sections of consecutive draws (`mc_sections = 20`). It
  is the run-to-run jitter of the Monte-Carlo computation, not statistical
  uncertainty: a limit within approximately 2 MC SE of a specification limit
  has a seed-dependent pass/fail. It is not printed.
* **Per-lot time-point guard.** A random-slope GPQ tolerance interval
  (`ti_lmm()` and `ti_gpq_raw()`) signals `reintervals_error_time_points`
  (a `reintervals_error_data`), before any draw, when a lot has fewer than two
  distinct time points, naming the lots. Previously this was reported only for
  the first such lot found. lme4 fits such data, so the check is reachable
  through `ti_lmm()`.

### Bug fixes

* **The `"capped-kr"` and `"capped"` labels no longer depend on a
  floating-point tie.** When the Kenward-Roger df (CI) or the Francq df (PI)
  equals the containment df in exact arithmetic, the computed value can land
  either side of it, and the row was labeled `"capped-kr:containment"` (or
  `"capped:containment"`) on one platform and `"capped-kr"` on another.
  `|df - df_C| <= 1e-8 * max(1, df_C)` is now a tie: the df is the same
  (`df_C`) and the row keeps the uncapped label, with `ci_cap_binds` /
  `pi_cap_binds` `FALSE`. Interval values are unchanged.

* The advisory `boundary` flag (random-slope confidence, prediction and
  new-group-mean rows) depended on the time units: it compared the slope
  variance (y^2 per squared time unit) with the other variances. It is now
  judged on the response scale, the slope variance entering as its
  contribution `s2_1 * var(t)` (`var(t)` the population variance of the
  observed times), so it is unchanged by rescaling the response or time.

* **Dfs and intervals could depend on the measurement units** when variance
  components were below about 1.8e-5 (numerical derivatives used an absolute
  step there): the random-intercept PI / CI Satterthwaite dfs could fall back
  to containment and the random-slope verbs could stop with a `chol()` error on
  data in small units (e.g. an impurity in %, or the same data in g/mL instead
  of mg/mL). Derivatives are now taken on a scale-free parameterization (the
  variance parameters divided by the residual variance, back-transformed
  exactly), and every interval and df is scale-equivariant (tested from 1e-4
  to 1e4). In the scale-free parameters every non-zero parameter gets a
  relative step (numDeriv's `zero.tol` is set to 1e-12, so only an exactly
  zero, singular component gets the absolute step), so results are also
  unchanged when time is rescaled (e.g. months to years; tested from 1e-2 to
  1e2); and the positive-definiteness check of the covariance is made on its
  correlation form, which rescaling a parameter does not change. Where a
  parameter is below 1.8e-5 of the residual variance (a variance near the
  boundary), the covariance is now accepted only if the Hessian at half the
  step agrees: both positive definite, and every Satterthwaite df built on
  them (random slope: the mean-line, future-observation and between-group dfs
  at the call's time points; random intercept: the PI df and the CI df at the
  call's rows) within 1e-3 relative. Otherwise, or when on such a fit the
  Hessian gives no valid covariance at all, it is unavailable (random slope:
  `vc_cov_route = "unavailable"`), the default dfs fall back to containment
  with the reason "the uncertainty of the variance components could not be
  computed reliably" in the df-fallback warning, and
  the `"broad-inference"` options report `NA` limits. A failure of the
  numerical gradient of the mean-line variance now gives the containment df
  with the reason "a numerical derivative failed" (and the df-fallback warning)
  instead of an error.

* The random-slope variance-parameter covariance could be unavailable on
  non-singular fits with a strong intercept-slope correlation (e.g. `|rho|`
  of 0.90-0.98), because the numerical Hessian's first step (10% of each
  parameter) left the valid region, where the REML objective returns a
  sentinel value. The default random-slope CI / PI / new-group-mean dfs then
  fell back to containment and the `"broad-inference"` new-group-mean option
  returned `NA` limits. When the default Hessian gives no valid covariance, it
  is now recomputed with a 0.1% first step, and the retry is accepted only when
  every evaluation stays in the valid region and the inverse is positive
  definite. The way it was obtained is reported as `vc_cov_route` (`"default"`,
  `"retry-d1e-3"` or `"unavailable"`) in `attr(., "diagnostics")` of the
  random-slope `ci_lmm()`, `pi_lmm()`, `new_group_mean_lmm()` and
  `lmm_predict()`. Fits whose default Hessian was valid are unchanged.
  Singular fits never get a variance-parameter covariance, on either engine:
  when `lme4::isSingular()` is `TRUE` (or the check fails) the random-slope
  path, like the random-intercept path, computes no Hessian (the REML optimum
  is on the boundary, where the inverse observed information is not a
  covariance of the estimates). The field is `"unavailable"`, the default dfs fall
  back to containment, and the `"broad-inference"` option returns `NA` limits;
  before, a singular random-slope fit got a covariance whenever the
  numerical Hessian happened to be positive definite. Why a covariance or a
  df is unavailable is now reported per row in `attr(., "diagnostics")`:
  `vc_cov_reason` on the random-slope rows (a singular fit, a failed
  singularity check, a likelihood that could not be evaluated near the
  estimates, or variance components whose uncertainty could not be computed,
  or not reliably; `NA`
  when a covariance was obtained) and `df_fallback_reason` on the
  random-intercept CI, PI and new-group-mean rows (`NA` where the df did not
  fall back).
* The random-slope new-group-mean interval (and the random-slope
  confidence and prediction intervals) could return `(-Inf, Inf)` when the
  Hessian-Satterthwaite df was a tiny positive number (e.g. on a three-lot
  fit with an independent intercept/slope structure). Every default-type
  Satterthwaite df rule now applies one rule: a Satterthwaite df that is
  non-finite **or below 1** falls back to the containment df, reported as
  `df_rule = "containment"` (`df_method = "containment"` for the
  random-intercept CI) with the reason `"the computed value is below 1"` in the
  `reintervals_warning_df_fallback` warning. This was already the rule for the
  random-intercept confidence interval; it is now also the rule for the
  random-slope CI / PI / new-group-mean dfs (which fell back only on a
  non-finite or non-positive df), the random-intercept prediction interval's
  Francq generalized-Satterthwaite df (which fell back only when the Hessian was
  unusable) and the crossed new-group-mean Satterthwaite df (which
  fell back only on a non-finite or non-positive df).
* The `"broad-inference"` new-group-mean options (`ngm_method`,
  `slope_ngm_method`) returned `NA` limits whenever the df was below 1. They
  now return `NA` (with `ngm_df_failed = TRUE`) only when the df cannot be
  computed or is non-finite or not positive, and otherwise use the fractional
  df in `qt()`.

* `ti_gpq_raw(sides = "lower")` / `"upper"` reported `sides = "two.sided"` in
  its output (the limits themselves were one-sided and correct). It now uses
  the same row schema as the GPQ rows of `ti_lmm()` and so reports the side, and
  its diagnostics now match their fields (adding `df` and
  `route_reason = "method"`).

* `ci_lmm(control = lmm_interval_control(ci_df = "kenward-roger"))` paired the
  Kenward-Roger df with the *unadjusted* standard error (from `vcov()`). The
  confidence interval now uses the KR-adjusted covariance
  (`pbkrtest::vcovAdj()`) for the standard error together with the KR df
  (`pbkrtest::Lb_ddf()`), computed once per call.
* A random-slope confidence, prediction or new-group-mean interval built from a
  component container with a non-finite df used a normal quantile (the df was
  replaced by 1e6). It now uses the random-slope engine's own containment df,
  the rule its Satterthwaite fallback already uses (`B - 2` groups-based df for
  a random-slope model, or the residual df where the residual dominates the
  prediction interval), and reports `df_rule = "containment"`.
* The tolerance interval's MLS bound (`ems-mls`) now uses the bound of
  Ting et al. (1990), as given in Burdick & Graybill (1992, Section 3.3.2,
  eq. 3.3.4), when an EMS coefficient is negative;
  Graybill-Wang assumes non-negative coefficients (Burdick & Graybill 1992,
  Section 3.2, p. 29). The bound used is
  reported in `attr(., "diagnostics")$mls_bound`.
* The crossed new-group-mean interval can no longer return `NaN` limits: when
  its Satterthwaite df is undefined it falls back to the containment df
  (`df_rule = "containment"`).
* The GPQ engine drops Monte-Carlo draws without a valid between-batch variance
  solution (reported as `n_na_draws` in the diagnostics) and errors if they
  exceed 1% of the draws.
* Fixed-slope `ci_lmm()`, `pi_lmm()` and `ti_lmm()` with an `NA` time value in
  `newdata` dropped that row and misaligned the remaining rows (the interval
  of one time point was reported against another). They now signal a
  `reintervals_error_input` naming the time variable.
* A factor time column in `newdata` was used as its level codes (so
  `factor(5)` was evaluated at time 1) by the random-slope `ti_lmm()` and the
  fixed-slope `new_group_mean_lmm()`. It is now a `reintervals_error_input`.

### Other changes

* Every two-sided `ems-mls` / `anova-mls` row of a random-intercept model
  reports `ti_R` (variance of the predicted mean over the estimated total
  variance), `ti_df_T` (the Satterthwaite df of the estimated total
  variance), `rerouted` and `reroute_reason` in `attr(., "diagnostics")`
  (`NA` / `"not_applicable"` on one-sided rows and on GPQ rows).
* Each GPQ tolerance row records `attr(., "diagnostics")$limitation_flag`, the
  limitation region of *Validation classes and warnings* above that the row
  falls in, or `NA`; the flagged rows are class b.
* **`df_fallback_reason` on every random-slope coverage row.** The random-slope
  confidence-interval rows (every `slope_ci_df` option) and new-group-mean rows
  (every `slope_ngm_method` option) now carry `df_fallback_reason` in the
  diagnostics, as the random-slope prediction rows already did: why the
  default df fell back to containment (a singular fit, a failed singularity check, a computed
  value below 1 or not finite, or the `vc_cov_reason`), `NA` where it did not, and
  `NA` with the options that have no fallback.
* **`M` on every GPQ row.** The number of Monte-Carlo draws `M` is now in the
  diagnostics of the random-slope GPQ tolerance interval, the GPQ new-group mean
  (`slope_ngm_method = "gpq"`) and `ti_gpq_raw()`, as on the random-intercept GPQ
  rows. Every other output is unchanged.
* **Classed errors for invalid `lmm_interval_control()` choices.** An invalid
  value of `ci_df`, `slope_ci_df`, `pi_df`, `ngm_method`, `slope_ngm_method`,
  `slope_pi_method` or `gpq_two_sided` now signals a
  `reintervals_error_input` whose message names the argument and lists its
  allowed values (it was an unclassed `match.arg()` error). Valid values and
  partial matching are unchanged.
* **Tests: reference values that could not be redistributed were removed.** The
  comparisons against those values (the registry rows of part 1 and the
  pending parts 2 and 3, the results file and its parser, and the program
  generator in `data-raw/`) are removed. The simulated data sets they
  used are kept in `tests/testthat/fixtures/sim_designs/`; the tests that lost
  their only reference value now pin the package's own values (regression
  pins), and the Kenward-Roger check against pbkrtest is kept
  (`pbkrtest-kr-sim-fits`). The documentation no longer quotes those values.
* **Tests: independent references restored for the former pins.** The
  Satterthwaite CI df and SE (`ci_df = "satterthwaite"`) are compared with
  lmerTest (`contest1D()`, Suggests only) on non-singular random-intercept
  fits; the Kenward-Roger check against pbkrtest now also covers unbalanced
  one-way and fixed-slope fits; the random-intercept broad-inference and
  random-slope `reml` / `broad-inference` new-group-mean intervals are
  compared with an implementation of the package's construction written in
  the test file (the prediction-error variance in the broad inference space
  of McLean, Sanders & Stroup 1991, with the Satterthwaite 1946 df). Registry
  rows `lmertest-satterthwaite-ci`, `pbkrtest-kr-unbalanced`,
  `indep-ngm-ri-broad`, `indep-ngm-rs-reml-broad`; the regression pins are
  kept.
* **Tests: the OQ tier was re-qualified on R 4.6.2** (Matrix 1.7.8; the other
  recorded package versions are unchanged). The OQ tier compares the stored
  values with tight tolerances and runs only in the recorded environment. All
  225 pinned values were reproduced within their tolerances; the largest
  relative difference was 2.9e-3, for a value stored to three digits with a
  tolerance of 1e-2.
* The GPQ tolerance interval warns (`reintervals_warning_limitation`) when the
  pooled within-lot residual sum of squares is zero (every lot's data on a
  straight line): the residual-variance pivot is then degenerate and the
  interval reflects only the between-lot variance.

* Every error and warning is now a classed condition: errors inherit from
  `reintervals_error` (`_input`, `_unsupported`, `_design`, `_method`, `_data`,
  `_groups`, `_time_points`, `_residual_df`, `_numerical`, `_dependency`,
  `_internal`, `_defunct`) and warnings from `reintervals_warning`
  (`_fallback`, `_truncation`, `_singular`, `_limitation`, `_unvalidated`,
  `_extrapolation`).
* New diagnostics: `pi_df_fallback` (prediction interval), `df_rule` for the
  random-slope confidence, prediction and new-group-mean intervals, `mls_bound`
  (tolerance intervals), `n_na_draws` (GPQ).
* New warning class `reintervals_warning_extrapolation`: on fixed-slope and
  random-slope models every verb (`ci_lmm()`, `pi_lmm()`, `ti_lmm()`,
  `new_group_mean_lmm()`, `lmm_predict()`), and the raw engines
  `ti_gpq_raw()` and `ti_anova_raw()`, warn once per call when a requested
  `t0` lies outside the observed time range. The message names the
  out-of-range `t0` values and the range. The interval is unchanged.
* New warning class `reintervals_warning_df_fallback` (a child of
  `reintervals_warning_fallback`): emitted once per call
  when a default df rule falls back to the containment df (random-intercept CI
  Satterthwaite, random-intercept PI Francq df, crossed new-group-mean
  Satterthwaite, random-slope Hessian-Satterthwaite df of the CI, PI or
  new-group mean). It names the verb, the df used and the reason when known
  (e.g. singular fit). The other options, and a requested containment df, do not
  emit it. The interval is unchanged.
* For fixed-slope and random-slope models, `newdata` must contain the time
  variable as a numeric, finite, non-missing column; otherwise every verb
  signals a `reintervals_error_input` naming the variable. Before, a missing
  column on the random-slope CI / PI / new-group mean failed with an unclassed
  base error, and a non-numeric, `NA` or `Inf` time value otherwise failed
  with an unclassed base error or a message that did not name the variable. (The silently wrong cases are under "Bug fixes"; the character
  column on the fixed-slope new-group mean under "Breaking changes".)

## References cited in this section

- Burdick RK, Graybill FA (1992). *Confidence Intervals on Variance
  Components*. Marcel Dekker, New York. ISBN 0-8247-8644-0.
- Chen XG, van der Vaart AW (2022). Bayesian tolerance regions, with an
  application to linear mixed models. arXiv:2209.08496.
  doi:10.48550/arXiv.2209.08496
- Chow S-C, Shao J (1991). Estimating drug shelf-life with random batches.
  *Biometrics* 47(3):1071-1079. doi:10.2307/2532659
- Francq BG, Lin D, Hoyer W (2019). Confidence, prediction, and tolerance in
  linear mixed models. *Statistics in Medicine* 38(30):5603-5622.
  doi:10.1002/sim.8386; Table 2 as corrected in the erratum, *Statistics in
  Medicine* 39(14):2015, doi:10.1002/sim.8548.
- Hahn GJ, Meeker WQ (1991). *Statistical Intervals: A Guide for
  Practitioners*. Wiley. doi:10.1002/9780470316771
- Higgins JPT, Thompson SG, Spiegelhalter DJ (2009). A re-evaluation of
  random-effects meta-analysis. *Journal of the Royal Statistical Society
  Series A* 172(1):137-159. doi:10.1111/j.1467-985X.2008.00552.x
- Howe WG (1969). Two-sided tolerance limits for normal populations, some
  improvements. *Journal of the American Statistical Association*
  64(326):610-620. doi:10.1080/01621459.1969.10500999
- Krishnamoorthy K, Mathew T (2004). One-sided tolerance limits in balanced
  and unbalanced one-way random models based on generalized confidence
  intervals. *Technometrics* 46(1):44-52. doi:10.1198/004017004000000103
- Krishnamoorthy K, Mathew T (2009). *Statistical Tolerance Regions: Theory,
  Applications, and Computation*. Wiley. doi:10.1002/9780470473900
- Liao CT, Lin TY, Iyer HK (2005). One- and two-sided tolerance intervals for
  general balanced mixed models and unbalanced one-way random models.
  *Technometrics* 47(3):323-335. doi:10.1198/004017005000000102
- Lin TY, Liao CT (2006). A beta-expectation tolerance interval for general
  balanced mixed linear models. *Computational Statistics & Data Analysis*
  50:911-925. doi:10.1016/j.csda.2004.11.007
- McLean RA, Sanders WL, Stroup WW (1991). A unified approach to mixed linear
  models. *The American Statistician* 45(1):54-64.
  doi:10.1080/00031305.1991.10475767
- Meeker WQ, Hahn GJ, Escobar LA (2017). *Statistical Intervals: A Guide for
  Practitioners and Researchers*. Second edition. Wiley.
  doi:10.1002/9781118594841
- Oliva-Aviles C, Hauser P (2025). Tolerance intervals under a class of
  unbalanced linear mixed models. *Technometrics* 67(2):193-202.
  doi:10.1080/00401706.2024.2407324
- Satterthwaite FE (1946). An approximate distribution of estimates of
  variance components. *Biometrics Bulletin* 2(6):110-114. doi:10.2307/3002019
- Ting N, Burdick RK, Graybill FA, Jeyaratnam S, Lu T-FC (1990). Confidence
  intervals on linear combinations of variance components that are
  unrestricted in sign. *Journal of Statistical Computation and Simulation*
  35:135-143. doi:10.1080/00949659008811240
- Wald A, Wolfowitz J (1946). Tolerance limits for a normal distribution.
  *The Annals of Mathematical Statistics* 17:208-215. doi:10.1214/aoms/1177730981

# reintervals 0.2.0

## New features
* `ti_lmm()` computes the Hoffman & Kringle (2005) two-sided tolerance
  interval for an intercept-only model with one random-intercept factor
  (`y ~ 1 + (1 | g)`), balanced or unbalanced. It is the slope-free branch of
  the `anova-mls` engine and is now the default for that design (previously
  `ems-mls`); `method = "ems-mls"` still gives the Francq et al. (2019)
  interval. The two coincide on balanced data with a non-singular fit and
  differ on singular or unbalanced data. `ti_anova_raw()` gives the same
  interval from raw data with `time = NULL`.
* New dataset `hk_assay`: the Hoffman & Kringle (2007) Table III assay data
  (6 runs x 3 replicates). Hoffman & Kringle (2005) Table 6 misprints run 5 /
  replicate 3 as 1.020 (correct: 0.998); Francq et al. (2019) Sections 5.2-5.3
  used the misprinted value.
* `lmm_interval_control()` gains `ci_df`, the confidence-interval df rule for
  random-intercept models: `"satterthwaite"` (default) or `"kenward-roger"`
  (requires pbkrtest and errors if it is not installed; random-slope models
  keep their own df and reject `"kenward-roger"`). The df source is reported
  in `attr(., "diagnostics")$df_method`.
* Random-slope `ti_lmm()` reports its routing reason per row in
  `attr(., "diagnostics")$route_reason` (`"none"`, `"singular"`,
  `"df_unavailable"`, `"group_mean_target"`, or `"method"`).
* One-sided intervals (`sides = "lower"` / `"upper"`) for `ci_lmm()`,
  `pi_lmm()`, and `new_group_mean_lmm()` on every engine: the two-sided
  interval's center, variance, and df with `t_{1 - alpha}`.
* One-sided tolerance limits: `anova-mls` (Hoffman-Kringle one-way and
  Montes fixed slope) uses Hoffman's (2010) one-sided limit; `ems-mls` and
  random-slope models use the package's extension of Hoffman's limit to the
  Francq and REML closed-form bounds, validated by simulation. For random
  slopes the one-sided default is `reml-mls` on every fit, singular ones
  included; `method = "gpq"` remains available but under-covered near the
  variance-component boundary in validation. `lmm_predict()` passes `sides`
  through.

## Known limitations
* With five or fewer levels of the top random factor and a dominant
  between-group variance (intraclass correlation near 0.9), the Francq et al.
  (2019) prediction interval for random-intercept models can under-cover (worst
  coverage observed in validation about 0.93 for a nominal 0.95), consistent
  with Francq et al. (2019, Fig. 2).

## Bug fixes
* EMS stratum degrees of freedom now account for the fixed effects: each
  stratum loses one df per fixed-effect column estimated in it (a column
  belongs to the coarsest random factor within whose levels it is constant,
  otherwise to the residual), so the residual df is N - rank([X Z]). This
  affects the EMS tolerance interval, the containment df, and the new-group
  mean (e.g. a between-group covariate gives a one-way top df of A - 2, not
  A - 1). Intercept-only designs are unchanged.
* When the observed-information prediction-interval df is not usable
  (singular fit, a covariance that is not positive definite, or a
  non-positive variance of the total variance), the random-intercept
  prediction interval now uses the stratum containment df (e.g. A - 1, or
  min(A, B) - 1 for crossed designs). The former bounded-Satterthwaite
  fallback gave df far above the stratum df on singular fits (8 to 70 against
  1 to 4) and under-covered; the N - p - q fallback is removed as well.
* The one-sided `anova-mls` tolerance limit used the two-sided formula with
  z_P, which is anti-conservative for P < 0.99 (Montes et al. 2019). It now
  uses Hoffman's (2010) one-sided limit.
* The random-intercept confidence-interval df no longer depends on which
  packages are installed. It used Kenward-Roger when pbkrtest was installed
  and otherwise the residual df N - p, because the Satterthwaite df was never
  given the variance-component covariance. It now uses Satterthwaite with that
  covariance computed.
* When the Satterthwaite df is unavailable (typically a singular fit), the
  confidence interval falls back to the containment df (A - 1 for
  one-way and nested designs, min(A, B) - 1 for crossed ones) instead of the
  anti-conservative N - p.
* The random-intercept new-group-mean interval (`new_group_mean_lmm()`) was
  anti-conservative, with coverage as low as 0.80: it used the
  observable-variance df and collapsed when a variance component was truncated
  to zero. It now targets the true mean of a new innermost cell (a new group,
  B-within-A cell, or (a, b) cell; a new lot at `t0` for the fixed-slope
  design) with constructions validated by simulation: the unweighted lot-mean
  (Montes) construction for fixed-slope and intercept-only one-way designs
  (`anova-mls`), and an EMS construction with the top factor's df (nested) or
  a Satterthwaite df with `V_F` attached to the main effects (crossed)
  (`ems-mls`). `W`, `df`, and `df_rule` are reported in
  `attr(., "diagnostics")`. Designs without a closed-form decomposition now
  signal an error, and `method =` accepts only the design's own engine for this
  interval. On single-observation fixed-slope designs the
  new-group-mean interval no longer warns (the warning remains for the
  confidence and prediction intervals).
* A model whose single numeric covariate is constant within every group (a
  between-group covariate, e.g. `y ~ z + (1 | g)`) was misclassified as the
  fixed-slope stability design: `new_group_mean_lmm()` and `ti_lmm()` failed
  ("no within-lot time variation") and `ci_lmm()` / `pi_lmm()` warned. A
  covariate is now treated as the fixed-slope time only if it varies within
  at least one group; otherwise all four verbs follow the `ems-mls` path.
* The anti-conservative warning of `ci_lmm()` and `pi_lmm()` on fixed-slope
  designs now fires only when at least one lot has a single observation.
  Staggered designs whose lots all have two or more observations showed no
  shortfall in validation and no longer warn. The tolerance interval still
  uses `anova-mls` on every fixed-slope design that is not clean balanced.
* A variance-component covariance matrix (the inverse observed information)
  that is not positive definite is now treated as unavailable: the
  containment df is used and the random-slope two-sided tolerance interval
  routes to GPQ. Previously an indefinite matrix could yield arbitrarily large
  Satterthwaite df (anti-conservative), and the routing could differ between
  evaluation times of the same fit.
* Two-sided random-slope tolerance intervals switch to GPQ not only on a
  singular fit but also, at a given `t0`, when the Satterthwaite df of the
  closed form's between-group or residual variance is unavailable (its
  containment fallback fired). Such fits are non-singular but sit near the
  variance-component boundary.
* A model whose single non-intercept fixed term is a factor or logical
  covariate (e.g. `y ~ grp + (1 | lot)` with a 2-level `grp`) was misdetected as
  the fixed-slope stability design. When every lot had at least two
  observations, all four verbs failed ("arguments must have same length"). With
  single-observation lots, `ci_lmm()`, `pi_lmm()`, and `new_group_mean_lmm()`
  gave a spurious fixed-slope single-observation warning, and `ti_lmm()` was
  misrouted to `anova-mls` and failed. The fixed-slope design now requires
  that term to be a numeric model-frame column (mapped through the model's
  terms, not the coefficient name). Any other model follows the `ems-mls`
  path. Numeric-covariate routing is unchanged.
* `ci_lmm()` now reports `singular` from `lme4::isSingular()`, as `pi_lmm()`,
  `new_group_mean_lmm()`, and `ti_lmm()` already did. Previously the
  confidence interval always reported `singular = FALSE`.
* Internal documentation corrected to match the code: unbalanced nested and
  crossed designs are supported through EMS synthesis; off-catalog designs make
  `ti_lmm()` signal an error (they do not return `NA` bounds); the
  random-slope `Cov(phi)` is `NULL` only when the Hessian or its inverse fails;
  the `boundary` flag is an advisory flag on the point estimate (time-scale
  dependent) and does not drive the df fallback; `n_E` uses the target's content
  variance; the `true_value` tolerance-interval documentation and errors (in
  both the closed-form constructor and the EMS dispatch path) no longer claim
  to apply only to the fixed-slope design; the `Cov(theta)` and random-slope
  `Cov(phi)` Hessians (and the prediction-interval df built on them) are
  described as the REML log-likelihood on the variance-component scale, with
  beta at its GLS value, not a profiled REML; and printing a
  `vfun_components` with a `NULL` `Cov(phi)` now says "Hessian or its inverse
  unavailable" rather than "singular".
* The getting-started vignette's engine-routing description has been
  corrected (only the tolerance interval is rerouted on singular random-slope
  fits and on single-observation fixed-slope designs; `method =` overrides are
  limited to each design's allowed engines).

# reintervals 0.1.0

Initial release: confidence, prediction, tolerance, and
new-group-mean intervals for linear mixed models, through one uniform interface.

## Interval verbs
* `ci_lmm()` — confidence interval for the mean.
* `pi_lmm()` — prediction interval for a future observation.
* `ti_lmm()` — tolerance interval (content `P`); `over = "group_mean"` gives the
  batch-mean tolerance interval.
* `new_group_mean_lmm()` — the CInew / new-batch-mean interval (prediction for
  one new group's mean).
* `lmm_predict()` — a `predict()`-style wrapper over the four, by `interval =`.
* `lmm_interval_control()` — GPQ tuning (RNG `seed`, Monte-Carlo size `M`).
* `ti_anova_raw()`, `ti_gpq_raw()` — tier-2 direct engines from raw
  `(y, time, group)` vectors (no fitted model required).

## Engines (selected automatically; `method` overrides)
* `ems-mls` — expected-mean-square / modified large-sample, for random-intercept
  models (Francq, Lin & Hoyer 2019).
* `reml-mls` — REML closed form, for random-slope models.
* `anova-mls` — unweighted lot-mean ANOVA closed form, for unbalanced
  single-observation fixed-slope stability designs (Montes, Burdick & Leblond
  2019).
* `gpq` — generalized-pivotal-quantity Monte Carlo (Oliva-Aviles & Hauser 2025);
  used for the batch-mean target and for singular random-slope fits.

## Output
All verbs return a single tidy `lmm_interval` data frame with a uniform set of
columns (`type`, `estimate`, `lower`, `upper`, `level`, `P`, `sides`, `method`,
route-independent `design`, and `singular` / `boundary` / `vg_floored` flags),
the eval-point column(s) named by the model predictor(s), and engine-specific
diagnostics in `attr(., "diagnostics")`.

## Scope (v1)
General fixed effects for random-intercept models; a single continuous covariate for
random-slope models (the stability design). On single-observation / unbalanced
fixed-slope data the EMS confidence/prediction/new-group-mean intervals warn
that they may be anti-conservative; the tolerance interval is routed to the
validated ANOVA closed form there.

## Validation
Every shipped interval is checked against a published or external-source oracle
on continuous integration: the Francq, Lin & Hoyer (2019) worked numbers; the
Montes-Burdick-Leblond (2019) Appendix A tolerance interval (57.25, 75.41); the
random-slope intervals against committed reference values to ~1e-9; and the GPQ
content variance against the Oliva-Aviles & Hauser (2025) closed form
(tau^2 = 8.439).
