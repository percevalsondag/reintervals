
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# reintervals

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/reintervals)](https://CRAN.R-project.org/package=reintervals)
<!-- badges: end -->

> Confidence, prediction, tolerance, and new-group-mean intervals for
> linear mixed models.

`reintervals` computes confidence (CI), prediction (PI), tolerance (TI),
and new-group-mean (a.k.a. CInew / new-batch-mean) intervals for linear
mixed models fitted with
[lme4](https://cran.r-project.org/package=lme4), through one uniform
interface. It is a general mixed-model interval package, with particular
support for pharmaceutical stability / shelf-life and bioassay work.

## Why this package

As of December 2026, several tools already do part of the job well:

- **`predict.merMod()`** (lme4) and **`emmeans`** / **`ggeffects`** give
  point predictions and confidence intervals for the mean / marginal
  effects.
- **`merTools::predictInterval()`** gives simulation-based prediction
  intervals for `merMod` fits.
- **The `tolerance` package** gives tolerance intervals for many
  distributions and some regression settings (for simpler designs,
  without the mixed-model degrees-of-freedom treatment).

What none of them provides, as of December 2026, is **tolerance and
new-group-mean (CInew) intervals across both random-intercept and
random-slope / fixed-slope (stability) designs** — with the methods of
Francq, Lin & Hoyer (2019), the unweighted-lot-mean ANOVA closed form of
Montes, Burdick & Leblond (2019), and the generalized-pivotal-quantity
method of Oliva-Aviles & Hauser (2025), extended by the package where
their published scope ends — **behind one uniform interface.**

`reintervals` provides four interval types from five engines, selected
automatically for the fitted model (with a manual override), and returns
them in one tidy `lmm_interval` data frame. **The core methods are
published and cited. Where the package extends them (unbalanced and
covariate designs, random slopes, capped degrees of freedom, the
new-group-mean constructions) it says so, and the extensions were
studied by simulation** (`vignette("validation-summary")`).

## Installation

Install the released version from CRAN:

``` r
install.packages("reintervals")
```

Or the 1.0.0 preview from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("percevalsondag/reintervals@v1.0.0-preview2")
```

This is a pre-release for exploratory use; every result reports the
validation class of each row in its `validation_class` column, as
described in `vignette("validation-summary")`.

## Quick start

``` r
library(reintervals)

fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy)

# 95% confidence interval for the mean at Days = 5
ci_lmm(fm, newdata = data.frame(Days = 5))
#> <lmm_interval> ci  (method = ems-mls, construction = capped-kr:containment, design = random_intercept_fixed_slope)
#>  Days type estimate   lower    upper level  P     sides validation_class singular
#>     5   ci 303.7415 284.629 322.8541  0.95 NA two.sided                a    FALSE
#>  boundary vg_floored
#>        NA         NA
#> diagnostics: df, df_method, ci_df_rule, slope_ci_df_rule, pi_df_rule, ngm_arm, slope_ngm_arm, slope_pi_arm, df_fallback_reason, df_KR, df_C, ci_cap_binds  (see attr(., "diagnostics"))

# 99%-content / 95%-confidence tolerance interval at Days = 5
ti_lmm(fm, newdata = data.frame(Days = 5), P = 0.99)
#> <lmm_interval> ti  (method = ems-mls, construction = ems-mls, design = random_intercept_fixed_slope)
#>  Days type estimate    lower    upper level    P     sides validation_class singular
#>     5   ti 303.7415 142.9097 464.5734  0.95 0.99 two.sided                a    FALSE
#>  boundary vg_floored
#>        NA         NA
#> diagnostics: mls_bound, gpq_two_sided, ti_R, ti_df_T, rerouted, reroute_reason  (see attr(., "diagnostics"))
```

Every verb returns the same `lmm_interval` data frame, so confidence,
prediction, tolerance, and new-group-mean results all share one column
contract (see `?ci_lmm` for the schema).

## The four verbs

| Verb | Computes |
|----|----|
| `ci_lmm()` | confidence interval for the mean |
| `pi_lmm()` | prediction interval for a future observation |
| `ti_lmm()` | tolerance interval (content `P`); `over = "group_mean"` for the batch-mean target |
| `new_group_mean_lmm()` | the CInew / new-batch-mean interval: the true mean of a new group (a new innermost cell, or a new lot at `t0`) |

`lmm_predict(model, interval = ...)` is a `predict()`-style wrapper over
the four. `lmm_interval_control()` supplies the GPQ tuning (`seed`,
`M`), the df rules and the constructions; the defaults follow the
validation studies (random-intercept CI: Kenward-Roger standard error
with the df capped at the containment df; PI: the Francq et al. df
capped likewise; random-slope CI: `K - 1`; random-slope new-group mean:
`"fv-anova"`). Every other value is classed as validated (a), validated
with limitations (b, with a validation note naming the failing region)
or not validated (c). Each result carries the class of every row in its
`validation_class` column and the notes in
`attr(x, "validation_notes")`; the defaults are never signaled, and a
non-default value of class b or c that you choose gives one warning per
session; see `vignette("validation-summary")`.

## Engine and scope map

The engine is chosen from the fitted model’s structure and can differ
between the verbs (full mapping in `?reintervals` and
`vignette("choosing-an-interval")`). Engines: `"ems-mls"`
(expected-mean-square / modified large-sample), `"anova-mls"`
(unweighted lot-mean ANOVA: Montes et al. with a fixed slope, Hoffman &
Kringle without one), `"reml"` (REML-based t-interval for the
random-slope CI and PI), `"fv-anova"` (per-lot OLS fitted values,
lot-mean ANOVA: the random-slope new-group mean), `"gpq"` (generalized
pivotal quantity, Monte Carlo; every random-slope tolerance interval).

| Model / situation | CI | PI | TI | New-group mean |
|----|----|----|----|----|
| random intercept, one-way, intercept only (`y ~ 1 + (1 \| g)`) | `ems-mls` | `ems-mls` | `anova-mls` (Hoffman & Kringle) | `anova-mls` |
| random intercept, one-way with covariates | `ems-mls` | `ems-mls` | `ems-mls` | `ems-mls` (Gm) |
| random intercept, nested | `ems-mls` | `ems-mls` | `ems-mls` | `ems-mls` (Gm) |
| random intercept, crossed with interaction | `ems-mls` | `ems-mls` | `ems-mls` | `ems-mls` (Gv) |
| random intercept, crossed without interaction, three grouping factors other than crossed with interaction, or 4+ grouping factors | `ems-mls` | `ems-mls` | error | error |
| random intercept, nested or crossed, + fixed slope | `ems-mls` | `ems-mls` | error | `ems-mls` |
| random intercept + fixed slope, clean balanced | `ems-mls` | `ems-mls` | `ems-mls` | `anova-mls` |
| random intercept + fixed slope, single-observation / staggered | `ems-mls` | `ems-mls` | `anova-mls` | `anova-mls` |
| random slope, future-observation (any fit) | `reml` | `reml` | `gpq` | `fv-anova` |
| random slope, batch-mean (`over = "group_mean"`, TI only) | — | — | `gpq` | — |

Every random-slope tolerance interval is GPQ (Oliva-Aviles & Hauser
2025), two- and one-sided, both targets, singular fits included; the
default `M = 20000` is the size used in the validation studies. The REML
closed-form tolerance interval (`method = "reml-mls"`) was removed in
1.0.0 in favor of GPQ. One-sided intervals (`sides = "lower"` /
`"upper"`) are available from every verb; one-sided tolerance limits use
Hoffman’s (2010) limit for `anova-mls`, the package’s extension of it
for `ems-mls` (validated with limitations), and the one-sided GPQ limit
for random slopes.

**Scope:** general fixed effects are supported for random-intercept
models; random-slope models are supported for a **single continuous
covariate** (the stability design). The tier-2 engines `ti_anova_raw()`
and `ti_gpq_raw()` compute from raw `(y, time, group)` vectors without a
fitted model.

## Validation

Every selectable option value is verified on continuous integration
against a published example, an independent implementation (another
package, code from the paper’s authors, or the paper’s formulas written
in the test file), an analytic result, or an exact composition of
verified values. The published examples reproduced include the Francq,
Lin & Hoyer (2019) worked numbers (Sections 5.1-5.3, with the corrected
Table 2); the Hoffman & Kringle (2005, 2007) worked examples; the
Montes-Burdick-Leblond (2019) Appendix A tolerance interval
`(57.25, 75.41)` and their one-sided limits; the Liao, Lin & Iyer (2005)
and Krishnamoorthy & Mathew (2004) sulfur examples; and the GPQ content
variance against the Oliva-Aviles & Hauser (2025) closed form
(`tau^2 = 8.439`). Coverage was studied by simulation in two
pre-registered studies; each option value is classed as validated,
validated with limitations, or not validated
(`vignette("validation-summary")`).

## Scope

The package covers general-fixed-effect random-intercept models and
single-time-covariate random-slope (stability) models. Random-slope
models with more than one fixed-effect covariate are not currently
supported; see `NEWS.md` for the change log.

## License and citation

MIT © Perceval Sondag. A JOSS DOI will be added here on acceptance;
until then, please cite the package (`citation("reintervals")`) and the
underlying methods:

- Francq BG, Lin D, Hoyer W (2019). Confidence, prediction, and
  tolerance in linear mixed models. *Statistics in Medicine*
  38(30):5603-5622. <doi:10.1002/sim.8386>
- Montes RO, Burdick RK, Leblond DJ (2019). Simple approach to calculate
  random effects model tolerance intervals to set release and shelf-life
  specification limits of pharmaceutical products. *PDA Journal of
  Pharmaceutical Science and Technology* 73(1):39-59.
  <doi:10.5731/pdajpst.2018.008839>
- Oliva-Aviles C, Hauser P (2025). Tolerance intervals under a class of
  unbalanced linear mixed models. *Technometrics* 67(2):193-202.
  <doi:10.1080/00401706.2024.2407324>
