---
title: "reintervals: Confidence, prediction, tolerance, and new-group-mean intervals for linear mixed models"
tags:
  - R
  - linear mixed models
  - tolerance intervals
  - prediction intervals
  - stability analysis
authors:
  - name: Perceval Sondag
    orcid: 0009-0001-9183-6991
date: 30 June 2026
bibliography: paper.bib
---

# Summary

`reintervals` computes four kinds of statistical interval for a linear mixed
model fitted with `lme4` [@bates2015]: a confidence interval for the mean; a
prediction interval for a future observation; a tolerance interval covering a
proportion of the population; and a new-group-mean interval for the mean of one new, 
as-yet-unobserved group. The four interval types are produced by five
computational engines, verified against published examples or independent
implementations and studied by simulation, that the package selects automatically from the fitted model's 
random-effects structure, and every interval is returned in one uniform tidy data 
frame so that confidence, prediction, tolerance, and new-group-mean results 
share a single column contract. A `predict()`-style wrapper and two tier-2 
functions that operate on raw `(response, time, group)` vectors complete the interface.

# Statement of need

As of December 2026, several widely used tools each cover part of the
linear-mixed-model interval problem well. `predict.merMod` in `lme4` [@bates2015], with `emmeans` [@emmeans]
(estimated marginal means) and `ggeffects` [@ggeffects] (adjusted predictions / marginal
effects), give point predictions and confidence intervals for the mean or for
marginal effects. `merTools` [@merTools] provides
simulation-based prediction intervals for `merMod` fits. `ciTools` [@ciTools] provides
confidence and prediction intervals for random-intercept models. The `tolerance`
package [@tolerance] provides tolerance intervals for many distributions and some regression
settings, for simpler designs and without the mixed-model degrees-of-freedom
treatment.

What none of these provides, as of December 2026, is tolerance and
new-group-mean intervals across
both random-intercept and random-slope (and fixed-slope stability) designs,
built on the methods of @francq2019, the unweighted-lot-mean
analysis-of-variance closed form of @montes2019, and the
generalized-pivotal-quantity method of @oliva2025, behind a single, uniform,
automatically dispatched interface. `reintervals` fills this gap. The core
methods are published; where the package extends them beyond their published
scope (unbalanced and covariate designs, random slopes, capped degrees of
freedom, the new-group-mean constructions) it says so, and the extensions were
selected and classed by two pre-registered simulation studies.

# Methods and validation

The package exposes four interval verbs (`ci_lmm`, `pi_lmm`, `ti_lmm`,
`new_group_mean_lmm`) over five engines, tagged by `method`: an
expected-mean-square / modified-large-sample construction for random-intercept
models with observed-information degrees of freedom (`ems-mls`, @francq2019,
extended by the package to unbalanced, covariate and fixed-slope designs); a
restricted-maximum-likelihood t-interval for random-slope confidence and
prediction intervals (`reml`); a fitted-value lot-mean analysis of variance for
the random-slope new-group mean (`fv-anova`, a package construction); an
unweighted lot-mean analysis-of-variance closed form for unbalanced
single-observation fixed-slope stability designs (`anova-mls`, @montes2019); and
a generalized-pivotal-quantity Monte-Carlo engine for every random-slope
tolerance interval and, on request, random-intercept models with a single
random factor (`gpq`, @oliva2025). The engine is chosen from the
fitted model's structure, and may be overridden. Where more than one engine can 
produce a tolerance interval for the same design, the results are close but not 
identical: on fixed-slope data with one grouping factor the `ems-mls` and
`anova-mls` engines both apply (`"auto"` picks one by the design; the other can
be forced, with a warning), and their tolerance intervals differ. The
random-slope confidence interval uses `K - 1` degrees of freedom by default
(selected by simulation); the prediction interval uses a generalized
Satterthwaite approximation, with a fallback to a natural (containment) degrees
of freedom when that approximation degenerates --- as it does near
variance-component boundaries, the regime analyzed by @karl2026.

Verification is layered. First, every selectable option value is checked on
continuous integration against a published example, an independent
implementation, an analytic result, or an exact composition of checked values;
the random-slope interval arithmetic is also pinned to committed reference
values (~`1e-9`) computed from fixed extracted variance components, so that
`lme4`'s platform-dependent fitting jitter does not enter. Second, the
published point numbers are reproduced, among them the @montes2019 Appendix A
tolerance interval `(57.25, 75.41)` and the @oliva2025 closed-form content
variance `tau^2 = 8.439`. Third, coverage was studied in two pre-registered
simulation studies, which select the defaults and class every option value as
validated, validated with limitations (reported per row of the result, with a
note naming the failing region), or not validated. 

For the GPQ engine we also measured tolerance-interval coverage directly. Using the
published @oliva2025 data-generating process at `t0 = 20`, sweeping the
between-batch variance ratio and replicating `N_sim = 3000` datasets per
condition, the GPQ batch-mean `(P, gamma)`-tolerance interval attains its nominal
confidence at the paper's Monte-Carlo resolution (`M = 20000`): empirical
coverage is 0.944--0.955 at `gamma = 0.95`, with no condition more than about 1.4
binomial standard errors below nominal. Sub-0.94 coverage seen at low
Monte-Carlo resolution (`M ~ 4000`) is a result of too few generalized-pivotal
draws and resolves at high `M`; the slightest residual softness (~0.944) occurs
at the smallest variance ratio. We make no claim of uniform or conservative
coverage beyond this measurement: the pre-registered studies found a
random-slope region (near-zero slope variance, 10 lots, staggered schedule)
where the two-sided batch-mean interval under-covers, and draws below
`M = 20000` are not validated.

# Scope

Version 1 supports general fixed effects for random-intercept models, and a
single continuous covariate for random-slope models (the stability design). The planned
extension is multi-covariate random-slope intervals.

# References
