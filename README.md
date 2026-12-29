
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# reintervals

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/reintervals)](https://CRAN.R-project.org/package=reintervals)
<!-- badges: end -->

> Confidence, prediction, tolerance, and new-group-mean intervals for
> linear mixed models.

`reintervals` computes four kinds of interval for linear mixed models
fitted with [lme4](https://cran.r-project.org/package=lme4): confidence
intervals for the mean, prediction intervals for a future measurement,
tolerance intervals, and intervals for the mean of a new group or lot.
It is a general package for mixed models. It has particular support for
stability studies, shelf life and bioassays in the pharmaceutical
industry.

## Why this package

- **One interface.** The four functions take the same arguments and
  return the same data frame. The method is selected from the fitted
  model.
- **Published methods.** The package implements the methods of Francq,
  Lin & Hoyer (2019), Hoffman & Kringle (2005), Montes, Burdick &
  Leblond (2019) and Oliva-Aviles & Hauser (2025). It states where it
  extends them, for example to unbalanced designs, covariates and random
  slopes.
- **Known performance.** Three simulation studies measured how often the
  intervals contain the true value. Every row of a result carries a
  validation class.

Other R packages cover related tasks. `lme4`, `emmeans` and `ggeffects`
give predictions, and `emmeans` and `ggeffects` confidence intervals for
means. `merTools` gives prediction intervals by simulation, and
`tolerance` gives tolerance intervals for many distributions and for
regression.

## Installation

Install the released version from CRAN:

``` r
install.packages("reintervals")
```

Or the development version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("percevalsondag/reintervals")
```

## Quick start

`mbl_appendix_a` contains stability data for 11 lots (Montes, Burdick &
Leblond 2019).

``` r
library(reintervals)

fit <- lme4::lmer(Y ~ Month + (1 | Lot), data = mbl_appendix_a)

# 95% confidence interval for the mean at month 12
ci_lmm(fit, newdata = data.frame(Month = 12))
#> <lmm_interval> ci  (method = ems-mls, construction = capped-kr:containment, design = random_intercept_fixed_slope)
#>  Month type estimate    lower  upper level  P     sides validation_class singular
#>     12   ci 66.25067 64.47334 68.028  0.95 NA two.sided                a    FALSE
#>  boundary vg_floored
#>        NA         NA
#> Computation details (degrees of freedom, method used): attr(x, "diagnostics").

# limits for at least 99% of future measurements, with 95% confidence
ti_lmm(fit, newdata = data.frame(Month = 12), P = 0.99)
#> <lmm_interval> ti  (method = anova-mls, construction = anova-mls, design = random_intercept_fixed_slope)
#>  Month type estimate    lower    upper level    P     sides validation_class singular
#>     12   ti 66.33349 57.25272 75.41425  0.95 0.99 two.sided                b    FALSE
#>  boundary vg_floored
#>     FALSE         NA
#> Computation details (degrees of freedom, method used): attr(x, "diagnostics").
#> Validation: 1 row(s) validated with limitations (class b). Reasons: attr(x, "validation_notes"). Details: vignette("validation-summary").
```

The tolerance interval is the one published by Montes, Burdick & Leblond
(2019): (57.25, 75.41).

`validation_class` is `"a"` (validated), `"b"` (validated with
limitations) or `"c"` (not validated). The defaults never warn about
their class; non-default options of class b or c, and designs that were
not studied, give a warning (details in
`vignette("validation-summary")`).

## The four functions

| Function | Computes |
|----|----|
| `ci_lmm()` | confidence interval for the mean |
| `pi_lmm()` | prediction interval for one future measurement |
| `ti_lmm()` | tolerance interval for a proportion `P` of future measurements, or of the group means with `over = "group_mean"` |
| `new_group_mean_lmm()` | interval for the true mean of one new group or lot |

`lmm_predict(model, interval = ...)` gives access to all four in the
style of `predict()`. `lmm_interval_control()` sets the options, such as
the rule for the degrees of freedom and the seed of the Monte Carlo
method.

## Models and methods

The method depends on the model and on the interval:

| Model | Confidence and prediction | Tolerance | New-group mean |
|----|----|----|----|
| One grouping factor | `ems-mls` | `anova-mls` | `anova-mls` |
| One grouping factor with covariates | `ems-mls` | `ems-mls` | `ems-mls` |
| Two nested factors | `ems-mls` | `ems-mls` | `ems-mls` |
| Two crossed factors with interaction | `ems-mls` | `ems-mls` | `ems-mls` |
| Random intercept and fixed time slope, same times for every lot | `ems-mls` | `ems-mls` | `anova-mls` |
| Random intercept and fixed time slope, any other schedule | `ems-mls` | `anova-mls` | `anova-mls` |
| Random intercept and random slope | `reml` | `gpq` | `fv-anova` |

- `ems-mls`: expected mean squares with a modified large-sample bound
  (Francq, Lin & Hoyer 2019)
- `anova-mls`: analysis of variance of the group means (Hoffman &
  Kringle 2005; Montes, Burdick & Leblond 2019)
- `reml`: t intervals from the REML fit
- `gpq`: generalized pivotal quantity, a Monte Carlo method
  (Oliva-Aviles & Hauser
  2025) 
- `fv-anova`: t interval from one regression line per lot

All intervals can be two-sided or one-sided. Two functions,
`ti_anova_raw()` and `ti_gpq_raw()`, compute tolerance intervals
directly from data vectors, without a fitted model.

**Scope.** Random-intercept models can have any fixed effects, except
that `ti_lmm()` refuses a time slope combined with nested or crossed
factors. Random-slope models can have one continuous covariate and no
other fixed effect. `vignette("choosing-an-interval")` lists the options
and the models that are refused or not validated.

## Validation

Every selectable option value is verified against a published example,
an independent implementation, an analytic result, or an exact
combination of verified values. The independent implementations are
other packages, the published formulas written again in the test files,
and results of the supplementary code of Oliva-Aviles & Hauser (2025),
which was run once outside this repository and is not included in it.

The tests reproduce published examples of Francq, Lin & Hoyer (2019,
sections 5.1 to 5.3, with the corrected Table 2), Hoffman & Kringle
(2005, 2007), Montes, Burdick & Leblond (2019), Liao, Lin & Iyer (2005),
Krishnamoorthy & Mathew (2004) and Oliva-Aviles & Hauser (2025).

Coverage was measured in three simulation studies, each with its design
and pass rule fixed in writing before its results were seen; studies 2
and 3 were designed after the results of study 1.
`vignette("validation-summary")` gives the results and the class of
every option.

## License and citation

MIT © Perceval Sondag. Please cite the package
(`citation("reintervals")`) and the underlying methods:

- Francq BG, Lin D, Hoyer W (2019). Confidence, prediction, and
  tolerance in linear mixed models. *Statistics in Medicine*
  38(30):5603-5622. <doi:10.1002/sim.8386>
- Hoffman D, Kringle R (2005). Two-sided tolerance intervals for
  balanced and unbalanced random effects models. *Journal of
  Biopharmaceutical Statistics* 15(2):283-293.
  <doi:10.1081/BIP-200048826>
- Montes RO, Burdick RK, Leblond DJ (2019). Simple approach to calculate
  random effects model tolerance intervals to set release and shelf-life
  specification limits of pharmaceutical products. *PDA Journal of
  Pharmaceutical Science and Technology* 73(1):39-59.
  <doi:10.5731/pdajpst.2018.008839>
- Oliva-Aviles C, Hauser P (2025). Tolerance intervals under a class of
  unbalanced linear mixed models. *Technometrics* 67(2):193-202.
  <doi:10.1080/00401706.2024.2407324>
