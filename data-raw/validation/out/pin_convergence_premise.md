# Convergence of the test fixtures (premise of the tolerance rule)

Written by `data-raw/validation/pin_convergence_premise.R`; evidence for rule 1
of `tests/testthat/helper-tolerance.R`. Tight = nloptwrap with `TIGHT_OPTCTRL`
(`tests/testthat/helper-convergence.R`); bobyqa with `rhoend = 1e-12`. Relative
differences are the largest over the theta components. Not shipped.

R 4.5.3, lme4 2.0.1, nloptr 2.2.1, Matrix 1.7.4.

## Theta and REML criterion

| fixture | theta_tight_vs_bobyqa | reml_tight_minus_bobyqa | theta_default_vs_tight | reml_default_minus_tight |
|---|---|---|---|---|
| nested | 3.7e-08 | 0.0e+00 | 1.5e-04 | 1.3e-07 |
| crossed | 1.6e-08 | 2.8e-14 | 2.5e-06 | 6.4e-11 |
| rs_un | 1.7e-06 | -2.3e-13 | 9.2e-06 | 1.5e-09 |

## Per component

`determinacy_1e12`: the relative theta change that a REML criterion change of
1e-12 allows, from the curvature (rs_un only).

| fixture | component | theta | tight_vs_bobyqa | default_vs_tight | determinacy_1e12 |
|---|---|---|---|---|---|
| nested | 1 | 1.0524521 | 3.7e-08 | 1.0e-05 |  |
| nested | 2 | 1.9125902 | 2.6e-08 | 1.5e-04 |  |
| crossed | 1 | 0.8560053 | 9.9e-09 | 1.7e-06 |  |
| crossed | 2 | 0.8473790 | 1.4e-08 | 2.5e-06 |  |
| crossed | 3 | 1.0261192 | 1.6e-08 | 1.7e-06 |  |
| rs_un | 1 | 0.9667329 | 7.7e-08 | 9.2e-06 | 2.4e-07 |
| rs_un | 2 | 0.0151691 | 1.7e-06 | 5.7e-07 | 4.6e-06 |
| rs_un | 3 | 0.2309096 | 6.2e-09 | 1.6e-06 | 2.2e-07 |

## Pinned quantities on rs_un, tight nloptwrap versus tight bobyqa

`df_rel`: largest relative df difference; `limits_halfwidth`: largest limit
difference divided by the interval's half-width (Days = 0, 5, 12; two-sided,
lower, upper).

| verb | df_rel | limits_halfwidth |
|---|---|---|
| ci_lmm | 0.0e+00 | 7.9e-08 |
| pi_lmm | 5.6e-07 | 8.0e-08 |
| new_group_mean_lmm | 0.0e+00 | 0.0e+00 |

Largest difference on a pinned quantity: 5.6e-07. Margin of the 1e-4 tolerance: 177x.

## Interval limits at lme4's default convergence

Default versus tight convergence on every fixture of `ngm_arm_fits()`:
the largest limit shift divided by the interval's half-width (two-sided and
one-sided rows).

| fixture | verb | limit_shift_halfwidth |
|---|---|---|
| oneway_bal | ci_lmm | 3.8e-08 |
| oneway_bal | pi_lmm | 3.1e-08 |
| oneway_bal | new_group_mean_lmm | 0.0e+00 |
| oneway_unbal | ci_lmm | 1.9e-08 |
| oneway_unbal | pi_lmm | 1.2e-08 |
| oneway_unbal | new_group_mean_lmm | 0.0e+00 |
| nested | ci_lmm | 1.2e-04 |
| nested | pi_lmm | 8.4e-05 |
| nested | new_group_mean_lmm | 9.2e-05 |
| crossed | ci_lmm | 7.0e-07 |
| crossed | pi_lmm | 1.7e-07 |
| crossed | new_group_mean_lmm | 4.7e-07 |
| fixed_slope | ci_lmm | 2.2e-09 |
| fixed_slope | pi_lmm | 1.3e-09 |
| fixed_slope | new_group_mean_lmm | 0.0e+00 |
| oneway_cov | ci_lmm | 1.9e-09 |
| oneway_cov | pi_lmm | 1.7e-09 |
| oneway_cov | new_group_mean_lmm | 0.0e+00 |
| rs_un | ci_lmm | 5.9e-06 |
| rs_un | pi_lmm | 4.8e-06 |
| rs_un | new_group_mean_lmm | 0.0e+00 |
| rs_ind | ci_lmm | 2.0e-06 |
| rs_ind | pi_lmm | 2.6e-06 |
| rs_ind | new_group_mean_lmm | 0.0e+00 |

Largest limit shift at the default convergence: 1.2e-04 of the half-width.
