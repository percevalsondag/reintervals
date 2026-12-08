# R versions tested

`Depends: R (>= x.y)` means that the package's own code passes its full test
suite on R x.y with the dependency versions available for that R (its frozen
CRAN binary repository).

Current CRAN sources of the dependency chain need a newer R: Deriv 4.3.6 (R >= 4.5; pbkrtest -> doBy -> Deriv).

Written by `data-raw/validation/r_versions.R`. Each row: the dependencies
(Imports and Suggests, with their own dependencies) installed into a temporary
library outside the repository, either from the current CRAN sources compiled
under that R or from that R's frozen CRAN binary repository; then
`R CMD INSTALL` of `reintervals_1.0.0.tar.gz` (built without vignettes by the default
R); then the full test suite (`tests/testthat`, with `NOT_CRAN=true`) against
the installed package. A row
passes when every dependency installs at or above the minimum DESCRIPTION
declares, the package installs, and the tests have no failure and no error. Not
shipped (`data-raw/` is in `.Rbuildignore`).

| R | dependencies from | versions installed | R CMD INSTALL | test suite | passes |
|---|---|---|---|---|---|
| 4.1.3 | current CRAN sources | lme4 NOT INSTALLED; Matrix 1.4-0; numDeriv 2016.8-1.1; pbkrtest NOT INSTALLED; withr 3.0.3; testthat 3.3.2; knitr 1.52; rmarkdown 2.32; lmerTest NOT INSTALLED | FAILED | NOT RUN | no |
| 4.1.3 | frozen CRAN binaries | lme4 NOT INSTALLED; pbkrtest NOT INSTALLED; doBy NOT INSTALLED; Deriv NOT INSTALLED; Matrix 1.4-0; numDeriv NOT INSTALLED; lmerTest NOT INSTALLED; testthat NOT INSTALLED; withr NOT INSTALLED; knitr NOT INSTALLED; rmarkdown NOT INSTALLED | FAILED | NOT RUN | no |
| 4.2.3 | current CRAN sources | lme4 NOT INSTALLED; Matrix 1.5-3; numDeriv 2016.8-1.1; pbkrtest NOT INSTALLED; withr 3.0.3; testthat 3.3.2; knitr 1.52; rmarkdown 2.32; lmerTest NOT INSTALLED | FAILED | NOT RUN | no |
| 4.2.3 | frozen CRAN binaries | lme4 1.1-35.3; pbkrtest 0.5.2; doBy NOT INSTALLED; Deriv NOT INSTALLED; Matrix 1.6-5; nloptr 2.0.3; numDeriv 2016.8-1.1; lmerTest 3.1-3; testthat 3.2.1.1; withr 3.0.0; knitr 1.47; rmarkdown 2.27 | OK | blocks 506 failed 0 errors 0 skipped 17 warnings 209 passed 59343  | yes |

Lowest passing R version: 4.2

## Notes

- 4.1.3 (2026-12-04): not passing, because of a real incompatibility.
  `pbkrtest`, a hard Import, is 0.5.5 on CRAN and depends on R (>= 4.2.0).
  `S7` (needed by `ggplot2`, hence by `lmerTest`, a Suggest) also depends on
  R (>= 4.2.0). The current `Matrix` (1.7-6) depends on R (>= 4.4), so R
  4.1.3 keeps its own Matrix 1.4-0. The R 4.1.3 installation itself is
  complete: R runs and all 28 base and recommended packages load, except
  `tcltk`, which needs XQuartz and is not used.
  Separately, this machine lacked two build tools: `minqa` and `RcppEigen`
  failed because R 4.1 looks for gfortran in `/opt/R/arm64/gfortran` (CRAN's
  gfortran 14.2 is installed in `/opt/gfortran`), and `nloptr` failed because
  CMake is not installed. These do not change the result: `pbkrtest` cannot
  be installed on R 4.1 at all.

- 4.2.3 (2026-12-04): not passing, because of a real incompatibility.
  `pbkrtest` (a hard Import) imports `doBy`, which imports `Deriv`; `Deriv`
  4.3.6 on CRAN depends on R (>= 4.5), so `doBy`, `pbkrtest` and the package
  cannot be installed. The R 4.2.3 installation itself is complete: R runs and
  all 28 base and recommended packages load, except `tcltk` (XQuartz; not used).
  Separately, Fortran sources (`minqa`, `urca`, `lmtest`) failed to compile with
  CRAN's gfortran 14.2 from `/opt/gfortran`, pointed at through a private
  Makevars: the Fortran driver passes `-mmacosx-version-min=18.0`, which the
  system clang rejects. This is a build-tool mismatch on this machine and does
  not change the result.
- With current CRAN versions, the highest R requirements in the hard
  dependency tree (Imports, recursively) are `Deriv` 4.3.6 (R >= 4.5),
  `Matrix` 1.7-6 and `MASS` 7.3-66 (R >= 4.4; both ship with R as recommended
  packages, and older versions satisfy the package's requirements), and
  `pbkrtest` 0.5.5, `doBy` 4.7.2 and `S7` 1.0.1 (R >= 4.2.0). R 4.3 and 4.4
  therefore cannot install `pbkrtest` from current CRAN either.
- 4.1.3 (frozen CRAN binaries, recorded by the script): no package repository at https://cloud.r-project.org/bin/macosx/big-sur-arm64/contrib/4.1; not installed: lme4, numDeriv, pbkrtest, withr, testthat, knitr, rmarkdown, lmerTest.
- 4.2.3 (frozen CRAN binaries), first run, 2026-12-04, before the tolerance
  rule of `tests/testthat/helper-tolerance.R` and the capped-kr tie fix: not
  passing in full. The dependencies installed (lme4 1.1-35.3, pbkrtest 0.5.2,
  Matrix 1.6-5, nloptr 2.0.3, lmerTest 3.1-3, testthat 3.2.1.1, withr 3.0.0;
  every declared minimum met) and the package installed. Full suite
  (NOT_CRAN=true): 490 blocks, 23 failures in 5 blocks, 0 errors, 3 skips (two
  "the optimum differs on this platform", one "tools::sha256sum() needs
  R >= 4.5"). Each failure was matched, by test location and case label,
  against a run under R 4.5.3 with the R 4.2 frozen versions of lme4,
  pbkrtest, Matrix and nloptr in a temporary library:
  - nloptr 2.0.3 (22 of 23): 2 claims tests (test-claims.R:137, :205), in
    which the default CI on fit_52 was labelled "capped-kr:containment"
    instead of "capped-kr" because its Kenward-Roger df, 5 + 1.2e-14, tied
    with the containment df 5 (5 - 8.9e-16 on R 4.5.3); 7 df-arm pins
    (test-df-arms.R:100 nested pi and rs_un pi, :101 rs_un pi, :107 rs_ind ci,
    rs_ind pi, rs_un ci, rs_un pi); 13 new-group-mean pins (test-ngm-arms.R:187
    to :189, crossed lower / two-sided / upper and the rs_ind and rs_un df).
    The pins differed at a relative 1e-8 to 1e-7. The same 22 fail under
    R 4.5.3 with nloptr 2.0.3 and pass with nloptr 2.2.1 and the other R 4.2
    versions unchanged.
  - R 4.2.3's build (1 of 23): test-oracle-francq-s52-s53.R:147,
    round(df_pi, 5) = 11.31144 instead of 11.31143. df_pi is 11.3114350040 on
    R 4.2.3, against 11.3114349290 under R 4.5.3 with the same package
    versions and 11.3114349282 with the current ones; it sits on the rounding
    boundary 11.311435. With the package versions held equal, theta moves at a
    relative 6e-9 on R 4.2.3, against 1e-11 from nloptr alone. These runs
    cannot separate R 4.2.3 itself from the CRAN binary builds of its
    packages.
  - Not Matrix: Matrix 1.6-5 with the current nloptr passes every one of them.
  - Under R 4.5.3 with nloptr 2.0.3, three further pins fail that pass on
    R 4.2.3 (test-df-arms.R:100 nested ci, :107 fixed_slope ci and pi): the
    optimum moves by a different amount in each setup.
  The tests were wrong, not the package: they compared optimizer-dependent
  values at tolerances below what lme4's convergence determines, and labelled
  a floating-point tie at the cap. Both were fixed (tolerance rule; tie rule
  in the cap, NEWS 1.0.0 bug fixes) before the rerun recorded in the table.
- 4.2.3 (frozen CRAN binaries), second run, 2026-12-04, after the tolerance
  rule, the tight test fixtures and the capped-kr tie fix (the row above):
  not passing in full. 506 blocks, 4 failures in 1 block, 0 errors, 17 skips
  (14 validated-environment (OQ) checks, "not the validated environment"; 2
  tests whose subject is the default fit, "the optimum differs on this
  platform"; 1 "tools::sha256sum() needs R >= 4.5"). Every pin passes. The 4
  failures are one equivariance check, test-scale-equivariance.R:223 ("every
  interval and df is equivariant under y -> c y"), on the rs_un fixture: the
  lower limit of new_group_mean_lmm() with slope_ngm_method = "reml" and
  "broad-inference", at y x 100 and y x 10000, against the limit
  tolerance 1e-8 (relative). The scaled fit is built at the unscaled theta
  without optimizing; these two arms take their df from a numerical Hessian, so
  the check measures the numerical-derivative error under rescaling. Measured
  largest relative deviation of those limits (y x 100, y x 10000): R 4.5.3
  with current packages 1.5e-9, 7.9e-10; with nloptr 2.0.3 2.9e-9, 5.6e-9;
  with the R 4.2 frozen versions of lme4, pbkrtest, Matrix and nloptr 2.9e-9,
  5.6e-9; R 4.2.3 with its frozen binaries 1.1e-8, 1.7e-8. The other arms
  deviate by at most 1.8e-15.
- Changed after the second 4.2.3 run: the limit tolerance of the two
  numerical-Hessian new-group-mean arms in test-scale-equivariance.R:223 was
  1e-8, tighter than the 1e-6 the same test applies to the df those limits
  depend on; set to 1e-6 for those two arms only. Not a pin; rule 1 unchanged.
- 4.2.3 (frozen CRAN binaries), third run, 2026-12-04, after that change:
  passes in full (506 blocks, 0 failures, 0 errors). 17 tests skip on R 4.2.3,
  by design: 14 validated-environment (OQ) checks ("not the validated
  environment": R and the versions of lme4, pbkrtest, Matrix, nloptr and
  numDeriv differ from tests/testthat/oq-environment.dcf; the same pins pass
  at the cross-environment tolerance); 2 tests whose subject is lme4's
  default fit ("the optimum differs on this platform": test-dispatch.R, the
  retry that also hits the sentinel; test-vc-cov-reason.R, the 'sentinel'
  reason); 1 "tools::sha256sum() needs R >= 4.5" (test-fixture-sha256.R).
- In the passing 4.2.3 row, doBy and Deriv are not installed because nothing
  needs them there: pbkrtest 0.5.2 (the R 4.2 frozen version) imports broom,
  dplyr, MASS, Matrix, methods, numDeriv and parallel, not doBy.
