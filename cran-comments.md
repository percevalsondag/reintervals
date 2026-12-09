## Submission

This is an update of reintervals 0.2.0 (on CRAN) to 1.0.0.
Preview builds before submission report version 0.2.0.9000; the version is set to 1.0.0 for submission.

## Changes since 0.2.0

New defaults chosen by two simulation studies (a Kenward-Roger confidence-interval df and a prediction-interval
df capped at the containment df), validation classes reported per row in a `validation_class` column (with
once-per-session notices for user-chosen options and untested levels, and a warning on every call for designs
outside the simulated set), and a `construction` output column.
The random-slope REML tolerance interval is removed (GPQ replaces it); GPQ is extended to random-intercept models.

## New hard dependency

'pbkrtest' moves from Suggests to Imports. The new default random-intercept confidence interval
(`ci_df = "capped-kr"`) uses its Kenward-Roger standard error and df (`pbkrtest::vcovAdj()`,
`pbkrtest::Lb_ddf()`) on every call, so the package cannot compute its default interval without it.

## Test environments

- Local: macOS 27.0 (aarch64-apple-darwin20), R 4.5.3.
- win-builder: R-devel and R-release (submitted; results below).

## R CMD check results

Local `R CMD check --as-cran`: 0 errors | 0 warnings | 1 note.

```
* checking HTML version of manual ... NOTE
Skipping checking HTML validation: 'tidy' doesn't look like recent enough HTML Tidy.
```

This NOTE comes from the local machine (its HTML Tidy is too old), not from the package.

win-builder: results pending.

## Reverse dependencies

There are no reverse dependencies on CRAN.
