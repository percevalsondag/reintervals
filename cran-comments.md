## Submission

This is an update of reintervals 0.2.0 (on CRAN) to 1.0.0: a major update with validated defaults and a
validation class reported on each result; see NEWS.

## Test environments

- Local: macOS 27.0 (Apple silicon), R 4.6.2.
- GitHub Actions: ubuntu-latest (R release, devel, oldrel-1), windows-latest (R release), macos-15 (R release):
  all five jobs passed.
- win-builder: R-devel (2026-12-27 r91164 ucrt): Status OK.
- win-builder: R-release (R 4.6.2 ucrt): Status OK.

## R CMD check results

Local `R CMD check --as-cran`: 0 errors | 0 warnings | 1 note.

- checking HTML version of manual: "Skipping checking HTML validation: 'tidy' doesn't look like recent enough HTML Tidy."
  This NOTE comes from the local machine (its HTML Tidy is too old), not from the package.

The ORCID link in DESCRIPTION may return status 403 to automated checks; it is valid.

## Reverse dependencies

There are no reverse dependencies on CRAN.
