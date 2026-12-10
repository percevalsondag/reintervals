# Fixture change log

Edits to files under `tests/testthat/fixtures/` after they were first
committed. One line per change: date, file and field, old value, new value,
reason, source. Data files listed in `SHA256SUMS` get a new recorded hash in
the same commit; `oracles.csv` is the registry and is not hash-pinned (see
`test-fixture-sha256.R`).

- 2026-12-06 | `oracles.csv`, row `montes2019-appa-ti`, field `source_citation` | `slope 0.457` | `slope -0.457` | the paper prints the signed within-lot slope; the text had the magnitude (no test reads this field; `test-ti-montes.R` already asserts -0.457) | Montes, Burdick & Leblond (2019), Table II, p. 45
- 2026-12-09 | `tests/testthat/oq-environment.dcf` (the validated environment of the OQ pin tier), fields `lme4`, `Recorded`; new fields `OS`, `arch`, `BLAS`, `LAPACK` | lme4 2.0.1, recorded 2026-12-04 | lme4 2.1.0 (R 4.5.3, pbkrtest 0.5.5, Matrix 1.7.4, nloptr 2.2.1, numDeriv 2016.8.1.1 unchanged); macOS 27.0, aarch64, R's reference BLAS and LAPACK 3.12.1 | re-qualification: the installed lme4 had moved to 2.1.0, so the OQ tier was skipping; with the gate forced on in a scratch copy of the tests (no committed change), every OQ pin passed at its validated-environment tolerance under lme4 2.1.0: 14 files, 225 pins (628 values), 0 failures; largest deviation 2.9e-3 relative against a pin tolerance of 1e-2 (`test-dispatch.R`, `db$df`), all others below 2.0e-3 | OQ run of 2026-12-09 on the development machine (environment above)
- 2026-12-09 | `tests/testthat/oq-environment.dcf`, fields `OS`, `BLAS`; new fields `OS.family`, `OS.version`, `BLAS.path`, `Compared`, `Not.compared`, `Fields` | `OS: macOS 27.0`; `BLAS:` the library path | `OS.family: Darwin`, `OS.version: macOS 27.0`; `BLAS: reference` (the library identity), `BLAS.path:` the former path; values otherwise unchanged (R 4.5.3, lme4 2.1.0, LAPACK 3.12.1) | the OQ gate now also compares the OS family, the architecture and the BLAS identity; the OS version, the BLAS path and the LAPACK stay recorded, not compared | `oq_current_environment()` and `oq_blas_identity()` in `helper-tolerance.R`, run on the recorded machine
