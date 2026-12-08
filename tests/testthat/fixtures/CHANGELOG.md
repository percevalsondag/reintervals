# Fixture change log

Edits to files under `tests/testthat/fixtures/` after they were first
committed. One line per change: date, file and field, old value, new value,
reason, source. Data files listed in `SHA256SUMS` get a new recorded hash in
the same commit; `oracles.csv` is the registry and is not hash-pinned (see
`test-fixture-sha256.R`).

- 2026-12-06 | `oracles.csv`, row `montes2019-appa-ti`, field `source_citation` | `slope 0.457` | `slope -0.457` | the paper prints the signed within-lot slope; the text had the magnitude (no test reads this field; `test-ti-montes.R` already asserts -0.457) | Montes, Burdick & Leblond (2019), Table II, p. 45
