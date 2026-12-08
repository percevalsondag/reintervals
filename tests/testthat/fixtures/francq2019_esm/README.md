# francq2019_esm

Oracle `francq2019-s51-esm` (`../oracles.csv`), checked by
`test-oracle-francq-s51.R`.

- **Source.** Supporting Information, Table 1, of Francq BG, Lin D, Hoyer W
  (2019). *Statistics in Medicine* 38(30):5603-5622. doi:10.1002/sim.8386.
  Orthopedic surgery data: error on safe margin (ESM) of 23 surgeons
  (seniority 1 = senior, 2 = junior), each with both procedures (1 = free hand,
  2 = navigated) at 4 slices. 184 rows.
- **Transcription.** Transcribed from the Supporting Information Table 1 (the
  text of the supplement PDF) on 2026-11-22; verified against the section 5.1
  variances (below). `data.csv` has a `#` header naming the source and the
  check, then `surgeon,seniority,procedure,slice,esm`. The PDF is not in the
  repo.
- **Check.** Per-procedure REML fits, `esm ~ 0 + factor(slice) + (1 | surgeon)`,
  give surgeon / residual variances 7.349 / 18.074 (free hand) and
  0.447 / 3.611 (navigated), as printed in section 5.1. The test also
  reproduces the corrected Table 2 (erratum, Statistics in Medicine 39(14):2015, doi:10.1002/sim.8548).
- **SHA-256:** `data.csv`
  `ccf63450d900e214e89fac7407c1d69d043ee0265459d873f3408ecf2940cff8` (the provenance header line was reworded on 2026-11-25; the data
  rows are unchanged)
