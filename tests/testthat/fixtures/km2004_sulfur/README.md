# km2004_sulfur

Oracle `km2004-ex2-sulfur` (`../oracles.csv`), checked by `test-oracle-km2004.R`.

- **Paper.** Krishnamoorthy K, Mathew T (2004). One-sided tolerance limits in
  balanced and unbalanced one-way random models based on generalized
  confidence intervals. *Technometrics* 46(1):44-52.
  doi:10.1198/004017004000000103. Section 7, Example 2 (p. 52); the
  generalized pivotal quantity is eq. (17) (Section 5, p. 50) on the pivots of
  eq. (4) (p. 45).
- **`printed.csv`.** The printed numbers only: k = 4 bottles, n = 2
  measurements per bottle, the summary statistics xbar = 4.64375,
  ss_tau = 0.0105375 and ss_e = 0.0164500, and the (0.99, 0.95) upper
  tolerance limits for the true-value distribution N(mu, sigma_tau^2): the
  approximation G3tilde = 4.9207 (eq. 18) and the simulated G3 = 4.9058
  (eq. 19; 10000 simulations, so it carries the authors' Monte-Carlo error,
  about 0.005).
- **Data.** The paper prints the sufficient statistics, not the eight
  measurements. On balanced one-way data the GPQ depends on the data only
  through (xbar, ss_tau, ss_e), so the test builds a balanced data set that
  reproduces them exactly (bottle means xbar +/- sqrt(ss_tau / (4 n)), each
  bottle's two values its mean +/- sqrt(ss_e / 8)).
- **Transcription.** Transcribed on 2026-12-03; verified by recomputing
  G3tilde = 4.9207 from the printed statistics with eq. (18).
- **SHA-256:**
  - `printed.csv`: `2472a3884267d4e099ee56dea8e7a4f9afd447ea14854bde176855a2967d2369`
