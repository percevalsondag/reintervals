# Verification of slope_ngm_method = "gpq" (the generalized prediction
# interval for a new lot's mean on the GPQ pivots) against the independent
# implementation ind_gpq_ngm() (helper-independent.R), written from
# Oliva-Aviles & Hauser (2025, Eqs. 3-5 and Steps 1-3) and the generalized
# prediction step of Lin & Liao (2006), as given in Krishnamoorthy & Mathew
# (2009, eq. 12.2.11; eq. 12.2.15), with an independent N(0, 1) draw: per-lot OLS lines with lm.fit(), the between-lot variance
# pivot solved per draw by uniroot(), quantiles of R_new.

ngm_gpq <- function(m, t0s, seed, M, sides = "two.sided") {
  ind_quiet(new_group_mean_lmm(m, newdata = data.frame(Days = t0s), sides = sides,
    control = lmm_interval_control(slope_ngm_method = "gpq", seed = seed, M = M)))
}

## (1) Same pivot draws. The documented seed contract (?lmm_interval_control,
## ?ti_lmm): under withr::with_seed(seed), U ~ chi2(n - 2K), Q ~ chi2(K - 1),
## Z ~ N(0, 1), then Z_new ~ N(0, 1), M each. On the same draws the two
## implementations differ only by the root solver of the between-lot variance
## pivot (package: 80-step bisection; here uniroot() at tol 1e-13): tolerance
## 1e-8 relative.
test_that("slope_ngm_method = 'gpq' equals the independent implementation on the same pivot draws", {
  d <- lme4::sleepstudy
  m <- ind_fit(Reaction ~ Days + (1 + Days | Subject), d)
  K <- nlevels(d$Subject); n <- nrow(d); M <- 20000; seed <- 123
  t0s <- c(0, 4.5, 15)
  dr <- withr::with_seed(seed, list(U = stats::rchisq(M, n - 2 * K), Q = stats::rchisq(M, K - 1),
                                    Z = stats::rnorm(M), Zn = stats::rnorm(M)))
  for (s in c("two.sided", "lower", "upper")) {
    x <- ngm_gpq(m, t0s, seed, M, sides = s)
    for (i in seq_along(t0s)) {
      r <- ind_gpq_ngm(d$Reaction, d$Days, d$Subject, t0s[i], dr$U, dr$Q, dr$Z, dr$Zn,
                       sides = s)
      expect_equal(c(x$lower[i], x$upper[i]), c(r$lower, r$upper), tolerance = 1e-8,
                   info = paste(s, t0s[i]))
      skip_on_cran()   # CRAN runs the first side and time point only
    }
  }
})

## (2) Independent random streams, M = 1e5 each. Each limit is a Monte-Carlo
## estimate with standard error se (the package's MC-section SE; for the
## independent implementation the same 20-section SE computed here); the two
## agree within 4 combined SE, sqrt(se_pkg^2 + se_ind^2) (a two-sided 6e-5
## false-alarm rate per limit under normal MC error; the streams are fixed
## by their seeds, so the test is deterministic). Observed |z| <= 1.06.
test_that("slope_ngm_method = 'gpq' agrees with the independent implementation on independent draws within 4 Monte-Carlo SE", {
  d <- lme4::sleepstudy
  m <- ind_fit(Reaction ~ Days + (1 + Days | Subject), d)
  skip_on_cran()   # 100000 draws, twice
  K <- nlevels(d$Subject); n <- nrow(d); M <- 1e5
  t0s <- c(0, 15)
  x <- ngm_gpq(m, t0s, seed = 1, M = M)
  dr <- withr::with_seed(98765, list(U = stats::rchisq(M, n - 2 * K), Q = stats::rchisq(M, K - 1),
                                     Z = stats::rnorm(M), Zn = stats::rnorm(M)))
  sec <- rep(1:20, each = M / 20)
  for (i in seq_along(t0s)) {
    r <- ind_gpq_ngm(d$Reaction, d$Days, d$Subject, t0s[i], dr$U, dr$Q, dr$Z, dr$Zn)
    sl <- vapply(1:20, function(s) stats::quantile(r$Rnew[sec == s], c(0.025, 0.975),
                                                   names = FALSE, type = 7), numeric(2))
    se_ind <- apply(sl, 1, stats::sd) / sqrt(20)
    se_pkg <- c(ind_dg(x)$mc_se_lower[i], ind_dg(x)$mc_se_upper[i])
    z <- (c(x$lower[i], x$upper[i]) - c(r$lower, r$upper)) / sqrt(se_pkg^2 + se_ind^2)
    expect_true(all(abs(z) < 4), info = paste(t0s[i], paste(round(z, 2), collapse = " ")))
  }
})
