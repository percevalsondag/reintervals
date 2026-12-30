# One-sided GPQ tolerance limit for the true-value distribution N(mu, sigma_tau^2)
# of a one-way random model: ti_lmm(method = "gpq", over = "group_mean",
# sides = "upper") against Krishnamoorthy K, Mathew T (2004). One-sided
# tolerance limits in balanced and unbalanced one-way random models based on
# generalized confidence intervals. Technometrics 46(1):44-52.
# doi:10.1198/004017004000000103.
#
# oracle: km2004-ex2-sulfur      (fixtures/km2004_sulfur; Section 7, Example 2)
# oracle: km2004-ex3-moisture    (pending, not collectable: Example 3 prints
#                                 only the unweighted-means summaries; see below)
#
# On balanced one-way data the package's GPQ (Oliva-Aviles & Hauser 2025, section
# 4.1, c_resid = 0) is the generalized pivotal quantity T3 of KM 2004, eq. (17),
# on the pivots of their eq. (4): with all n_k = n the tau2 solve has the closed
# form R_tau2 = ss_tau / (n U_tau) - ss_e / (n U_e), the GPQ of the mean has
# variance ss_tau / (k n U_tau), and the content standard deviation is
# sqrt(max(0, R_tau2)), KM's [.]_+. The paper prints the sufficient statistics,
# not the data; the test builds a balanced data set reproducing them exactly.

km_printed <- function() {
  p <- utils::read.csv(test_path("fixtures", "km2004_sulfur", "printed.csv"),
                       comment.char = "#")
  stats::setNames(p$value, p$quantity)
}

## A balanced data set with k bottles of n = 2 measurements whose grand mean,
## between-bottle SS (n * sum (ybar_i - ybar)^2) and within SS are the printed
## xbar, ss_tau and ss_e.
km_data <- function(p) {
  k <- p[["k"]]; n <- p[["n"]]
  stopifnot(k == 4, n == 2)
  m <- p[["xbar"]] + c(1, -1, 1, -1) * sqrt(p[["ss_tau"]] / (k * n))
  d <- sqrt(p[["ss_e"]] / (2 * k))
  data.frame(bottle = factor(rep(seq_len(k), each = n)),
             sulfur = as.vector(rbind(m - d, m + d)))
}

test_that("km2004-ex2-sulfur: the printed statistics reproduce the printed approximation G3tilde (eq. 18) and the built data reproduce the statistics", {
  p <- km_printed()
  k <- p[["k"]]; n <- p[["n"]]; g <- p[["gamma"]]
  ## eq. (18): G3tilde = xbar + t_{k-1}(delta3; gamma) sqrt(ss_tau / (k (k - 1) n)),
  ## delta3 = z_p {k - (k - 1)/(n - 1) ss_e/ss_tau F_{k-1, k(n-1)}(1 - gamma)}_+^(1/2)
  d3 <- stats::qnorm(p[["p"]]) *
    sqrt(max(0, k - (k - 1) / (n - 1) * p[["ss_e"]] / p[["ss_tau"]] *
               stats::qf(1 - g, k - 1, k * (n - 1))))
  G3t <- p[["xbar"]] + stats::qt(g, k - 1, ncp = d3) * sqrt(p[["ss_tau"]] / (k * (k - 1) * n))
  expect_printed(G3t, p[["G3tilde"]], digits = 4)
  d <- km_data(p)
  ybar <- tapply(d$sulfur, d$bottle, mean)
  expect_equal(mean(d$sulfur), p[["xbar"]], tolerance = 1e-12)
  expect_equal(n * sum((ybar - mean(d$sulfur))^2), p[["ss_tau"]], tolerance = 1e-10)
  expect_equal(sum((d$sulfur - ybar[d$bottle])^2), p[["ss_e"]], tolerance = 1e-10)
})

test_that("km2004-ex2-sulfur: the (0.99, 0.95) upper GPQ limit for N(mu, sigma_tau^2) reproduces G3 = 4.9058 within Monte-Carlo error", {
  p <- km_printed()
  d <- km_data(p)
  fm <- suppressMessages(lme4::lmer(sulfur ~ 1 + (1 | bottle), data = d))
  M <- 200000L; seed <- 1L
  local_validation_notices()
  w <- character(0)
  r <- withCallingHandlers(
    ti_lmm(fm, P = p[["p"]], level = p[["gamma"]], over = "group_mean", sides = "upper",
           method = "gpq", control = lmm_interval_control(seed = seed, M = M)),
    warning = function(cnd) { w <<- c(w, class(cnd)[1]); invokeRestart("muffleWarning") })
  ## the random-intercept group-mean target is validated with limitations
  ## (class b; method = "gpq" is the user's choice: one validation warning)
  expect_identical(unique(w), "reintervals_validation_warning")
  expect_identical(r$validation_class, "b")
  dg <- attr(r, "diagnostics")
  expect_identical(r$method, "gpq")
  expect_identical(dg$c_resid, 0)
  expect_identical(c(dg$K, dg$df_resid), c(4L, 4L))   # U_tau ~ chi2(3), U_e ~ chi2(4)
  expect_identical(r$lower, -Inf)
  ## Gate: the printed G3 is a 10000-draw simulation, so it carries the authors'
  ## Monte-Carlo SD, about the package's MC SD x sqrt(M / 10000) (0.0050 here;
  ## 400 subsamples of 10000 draws from a 2e6-draw simulation of eq. (17) give
  ## 0.0052). 3 x the combined MC SD plus half a printed unit.
  sd_ours <- dg$mc_se_upper
  sd_theirs <- sd_ours * sqrt(M / 10000)
  gate <- 3 * sqrt(sd_ours^2 + sd_theirs^2) + 0.00005
  expect_lt(sd_ours, 0.002)
  expect_true(abs(r$upper - p[["G3"]]) <= gate,
              info = sprintf("package %.5f, printed %.4f, gate %.4f", r$upper, p[["G3"]], gate))
  ## regression pin (seed 1, M = 200000)
  expect_equal(r$upper, 4.9051142, tolerance = 1e-6)
  cat(sprintf(paste0("\nkm2004-ex2-sulfur: printed G3 %.4f; package %.5f (M = %d, seed %d, ",
                     "MC SD %.5f); deviation %.5f = %.2f x the authors' MC SD\n"),
              p[["G3"]], r$upper, M, seed, sd_ours, r$upper - p[["G3"]],
              (r$upper - p[["G3"]]) / sd_theirs))
})

test_that("km2004-ex2-sulfur: the package limit equals an independent simulation of KM 2004 eq. (17) within Monte-Carlo error", {
  skip_on_cran()   # Monte Carlo cross-check; the published value runs on CRAN
  ## T3 = xbar - Z / sqrt(U_tau) sqrt(ss_tau / (k n))
  ##      + z_p / sqrt(n) [ss_tau / U_tau - ss_e / U_e]_+^(1/2),
  ## Z ~ N(0, 1), U_tau ~ chi2(k - 1), U_e ~ chi2(k (n - 1)) (eq. 4); G3 is its
  ## gamma-quantile (eq. 19). Independent draws, no package code.
  p <- km_printed()
  k <- p[["k"]]; n <- p[["n"]]
  Mi <- 2e6
  T3 <- withr::with_seed(20041, {
    Z <- stats::rnorm(Mi); Ut <- stats::rchisq(Mi, k - 1); Ue <- stats::rchisq(Mi, k * (n - 1))
    p[["xbar"]] - Z / sqrt(Ut) * sqrt(p[["ss_tau"]] / (k * n)) +
      stats::qnorm(p[["p"]]) / sqrt(n) * sqrt(pmax(0, p[["ss_tau"]] / Ut - p[["ss_e"]] / Ue))
  })
  G3_ind <- stats::quantile(T3, p[["gamma"]], names = FALSE)
  ## its MC SD: 20 sections of 1e5 draws
  sec <- vapply(split(T3, rep(1:20, each = Mi / 20)), stats::quantile, 0,
                probs = p[["gamma"]], names = FALSE)
  sd_ind <- stats::sd(sec) / sqrt(20)
  d <- km_data(p)
  fm <- suppressMessages(lme4::lmer(sulfur ~ 1 + (1 | bottle), data = d))
  r <- suppressWarnings(ti_lmm(fm, P = p[["p"]], level = p[["gamma"]], over = "group_mean",
                               sides = "upper", method = "gpq",
                               control = lmm_interval_control(seed = 1L, M = 200000L)))
  sd_pkg <- attr(r, "diagnostics")$mc_se_upper
  expect_true(abs(r$upper - G3_ind) <= 4 * sqrt(sd_pkg^2 + sd_ind^2),
              info = sprintf("package %.5f, eq. (17) %.5f, 4 x combined MC SD %.5f",
                             r$upper, G3_ind, 4 * sqrt(sd_pkg^2 + sd_ind^2)))
})

## ---- PENDING (not to be collected): km2004-ex3-moisture ----------------------
## KM 2004 Example 3 (unbalanced, k = 5, n = (5, 3, 2, 3, 1); moisture content)
## prints only xbar-tilde = 7.62, ss_xtilde = 3.80 and ss_e = 7.17, the
## unweighted-means summaries of KM's eqs. (13) and (20), and the limits
## G2 = 11.12 (observable) and 10.9413 (true value, simulated). On unbalanced
## data the package's GPQ (the exact chi-square decomposition of Oliva-Aviles &
## Hauser 2025, eq. 5, with the weighted mean) depends on the individual bottle
## means, which are not printed (the data are in Bhaumik & Kulkarni 1991,
## Table II, and Ostle & Mensing, not in the literature folder), and KM's
## unbalanced pivot (20) replaces the exact decomposition by an approximate
## chi-square on ss_xtilde with the harmonic n-tilde: the two constructions
## differ by design, so even with the data the comparison would not be an
## oracle. Recorded in oracles.csv so the decision is visible.
## test_that("km2004-ex3-moisture: not collectable", {
##   ## would need the five group means and a KM-eq.-(20) engine
## })
