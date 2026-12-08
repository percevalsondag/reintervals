# Verification of the forced tolerance-interval engines on the designs where
# the auto route uses the other engine, two-sided and one-sided, against the
# independent implementations ind_ems_ti() (Francq, Lin & Hoyer 2019, Eq. 26,
# with the package's documented one-sided extension of Hoffman 2010) and
# ind_montes_ti() (Montes, Burdick & Leblond 2019, Appendix A; Hoffman 2010
# one-sided) of helper-independent.R. Both implementations are first anchored
# on the published values (Francq Sections 5.2-5.3; Montes Appendix A), so the
# reference itself is checked against an oracle.
#
# Tolerance 1e-10 relative: closed forms on the same lme4 estimates and raw
# data, differing only in the order of floating-point operations.

SIDES_V <- c("two.sided", "lower", "upper")
hk_printed_v <- function() {           # HK 2005 Table 6 as printed in Francq Sec. 5.2
  d <- hk_assay; d$conc[d$run == 5 & d$replicate == 3] <- 1.020; d
}

test_that("the independent implementations reproduce the published oracles", {
  d <- mbl_appendix_a                  # Montes et al. (2019) Appendix A: (57.25, 75.41)
  r <- ind_montes_ti(d$Y, d$Month, d$Lot, 12, 0.99, 0.95)
  expect_printed(unname(r[c("lower", "upper")]), c(57.25, 75.41), digits = 2)
  expect_printed(unname(r[c("nE", "U")]), c(6.73, 10.82), digits = 2)
  hp <- hk_printed_v()                 # Francq Sec. 5.2: (0.845, 1.117); Sec. 5.3: (0.838, 1.127)
  expect_printed(unname(ind_ems_ti(ind_fit(conc ~ 1 + (1 | run), hp), 1, 0.95, 0.90)), c(0.845, 1.117), digits = 3)
  hp3 <- hp[!(hp$run %in% c(1, 2, 6) & hp$replicate == 1), ]
  expect_printed(unname(ind_ems_ti(ind_fit(conc ~ 1 + (1 | run), hp3), 1, 0.95, 0.90)), c(0.838, 1.127), digits = 3)
})

test_that("method = 'ems-mls' forced on intercept-only one-way fits (auto: anova-mls) equals the independent Francq implementation, all sides", {
  hp <- hk_printed_v()
  for (d in list(balanced = hk_assay, unbalanced = hp[!(hp$run %in% c(1, 2, 6) & hp$replicate == 1), ])) {
    m <- ind_fit(conc ~ 1 + (1 | run), d)
    expect_identical(ind_quiet(ti_lmm(m))$method, "anova-mls")        # the auto route
    for (s in SIDES_V) for (P in c(0.9, 0.99)) {
      x <- ind_quiet(ti_lmm(m, P = P, level = 0.95, sides = s, method = "ems-mls"))
      expect_identical(x$method, "ems-mls")
      expect_equal(c(x$lower, x$upper), unname(ind_ems_ti(m, 1, P, 0.95, s)),
                   tolerance = 1e-10, info = paste(nrow(d), s, P))
    }
  }
})

test_that("method = 'ems-mls' forced on a single-observation fixed-slope fit (auto: anova-mls) equals the independent Francq implementation, all sides", {
  m <- ind_fit(Y ~ Month + (1 | Lot), mbl_appendix_a)
  expect_identical(ind_quiet(ti_lmm(m, newdata = data.frame(Month = 6)))$method, "anova-mls")
  for (s in SIDES_V) for (t0 in c(6, 24)) {
    x <- ind_quiet(ti_lmm(m, newdata = data.frame(Month = t0), P = 0.99, level = 0.95,
                          sides = s, method = "ems-mls"))
    expect_identical(x$method, "ems-mls")
    expect_equal(c(x$lower, x$upper), unname(ind_ems_ti(m, c(1, t0), 0.99, 0.95, s)),
                 tolerance = 1e-10, info = paste(s, t0))
  }
})

test_that("method = 'anova-mls' forced on a clean balanced fixed-slope fit (auto: ems-mls) equals the independent Montes implementation, all sides", {
  set.seed(5); K <- 6
  d <- expand.grid(time = c(0, 3, 6, 9, 12), lot = factor(seq_len(K)))
  d$y <- 100 - 0.4 * d$time + stats::rnorm(K, 0, 1.5)[d$lot] + stats::rnorm(nrow(d), 0, 0.8)
  m <- ind_fit(y ~ time + (1 | lot), d)
  for (s in SIDES_V) for (t0 in c(6, 24)) {
    nd <- data.frame(time = t0)
    expect_identical(ind_quiet(ti_lmm(m, newdata = nd, sides = s))$method, "ems-mls")
    for (P in c(0.95, 0.99)) {
      x <- ind_quiet(ti_lmm(m, newdata = nd, P = P, level = 0.95, sides = s,
                            method = "anova-mls"))
      expect_identical(x$method, "anova-mls")
      expect_equal(c(x$lower, x$upper),
                   unname(ind_montes_ti(d$y, d$time, d$lot, t0, P, 0.95, s)[1:2]),
                   tolerance = 1e-10, info = paste(s, t0, P))
    }
  }
})
