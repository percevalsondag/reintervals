# oracle: francq2019-s52-s53 (fixtures/oracles.csv)
#
# Francq BG, Lin D, Hoyer W (2019). Statistics in Medicine 38(30):5603-5622.
# doi:10.1002/sim.8386. Sections 5.2 (balanced) and 5.3 (unbalanced), end to end
# through the exported verbs, on the Hoffman D, Kringle R (2005), J Biopharm Stat
# 15:283-293, one-way data (6 runs x 3 replicates) as Francq et al. used them:
# hk_assay with run 5 / replicate 3 set to the HK 2005 Table 6 misprint 1.020
# (data-raw/hk_assay.R). Section 5.3 removes the first replicate of runs 1, 2
# and 6 (15 observations).
#
# The paper's exponents are typos: "x 10^7" is x 10^-7 throughout.
#
# Precision: each printed number is asserted at its printed digits (round() for
# fixed decimals, signif() for the variance-scale numbers). Where a printed
# number is not reproduced, the package value is asserted at its own value and
# the mismatch is diagnosed by a reconstruction of the paper's arithmetic; no
# tolerance is loosened.
#
# Section 5.3 mismatches (diagnosed below):
#   - Var(total) printed 8.316e-7; package 8.3173e-7. The print is the sum of
#     the printed, rounded entries: 8.605 + 6.151 - 2 x 3.22 = 8.316.
#   - df_PI printed 11.31448; package 11.31143. The print is 2 x 0.002169^2 /
#     8.316e-7, i.e. computed from the rounded total variance and the rounded
#     Var(total). At 2 dp both are 11.31.
#   - SE printed 0.01441; package (model-based GLS SE) 0.01429. The print is the
#     Kenward-Roger adjusted SE with W = the observed-information covariance of
#     the variance components (0.014414). pbkrtest, the package's
#     "kenward-roger" arm, uses the expected information (0.014387).
#   - CI printed [0.943, 1.022]; package default (Satterthwaite, df 4.18, model SE)
#     [0.943, 1.021]; package KR arm (pbkrtest, df 4.91) [0.945, 1.019]. The print
#     is mean +- t(0.975, 4.18) x 0.014414: the observed-information KR SE on the
#     Satterthwaite df.
#   - TI: the default route for an intercept-only one-way model is anova-mls
#     (Hoffman-Kringle unweighted-means MLS, ti_lmm / .is_oneway_intercept_only,
#     R/dispatch.R), giving [0.832, 1.136]. The printed interval is the Francq EMS
#     MLS (EMS_A = sigma_e^2 + 2.48 sigma_a^2, H_A on 5 df, H_e on 9 df) =
#     method = "ems-mls", which reproduces [0.838, 1.127]. On the balanced
#     Section 5.2 data the two engines coincide.

fr_data <- function(section = c("5.2", "5.3")) {
  section <- match.arg(section)
  d <- hk_assay
  d$conc[d$run == 5 & d$replicate == 3] <- 1.020
  if (section == "5.3") d <- d[!(d$run %in% c(1, 2, 6) & d$replicate == 1), ]
  d
}
fr_fit <- function(d) suppressMessages(lme4::lmer(conc ~ 1 + (1 | run), data = d, REML = TRUE))

## Kenward-Roger adjusted variance of the intercept with a given covariance W of
## the variance components (Kenward MG, Roger JH (1997), Biometrics 53(3):983-997,
## doi:10.2307/2533558; R_ij = 0 for a model linear in the components). Written
## from the formula; uses only the model matrices.
fr_kr_se <- function(fm, W) {
  y <- lme4::getME(fm, "y"); X <- lme4::getME(fm, "X"); N <- length(y)
  zt <- lme4::getME(fm, "Zt")
  A <- list(as.matrix(Matrix::crossprod(zt)), diag(N))
  vc <- as.data.frame(lme4::VarCorr(fm))$vcov
  V <- vc[1] * A[[1]] + vc[2] * A[[2]]
  Vi <- solve(V)
  Phi <- solve(t(X) %*% Vi %*% X)
  P <- lapply(A, function(a) -t(X) %*% Vi %*% a %*% Vi %*% X)
  S <- 0
  for (i in 1:2) for (j in 1:2)
    S <- S + W[i, j] * (t(X) %*% Vi %*% A[[i]] %*% Vi %*% A[[j]] %*% Vi %*% X -
                          P[[i]] %*% Phi %*% P[[j]])
  sqrt(drop(Phi + 2 * Phi %*% S %*% Phi))
}

## the replicate order: dropping replicate 1 (and not 2 or 3) of runs 1, 2, 6
## reproduces the printed mean and components
test_that("francq2019-s52-s53: Section 5.3 removes replicate 1 (not 2 or 3) of runs 1, 2 and 6", {
  skip_if_not_installed("lme4")
  d <- fr_data("5.2")
  hit <- vapply(1:3, function(r) {
    fm <- fr_fit(d[!(d$run %in% c(1, 2, 6) & d$replicate == r), ])
    vc <- as.data.frame(lme4::VarCorr(fm))$vcov
    printed_match(lme4::fixef(fm)[[1]], "0.9822") && printed_match(vc[1], "0.000575") &&
      printed_match(vc[2], "0.001594")
  }, logical(1))
  expect_identical(hit, c(TRUE, FALSE, FALSE))
  expect_identical(nrow(fr_data("5.3")), 15L)
})

test_that("francq2019-s52-s53: Section 5.2 (balanced) at the printed precision", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("pbkrtest")
  fm <- fr_fit(fr_data("5.2"))
  expect_false(lme4::isSingular(fm))
  th <- .theta_cov(fm)
  expect_false(th$pi_df_fallback)
  expect_printed(th$components[["run"]], 0.000681, sig = 3)
  expect_printed(th$components[["Residual"]], 0.001253, sig = 4)
  W <- th$cov_theta
  expect_printed(W[1, 1], 5.123e-7, sig = 4)
  expect_printed(W[2, 2], 2.617e-7, sig = 4)
  expect_printed(W[1, 2], -8.72e-8, sig = 3)
  expect_printed(th$sigmaT2, 0.001934, sig = 4)
  expect_printed(sum(W), 5.995e-7, sig = 4)
  expect_printed(th$df_pi, 12.484, digits = 3)

  ## the Satterthwaite CI and Francq PI arms explicitly (old: the defaults;
  ## 1.0.0 defaults capped-kr / capped)
  ci <- quiet_limitation(ci_lmm(fm, level = 0.95, control = lmm_interval_control(ci_df = "satterthwaite")))
  ck <- quiet_limitation(ci_lmm(fm, level = 0.95, control = lmm_interval_control(ci_df = "kenward-roger")))
  expect_printed(ci$estimate, 0.981, digits = 3)
  expect_printed(sqrt(stats::vcov(fm)[1, 1]), 0.01353, digits = 5)
  expect_printed(sqrt(pbkrtest::vcovAdj(fm)[1, 1]), 0.01353, digits = 5)   # balanced: no KR inflation
  for (x in list(ci, ck)) {
    expect_pin(attr(x, "diagnostics")$df, 5, tight = 1e-6)
    expect_printed(c(x$lower, x$upper), c(0.946, 1.016), digits = 3)
  }
  pi <- quiet_limitation(pi_lmm(fm, level = 0.95, control = lmm_interval_control(pi_df = "francq-satterthwaite")))
  expect_printed(attr(pi, "diagnostics")$df, 12.484, digits = 3)
  expect_printed(c(pi$lower, pi$upper), c(0.881, 1.081), digits = 3)
  ti <- ti_lmm(fm, P = 0.95, level = 0.90)
  te <- quiet_limitation(ti_lmm(fm, P = 0.95, level = 0.90, method = "ems-mls"))
  expect_identical(ti$method, "anova-mls")      # default: Hoffman-Kringle MLS
  expect_identical(te$method, "ems-mls")        # Francq EMS MLS
  for (x in list(ti, te)) expect_printed(c(x$lower, x$upper), c(0.845, 1.117), digits = 3)
})

test_that("francq2019-s52-s53: Section 5.3 (unbalanced) at the printed precision; mismatches diagnosed", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("pbkrtest")
  d <- fr_data("5.3")
  fm <- fr_fit(d)
  expect_false(lme4::isSingular(fm))
  th <- .theta_cov(fm)
  expect_false(th$pi_df_fallback)
  expect_printed(th$components[["run"]], 0.000575, sig = 3)
  expect_printed(th$components[["Residual"]], 0.001594, sig = 4)
  W <- th$cov_theta
  expect_printed(W[1, 1], 8.605e-7, sig = 4)
  expect_printed(W[2, 2], 6.151e-7, sig = 4)
  expect_printed(W[1, 2], -3.22e-7, sig = 3)
  expect_printed(th$sigmaT2, 0.002169, sig = 4)
  ## EMS_A = sigma_e^2 + 2.48 sigma_a^2; H_A on I - 1 = 5, H_e on N - I = 9 df
  expect_equal(.design_of(fm)$n0, 2.48, tolerance = 1e-12)
  expect_identical(c(nlevels(droplevels(d$run)) - 1L, nrow(d) - nlevels(droplevels(d$run))), c(5L, 9L))

  ## Var(total), printed 8.316e-7: package 8.317e-7; the print sums the rounded entries
  expect_printed(sum(W), 8.317e-7, sig = 4)
  expect_equal(8.605e-7 + 6.151e-7 - 2 * 3.22e-7, 8.316e-7, tolerance = 1e-12)
  ## df_PI, printed 11.31448: package 11.31144. The two agree to 2 dp (11.31);
  ## at the printed 5 dp they cannot agree, because the print is the
  ## Satterthwaite formula on the rounded total variance and the rounded
  ## Var(total), reconstructed exactly below. The package's own 5-dp value is a
  ## pin (rule 1: it depends on the REML optimum).
  expect_printed(th$df_pi, "11.31")
  expect_printed(th$df_pi, "11.31144", pin = TRUE)
  expect_printed(2 * signif(th$sigmaT2, 4)^2 /
                       (signif(W[1, 1], 4) + signif(W[2, 2], 4) + 2 * signif(W[1, 2], 3)), 11.31448, digits = 5)

  ## the Satterthwaite CI and Francq PI arms explicitly (old: the defaults;
  ## 1.0.0 defaults capped-kr / capped)
  ci <- quiet_limitation(ci_lmm(fm, level = 0.95, control = lmm_interval_control(ci_df = "satterthwaite")))
  ck <- quiet_limitation(ci_lmm(fm, level = 0.95, control = lmm_interval_control(ci_df = "kenward-roger")))
  expect_printed(ci$estimate, 0.9822, digits = 4)
  ## SE, printed 0.01441: the package's (model-based) SE is 0.01429; pbkrtest's
  ## KR-adjusted SE (expected information) 0.01439; KR with the observed
  ## information (the package's .theta_cov) reproduces the print
  expect_printed(sqrt(stats::vcov(fm)[1, 1]), 0.01429, digits = 5)
  expect_printed(sqrt(pbkrtest::vcovAdj(fm)[1, 1]), 0.01439, digits = 5)
  se_kr_obs <- fr_kr_se(fm, W)
  expect_printed(se_kr_obs, 0.01441, digits = 5)
  ## CI, printed [0.943, 1.022]
  expect_printed(attr(ci, "diagnostics")$df, 4.18, digits = 2)
  expect_printed(c(ci$lower, ci$upper), c(0.943, 1.021), digits = 3)          # Satterthwaite: upper differs
  expect_printed(attr(ck, "diagnostics")$df, 4.91, digits = 2)
  expect_printed(c(ck$lower, ck$upper), c(0.945, 1.019), digits = 3)          # KR arm: both differ
  expect_printed(ci$estimate + c(-1, 1) * stats::qt(0.975, attr(ci, "diagnostics")$df) *
                       se_kr_obs, c(0.943, 1.022), digits = 3)                     # the print, reconstructed

  pi <- quiet_limitation(pi_lmm(fm, level = 0.95, control = lmm_interval_control(pi_df = "francq-satterthwaite")))
  expect_printed(c(pi$lower, pi$upper), c(0.875, 1.089), digits = 3)
  ti <- ti_lmm(fm, P = 0.95, level = 0.90)
  te <- quiet_limitation(ti_lmm(fm, P = 0.95, level = 0.90, method = "ems-mls"))
  expect_identical(ti$method, "anova-mls")      # default route: Hoffman-Kringle, not the print
  expect_printed(c(ti$lower, ti$upper), c(0.832, 1.136), digits = 3)
  expect_identical(te$method, "ems-mls")
  expect_printed(c(te$lower, te$upper), c(0.838, 1.127), digits = 3)
})

oq_pin_check("test-oracle-francq-s52-s53.R")
