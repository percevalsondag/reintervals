# Part 2d: (A) stratum df adjusted for the fixed effects; (B) one-sided intervals.
lc <- lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE)
fit_q <- function(f, d) suppressWarnings(suppressMessages(lme4::lmer(f, data = d, control = lc)))
dg <- function(x) attr(x, "diagnostics")

## ---- (A) stratum df ---------------------------------------------------------
v5b_data <- function() {          # the 0.2.0 validation's V5(b) design, A = 5
  set.seed(5e8 + 1e7 * 2 + 1e5 * 2 + 1e4 * 2 + 1)
  A <- 5; g <- factor(rep(seq_len(A), each = 4)); a <- rnorm(A); z <- runif(A, 0, 10)
  data.frame(g = g, z = z[g], y = 100 + 0.5 * z[g] + a[g] + rnorm(length(g)))
}

test_that("intercept-only designs keep the classical stratum df (oracles unchanged)", {
  skip_if_not_installed("lme4")
  expect_equal(unname(.stratum_df(fit_q(conc ~ 1 + (1 | run), hk_assay))), c(5, 12))
  set.seed(3); A <- 4; B <- 3; n <- 2
  fa <- factor(rep(1:A, each = B * n)); fc <- factor(rep(1:(A * B), each = n))
  d <- data.frame(fa, fc, y = rnorm(A)[fa] + rnorm(A * B)[fc] + rnorm(A * B * n))
  expect_equal(unname(.stratum_df(fit_q(y ~ 1 + (1 | fa) + (1 | fc), d))), c(A - 1, A * (B - 1), A * B * (n - 1)))
})

test_that("V5(b) between-group covariate: top stratum df = A - 2, used by Gm and containment", {
  skip_if_not_installed("lme4")
  fm <- fit_q(y ~ z + (1 | g), v5b_data())
  sd <- .stratum_df(fm)
  expect_equal(sd[["g"]], 3)                                  # A - 2, A = 5
  expect_equal(sd[["Residual"]], 20 - 5)                      # within df untouched
  x <- new_group_mean_lmm(fm, newdata = data.frame(z = 5))
  expect_equal(dg(x)$df, 3)
  expect_identical(dg(x)$df_rule, "top-factor")
  expect_equal(.ddf_containment(fm), 3)
  dc <- .design_components_fit(fm, .design_of(fm), .var_components(fm), "observable")
  expect_equal(unname(dc$ems$df), c(3, 15))                   # the EMS TI uses the same df
})

test_that("one-way with a within-group 2-level factor: residual df = N - A - 1, top df A - 1", {
  skip_if_not_installed("lme4")
  d <- v5b_data(); d$grp <- factor(rep(c("a", "b"), length.out = nrow(d)))
  fm <- fit_q(y ~ grp + (1 | g), d)
  N <- nrow(d); A <- nlevels(d$g)
  expect_equal(unname(.stratum_df(fm)), c(A - 1, N - A - 1))  # 4, 14
  dc <- .design_components_fit(fm, .design_of(fm), .var_components(fm), "observable")
  expect_equal(unname(dc$ems$df), c(A - 1, N - A - 1))
})

test_that("nested with a between-cell covariate: the cell stratum loses the df", {
  skip_if_not_installed("lme4")
  set.seed(3); A <- 4; B <- 3; n <- 2
  fa <- factor(rep(1:A, each = B * n)); fc <- factor(rep(1:(A * B), each = n)); w <- rnorm(A * B)
  d <- data.frame(fa, fc, w = w[fc], y = rnorm(A)[fa] + rnorm(A * B)[fc] + rnorm(A * B * n))
  fm <- fit_q(y ~ w + (1 | fa) + (1 | fc), d)
  expect_equal(unname(.stratum_df(fm)), c(A - 1, A * (B - 1) - 1, A * B * (n - 1)))
  ## a covariate constant within the TOP factor instead costs the top stratum
  d$v <- rnorm(A)[d$fa]
  fv <- fit_q(y ~ v + (1 | fa) + (1 | fc), d)
  expect_equal(unname(.stratum_df(fv)), c(A - 2, A * (B - 1), A * B * (n - 1)))
})

## ---- (B) one-sided intervals ------------------------------------------------
balanced_slope <- function() {
  set.seed(11)
  d <- expand.grid(time = c(0, 3, 6, 9, 12), lot = factor(1:6))
  d$y <- 100 - 0.5 * d$time + rnorm(6, 0, 1.5)[d$lot] + rnorm(nrow(d), 0, 0.7)
  d
}
balanced_nested <- function() {
  set.seed(4); A <- 5; B <- 3; n <- 2
  fa <- factor(rep(1:A, each = B * n)); fc <- factor(rep(1:(A * B), each = n))
  data.frame(fa, fc, y = 10 + rnorm(A, 0, 2)[fa] + rnorm(A * B)[fc] + rnorm(A * B * n))
}

test_that("one-sided 0.95 bound == two-sided 0.90 bound for CI / PI / new-group mean (EMS and anova paths)", {
  skip_if_not_installed("lme4")
  cases <- list(
    hk     = list(fit_q(conc ~ 1 + (1 | run), hk_assay), NULL),                       # NGM anova (HK)
    slope  = list(fit_q(y ~ time + (1 | lot), balanced_slope()), data.frame(time = 6)), # NGM anova (Fa)
    nested = list(fit_q(y ~ 1 + (1 | fa) + (1 | fc), balanced_nested()), NULL))        # NGM ems (Gm)
  for (nm in names(cases)) for (v in c("ci_lmm", "pi_lmm", "new_group_mean_lmm")) {
    fm <- cases[[nm]][[1]]; nd <- cases[[nm]][[2]]
    ## 0.90 is a tested level (step 13c): no level warning
    two <- quiet_limitation(get(v)(fm, newdata = nd, level = 0.90))
    lo <- quiet_limitation(get(v)(fm, newdata = nd, level = 0.95, sides = "lower"))
    up <- quiet_limitation(get(v)(fm, newdata = nd, level = 0.95, sides = "upper"))
    info <- paste(nm, v)
    expect_equal(lo$lower, two$lower, tolerance = 1e-12, info = info)
    expect_equal(up$upper, two$upper, tolerance = 1e-12, info = info)
    expect_identical(c(lo$upper, up$lower), c(Inf, -Inf), info = info)
    expect_identical(c(lo$sides, up$sides), c("lower", "upper"), info = info)
    expect_identical(lo$method, two$method, info = info)
    expect_true(all(lo$lower < lo$estimate & lo$estimate < lo$upper), info = info)
    expect_true(all(up$lower < up$estimate & up$estimate < up$upper), info = info)
  }
})

test_that("one-sided TI routing: random slope -> gpq on every fit, singular included", {
  skip_if_not_installed("lme4")
  skip_on_cran()   # test-dispatch.R checks the routing on CRAN
  fs <- fit_q(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
  nd <- data.frame(Days = c(2, 5))
  ctl <- lmm_interval_control(seed = 1, M = 2000)     # routing test, not an oracle
  for (s in c("lower", "upper")) {
    r <- ti_lmm(fs, nd, P = 0.95, sides = s, control = ctl)
    expect_identical(r$method, c("gpq", "gpq"))
    expect_identical(dg(r)$route_reason, c("auto", "auto"))
    expect_identical(r$sides, c(s, s))
    expect_true(all(r$lower < r$estimate & r$estimate < r$upper))
    g <- ti_lmm(fs, nd, P = 0.95, sides = s, method = "gpq", control = ctl)
    expect_identical(dg(g)$route_reason, c("method", "method"))
    expect_equal(c(g$lower, g$upper), c(r$lower, r$upper))        # same engine, same seed
  }
  ## a singular random-slope fit: one-sided is GPQ too (0.2.0 kept reml-mls here)
  set.seed(11)
  d <- expand.grid(time = c(0, 3, 6, 9, 12), batch = factor(1:6))
  d$y <- 100 - 2 * d$time + rnorm(nrow(d))
  fz <- fit_q(y ~ time + (time | batch), d)
  skip_if_not(lme4::isSingular(fz))
  z <- ti_lmm(fz, data.frame(time = 6), sides = "lower", control = ctl)
  expect_identical(z$method, "gpq")
  expect_true(z$lower < z$estimate && z$upper == Inf)
})

test_that("PI df on singular fits is the stratum containment df (A - 1; min(A, B) - 1)", {
  skip_if_not_installed("lme4")
  set.seed(4); g <- factor(rep(1:5, each = 3))                      # singular one-way, A = 5
  f1 <- fit_q(y ~ 1 + (1 | g), data.frame(g = g, y = 10 + rnorm(15)))
  expect_true(lme4::isSingular(f1))
  th <- .theta_cov(f1)
  expect_true(th$pi_df_fallback)
  expect_equal(th$df_pi, .ddf_containment(f1))
  expect_equal(th$df_pi, 4)
  expect_equal(attr(quiet_limitation(pi_lmm(f1)), "diagnostics")$df, 4)
  set.seed(1); A <- 3; B <- 4                                       # singular unbalanced crossed
  cells <- matrix(c(1, 2, 3, 2, 1, 2, 3, 1, 2, 1, 2, 3), A, B)
  ci <- rep(seq_len(A * B), as.vector(cells))
  dc <- data.frame(a = factor((ci - 1) %% A + 1), b = factor((ci - 1) %/% A + 1), ab = factor(ci))
  dc$y <- 10 + rnorm(nrow(dc))
  f2 <- fit_q(y ~ 1 + (1 | a) + (1 | b) + (1 | ab), dc)
  expect_true(lme4::isSingular(f2))
  th2 <- .theta_cov(f2)
  expect_true(th2$pi_df_fallback)
  expect_equal(th2$df_pi, min(A, B) - 1)
})

# oracle: francq2019-s44-stratum (fixtures/oracles.csv)
test_that("ems_synthesis reproduces Francq et al. (2019) Sec. 4.4 unbalanced crossed coefficients", {
  ## alpha 4 levels x beta 5 levels; the published count vectors are by beta level
  ## (the columns). The transposed layout swaps the A and B rows and does not match.
  cnt <- cbind(c(1, 2, 1, 9), c(2, 9, 8, 1), c(1, 1, 1, 3), c(7, 1, 6, 2), c(1, 3, 1, 1))
  s <- ems_synthesis(cnt, "crossed")
  expect_printed(s$E["A", c("A", "AB")], c(A = 7.84, AB = 1.568), digits = c(2, 3))
  expect_printed(s$E["B", c("B", "AB")], c(B = 6.6206, AB = 1.6552), digits = 4)
  expect_printed(s$E["AB", "AB"], 2.0754, digits = 4)
  expect_equal(unname(s$E[, "Residual"]), rep(1, 4))
  ## k = (0.128, 0.151, 0.265, k_e). The paper prints k_e = 0.464, but the k sum to
  ## 1 by construction (E'k = 1), so k_e = 1 - 0.128 - 0.151 - 0.265 = 0.456:
  ## the printed 0.464 is inconsistent with the other three.
  expect_printed(unname(s$k), c(0.128, 0.151, 0.265, 0.456), digits = 3)
  expect_equal(sum(s$k), 1)
})

test_that("one-sided TI on the ems-mls route (provisional): Hoffman's limit on the Francq bound", {
  skip_if_not_installed("lme4")
  fm <- fit_q(y ~ 1 + (1 | fa) + (1 | fc), balanced_nested())           # EMS (Francq)
  lo <- ti_lmm(fm, P = 0.95, level = 0.90, sides = "lower")
  expect_identical(lo$method, "ems-mls")
  e <- .design_components_fit(fm, .design_of(fm), .var_components(fm), "observable")$ems
  h <- e$df / qchisq(0.10, e$df) - 1
  U <- sum(e$k * e$ms) + sqrt(sum(h^2 * e$k^2 * e$ms^2))
  VF <- unname(.fixed(fm, NULL)$var_fix)
  expect_equal(lo$estimate - lo$lower, qnorm(0.95) * sqrt(U) + qnorm(0.90) * sqrt(VF), tolerance = 1e-12)
  ## (the reml-mls one-sided check that stood here was removed with the method, 1.0.0)
  fb <- fit_q(Y ~ Month + (1 | Lot), mbl_appendix_a)                     # Montes (anova-mls)
  up <- ti_lmm(fb, data.frame(Month = 12), P = 0.99, sides = "upper")
  expect_identical(up$method, "anova-mls")
  expect_true(up$lower == -Inf && up$estimate < up$upper)
})
