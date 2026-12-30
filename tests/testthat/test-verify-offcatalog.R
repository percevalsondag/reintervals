# Verification of ci_lmm() and pi_lmm() on the three off-catalog random-
# intercept designs (crossed without interaction, three grouping factors other
# than crossed with interaction, four or more grouping factors), plus the
# crossed-with-interaction control, at the defaults:
#   CI (ci_df = "capped-kr"): pbkrtest's Kenward-Roger standard error
#     (vcovAdj) and df (get_Lb_ddf), with df = min(df_KR, df_C), df_C from the
#     independent rank computation;
#   PI (pi_df = "capped"): the Francq et al. (2019) variance V_F + sum(VarCorr)
#     with df = min(df_F, df_C), df_F = 2 sigma2_T^2 / (1'A1) from the analytic
#     REML information (ind_francq_pi).
# Also the Satterthwaite CI arm against lmerTest at tight convergence.
#
# Tolerances: the capped limits use an integer df here (the cap binds on all
# four designs) and pbkrtest's own matrices: 1e-10. df_KR is pbkrtest's own
# number: 1e-10. df_F, numerical vs analytic Hessian: 1e-6. Satterthwaite vs
# lmerTest at tight convergence (see test-verify-df-rules.R): 1e-5.

ver_designs <- function(control = lme4::lmerControl()) {
  set.seed(20261130)
  d1 <- expand.grid(r = 1:2, b = factor(1:5), a = factor(1:4))
  d1$y <- 10 + stats::rnorm(4, 0, 2)[d1$a] + stats::rnorm(5, 0, 1.5)[d1$b] + stats::rnorm(nrow(d1))
  d2 <- expand.grid(r = 1:2, c = 1:2, b = 1:3, a = 1:4)
  d2$a <- factor(d2$a); d2$ab <- interaction(d2$a, d2$b); d2$abc <- interaction(d2$ab, d2$c)
  d2$y <- 10 + stats::rnorm(4, 0, 2)[d2$a] + stats::rnorm(12, 0, 1.5)[d2$ab] +
    stats::rnorm(24, 0, 1)[d2$abc] + stats::rnorm(nrow(d2))
  d3 <- expand.grid(r = 1:2, e = factor(1:3), c = factor(1:3), b = factor(1:3), a = factor(1:3))
  d3$y <- 10 + stats::rnorm(3, 0, 2)[d3$a] + stats::rnorm(3, 0, 2)[d3$b] +
    stats::rnorm(3, 0, 2)[d3$c] + stats::rnorm(3, 0, 2)[d3$e] + stats::rnorm(nrow(d3))
  d4 <- expand.grid(r = 1:2, b = factor(1:5), a = factor(1:4))
  d4$ab <- interaction(d4$a, d4$b)
  d4$y <- 10 + stats::rnorm(4, 0, 2)[d4$a] + stats::rnorm(5, 0, 1.5)[d4$b] +
    stats::rnorm(20, 0, 1)[d4$ab] + stats::rnorm(nrow(d4))
  list(crossed_noint = list(y ~ 1 + (1 | a) + (1 | b), d1, 3),
       nested3 = list(y ~ 1 + (1 | a) + (1 | ab) + (1 | abc), d2, 3),
       four = list(y ~ 1 + (1 | a) + (1 | b) + (1 | c) + (1 | e), d3, 2),
       crossed_int = list(y ~ 1 + (1 | a) + (1 | b) + (1 | ab), d4, 3))
}

test_that("off-catalog designs: the default CI equals pbkrtest's KR interval capped at the independent containment df", {
  nd <- data.frame(x = 1); L <- matrix(1, 1)
  for (k in names(ver_designs())) {
    if (k != names(ver_designs())[1]) skip_on_cran()   # CRAN runs the first design
    cs <- ver_designs()[[k]]
    m <- ind_fit(cs[[1]], cs[[2]])
    expect_false(lme4::isSingular(m))
    dfC <- ind_containment_df(m)
    expect_identical(dfC, cs[[3]], info = k)
    ci <- ind_quiet(ci_lmm(m, newdata = nd))
    df_KR <- pbkrtest::get_Lb_ddf(m, L)
    se <- sqrt(as.numeric(L %*% as.matrix(pbkrtest::vcovAdj(m)) %*% t(L)))
    df <- min(df_KR, dfC)
    expect_equal(ind_dg(ci)$df_KR, df_KR, tolerance = 1e-10, info = k)
    expect_identical(ind_dg(ci)$df_C, dfC, info = k)
    expect_equal(ind_dg(ci)$df, df, tolerance = 1e-10, info = k)
    est <- lme4::fixef(m)[[1]]
    expect_equal(c(ci$lower, ci$upper), est + c(-1, 1) * stats::qt(0.975, df) * se,
                 tolerance = 1e-10, info = k)
  }
})

test_that("off-catalog designs: the default PI equals the independent Francq interval capped at the containment df", {
  nd <- data.frame(x = 1)
  for (k in names(ver_designs())) {
    if (k != names(ver_designs())[1]) skip_on_cran()   # CRAN runs the first design
    cs <- ver_designs()[[k]]
    m <- ind_fit(cs[[1]], cs[[2]])
    pi <- ind_quiet(pi_lmm(m, newdata = nd))
    fp <- ind_francq_pi(m, 1)
    dfC <- ind_containment_df(m)
    expect_equal(ind_dg(pi)$df_F, fp$df_F, tolerance = 1e-6, info = k)
    df <- min(fp$df_F, dfC)
    expect_equal(ind_dg(pi)$df, df, tolerance = 1e-6, info = k)
    est <- lme4::fixef(m)[[1]]
    expect_equal(c(pi$lower, pi$upper),
                 est + c(-1, 1) * stats::qt(0.975, df) * sqrt(fp$VF + fp$s2T),
                 tolerance = 1e-8, info = k)
  }
})

test_that("off-catalog designs: the Satterthwaite CI arm equals lmerTest at tight convergence", {
  skip_if_not_installed("lmerTest")
  nd <- data.frame(x = 1); L <- matrix(1, 1)
  ctl <- lmm_interval_control(ci_df = "satterthwaite")
  for (k in names(ver_designs())) {
    if (k != names(ver_designs())[1]) skip_on_cran()   # CRAN runs the first design
    cs <- ver_designs()[[k]]
    m <- ind_fit(cs[[1]], cs[[2]], control = ind_tight)
    mt <- suppressMessages(lmerTest::lmer(cs[[1]], data = cs[[2]], control = ind_tight))
    ci <- ind_quiet(ci_lmm(m, newdata = nd, control = ctl))
    lt <- lmerTest::contest(mt, L, ddf = "Satterthwaite", joint = FALSE)
    expect_equal(ind_dg(ci)$df, lt$df, tolerance = 1e-5, info = k)
    expect_equal(c(ci$lower, ci$upper),
                 lt$Estimate + c(-1, 1) * stats::qt(0.975, lt$df) * lt[["Std. Error"]],
                 tolerance = 1e-7, info = k)
  }
})
