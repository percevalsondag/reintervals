# Verification of the containment df arms (ci_df / pi_df = "containment") and
# of slope_ci_df = "hessian-satterthwaite": analytic values, lmerTest, and the
# independent implementations of helper-independent.R (no reintervals code on
# the reference side).

## balanced one-way (A = 6, n = 3) and balanced two-fold nested (A = 5, B = 3, n = 2)
ver_oneway <- function() {
  set.seed(11); d <- data.frame(g = factor(rep(1:6, each = 3)))
  d$y <- 10 + stats::rnorm(6, 0, 2)[d$g] + stats::rnorm(18); d
}
ver_nested <- function() {
  set.seed(12); A <- 5; B <- 3; n <- 2
  d <- data.frame(a = factor(rep(1:A, each = B * n)), b = factor(rep(1:(A * B), each = n)))
  d$y <- 10 + stats::rnorm(A, 0, 2)[d$a] + stats::rnorm(A * B, 0, 1)[d$b] + stats::rnorm(A * B * n)
  d
}

## Analytic values on balanced data (Krishnamoorthy & Peng 2015, J Stat Comput
## Simul 85:1651-1666, Section 3, eqs. 7-9, one-way, exact when the data are
## balanced, and Section 4, eqs. 19-22, two-fold nested; Krishnamoorthy & Mathew
## 2004, Technometrics 46:44-52, eq. 4): with A top-level groups and N observations,
## the grand mean ybar.. has variance E[MS_A] / N, and (A - 1) MS_A / E[MS_A] ~
## chi2(A - 1) independently of ybar.., so (ybar.. - mu) / sqrt(MS_A / N) ~
## t(A - 1) exactly: the containment df is A - 1 and, when the REML estimates
## are interior (they then equal the ANOVA estimates: Harville 1977, JASA
## 72:320-338, p. 325), the REML standard error
## of the mean is sqrt(MS_A / N). The prediction variance adds the variance
## components: V_F + sum(VarCorr).
test_that("containment df (CI and PI): analytic A - 1 and SE sqrt(MS_A / N) on balanced one-way and nested fits; SE equals lmerTest", {
  skip_if_not_installed("lmerTest")
  ctl_cont <- lmm_interval_control(ci_df = "containment", pi_df = "containment")
  cases <- list(oneway = list(y ~ 1 + (1 | g), ver_oneway(), "g"),
                nested = list(y ~ 1 + (1 | a/b), ver_nested(), "a"))
  for (k in names(cases)) {
    cs <- cases[[k]]; d <- cs[[2]]
    m <- ind_fit(cs[[1]], d, control = ind_tight)
    expect_false(lme4::isSingular(m))
    top <- d[[cs[[3]]]]; A <- nlevels(top); N <- nrow(d)
    MSA <- (N / A) * sum((tapply(d$y, top, mean) - mean(d$y))^2) / (A - 1)
    ci <- ind_quiet(ci_lmm(m, control = ctl_cont))
    pi <- ind_quiet(pi_lmm(m, control = ctl_cont))
    expect_identical(ind_dg(ci)$df, A - 1, info = k)
    expect_identical(ind_dg(pi)$df, A - 1, info = k)
    se <- (ci$upper - ci$lower) / 2 / stats::qt(0.975, A - 1)
    ## REML at its optimum vs the ANOVA closed form: optimizer tolerance only
    expect_pin(se, sqrt(MSA / N), tight = 1e-6, info = k)
    ## lmerTest's standard error of the same contrast (lme4's vcov through
    ## lmerTest's own contest()): the same matrix, numerical identity
    mt <- suppressMessages(lmerTest::lmer(cs[[1]], data = d, control = ind_tight))
    lt <- lmerTest::contest(mt, matrix(1, 1), joint = FALSE)
    expect_equal(se, lt[["Std. Error"]], tolerance = 1e-10, info = k)
    ## the grand mean and the analytic limits
    expect_pin(ci$estimate, mean(d$y), tight = 1e-8, info = k)
    hw_pi <- stats::qt(0.975, A - 1) *
      sqrt(MSA / N + sum(as.data.frame(lme4::VarCorr(m))$vcov))
    expect_equal(c(pi$lower, pi$upper), mean(d$y) + c(-1, 1) * hw_pi, tolerance = 1e-6, info = k)
  }
})

## Unbalanced designs: the df against the independent rank computation
## (ind_containment_df: SVD ranks of [X Z_1 .. Z_k], factor indicators built
## with model.matrix()), the limits against lme4's vcov() and VarCorr().
test_that("containment df on unbalanced designs equals the independent rank computation; limits from lme4 vcov / VarCorr", {
  ctl_cont <- lmm_interval_control(ci_df = "containment", pi_df = "containment")
  set.seed(13)
  u1 <- data.frame(g = factor(rep(1:7, c(2, 3, 5, 1, 4, 2, 3))))
  u1$z <- c(0, 1, 1, 0, 1, 0, 0)[u1$g]                  # between-group covariate
  u1$x <- stats::rnorm(nrow(u1))                        # within-group covariate
  u1$y <- 10 + stats::rnorm(7, 0, 2)[u1$g] + stats::rnorm(nrow(u1))
  ne2 <- ver_nested()[-c(1, 2, 9, 20), ]
  set.seed(14)
  cr <- expand.grid(r = 1:2, a = factor(1:3), b = factor(1:5)); cr$ab <- interaction(cr$a, cr$b)
  cr$y <- 10 + stats::rnorm(3, 0, 2)[cr$a] + stats::rnorm(5, 0, 2)[cr$b] +
    stats::rnorm(15)[cr$ab] + stats::rnorm(nrow(cr))
  cr <- cr[-c(1, 7, 8), ]
  cases <- list(list(y ~ 1 + (1 | g), u1, 6), list(y ~ z + (1 | g), u1, 5),
                list(y ~ x + (1 | g), u1, 6), list(y ~ z + x + (1 | g), u1, 5),
                list(y ~ 1 + (1 | a/b), ne2, 4),
                list(y ~ 1 + (1 | a) + (1 | b) + (1 | ab), cr, 2))
  for (cs in cases) {
    m <- ind_fit(cs[[1]], cs[[2]])
    info <- deparse(cs[[1]])
    dfc <- ind_containment_df(m)
    expect_identical(dfc, cs[[3]], info = info)         # the textbook value of each design
    ci <- ind_quiet(ci_lmm(m, control = ctl_cont))
    pi <- ind_quiet(pi_lmm(m, control = ctl_cont))
    expect_identical(ind_dg(ci)$df, dfc, info = info)
    expect_identical(ind_dg(pi)$df, dfc, info = info)
    x0 <- as.numeric(lme4::getME(m, "X")[1, ])
    est <- sum(x0 * lme4::fixef(m))
    VF <- as.numeric(t(x0) %*% as.matrix(stats::vcov(m)) %*% x0)
    q <- stats::qt(0.975, dfc)
    expect_equal(c(ci$lower, ci$upper), est + c(-1, 1) * q * sqrt(VF), tolerance = 1e-12, info = info)
    s2T <- sum(as.data.frame(lme4::VarCorr(m))$vcov)
    expect_equal(c(pi$lower, pi$upper), est + c(-1, 1) * q * sqrt(VF + s2T),
                 tolerance = 1e-12, info = info)
  }
})

## ci_df = "capped-kr" (the default): pbkrtest's Kenward-Roger standard error
## (vcovAdj) with df = min(df_KR, df_C), df_KR from pbkrtest::get_Lb_ddf() and
## df_C from the independent rank computation, on the catalog designs (one-way,
## nested, crossed, fixed slope, a between-group covariate; balanced and not).
## Tolerance 1e-10: pbkrtest's own matrices and an integer or pbkrtest df.
test_that("ci_df = 'capped-kr' (default) equals pbkrtest's KR interval with df = min(df_KR, independent containment df)", {
  set.seed(13)
  u1 <- data.frame(g = factor(rep(1:7, c(2, 3, 5, 1, 4, 2, 3))))
  u1$z <- c(0, 1, 1, 0, 1, 0, 0)[u1$g]
  u1$y <- 10 + stats::rnorm(7, 0, 2)[u1$g] + stats::rnorm(nrow(u1))
  set.seed(14)
  cr <- expand.grid(r = 1:2, a = factor(1:3), b = factor(1:5)); cr$ab <- interaction(cr$a, cr$b)
  cr$y <- 10 + stats::rnorm(3, 0, 2)[cr$a] + stats::rnorm(5, 0, 2)[cr$b] +
    stats::rnorm(15)[cr$ab] + stats::rnorm(nrow(cr))
  cases <- list(list(y ~ 1 + (1 | g), ver_oneway(), NULL),
                list(y ~ z + (1 | g), u1, data.frame(z = c(0, 1))),
                list(y ~ 1 + (1 | a/b), ver_nested(), NULL),
                list(y ~ 1 + (1 | a/b), ver_nested()[-c(1, 2, 9, 20), ], NULL),
                list(y ~ 1 + (1 | a) + (1 | b) + (1 | ab), cr, NULL),
                list(Reaction ~ Days + (1 | Subject), lme4::sleepstudy, data.frame(Days = c(0, 9))))
  n_bind <- 0
  for (cs in cases) {
    m <- ind_fit(cs[[1]], cs[[2]])
    info <- deparse(cs[[1]])
    nd <- cs[[3]]
    L <- if (is.null(nd)) matrix(1, 1) else
      stats::model.matrix(stats::delete.response(stats::terms(m, fixed.only = TRUE)), nd)
    ci <- ind_quiet(ci_lmm(m, newdata = nd))
    Vadj <- as.matrix(pbkrtest::vcovAdj(m)); dfC <- ind_containment_df(m)
    for (i in seq_len(nrow(L))) {
      l <- L[i, , drop = FALSE]
      df_KR <- pbkrtest::get_Lb_ddf(m, l)
      df <- min(df_KR, dfC); n_bind <- n_bind + (dfC < df_KR)
      est <- sum(l * lme4::fixef(m)); se <- sqrt(as.numeric(l %*% Vadj %*% t(l)))
      expect_equal(ind_dg(ci)$df[i], df, tolerance = 1e-10, info = info)
      expect_equal(c(ci$lower[i], ci$upper[i]), est + c(-1, 1) * stats::qt(0.975, df) * se,
                   tolerance = 1e-10, info = info)
    }
  }
  expect_gt(n_bind, 0)                                  # both branches occur
  expect_lt(n_bind, 9)
})

## slope_ci_df = "hessian-satterthwaite": lmerTest's Satterthwaite df on the
## same contrast (1, t0), and the analytic-information df (ind_reml_info). The
## Satterthwaite df is invariant to the parametrization of the variance
## parameters only at a stationary point of the REML criterion, and lmerTest
## differentiates in lme4's (theta, sigma) while the package uses the
## variances: at lme4's default convergence the two differ by up to 1e-4
## relative (an unbalanced fit, 9e-5), at tight convergence (ind_tight) by
## 2e-7. The fits below use ind_tight; tolerance 1e-5 relative (numerical
## Hessians in two parametrizations). Against the analytic information at the
## same estimates the only difference is the package's numerical Hessian
## (Richardson extrapolation): tolerance 1e-6.
test_that("slope_ci_df = 'hessian-satterthwaite': df and limits match lmerTest and the analytic-information df (balanced, unbalanced, independent slopes)", {
  skip_if_not_installed("lmerTest")
  skip_on_cran()   # test-oracle-chow-shao.R checks the option on CRAN
  set.seed(3); ss_unbal <- lme4::sleepstudy[-sample(nrow(lme4::sleepstudy), 40), ]
  cases <- list(corr = list(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy),
                unbal = list(Reaction ~ Days + (1 + Days | Subject), ss_unbal),
                indep = list(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject),
                             lme4::sleepstudy))
  t0s <- c(0, 4.5, 9, 15)
  ctl <- lmm_interval_control(slope_ci_df = "hessian-satterthwaite")
  for (k in names(cases)) {
    f <- cases[[k]][[1]]; d <- cases[[k]][[2]]
    m <- ind_fit(f, d, control = ind_tight)
    expect_false(lme4::isSingular(m))
    mt <- suppressMessages(lmerTest::lmer(f, data = d, control = ind_tight))
    x <- ind_quiet(ci_lmm(m, newdata = data.frame(Days = t0s), control = ctl))
    expect_identical(ind_dg(x)$df_rule, rep("satterthwaite", length(t0s)), info = k)
    for (i in seq_along(t0s)) {
      L <- matrix(c(1, t0s[i]), 1)
      lt <- lmerTest::contest(mt, L, ddf = "Satterthwaite", joint = FALSE)
      info <- paste(k, t0s[i])
      expect_equal(ind_dg(x)$df[i], lt$df, tolerance = 1e-5, info = info)
      ref <- ind_slope_pi(m, t0s[i], "Days", "Subject")
      expect_equal(ind_dg(x)$df[i], ref$nuF, tolerance = 1e-6, info = info)
      ## limits: lmerTest's estimate and standard error with lmerTest's df
      lim <- lt$Estimate + c(-1, 1) * stats::qt(0.975, lt$df) * lt[["Std. Error"]]
      expect_equal(c(x$lower[i], x$upper[i]), lim, tolerance = 1e-7, info = info)
    }
  }
})

oq_pin_check("test-verify-df-rules.R")
