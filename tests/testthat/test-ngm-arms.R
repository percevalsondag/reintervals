# B2: the step-13 new-group-mean (NGM) arms as lmm_interval_control() options
# (prereg H4 ngm_method on random-intercept models, H3 slope_ngm_method on
# random-slope models). Not oracles, except the lot-line reference pins in (e);
# (f) and B2b hold regression pins on the simulated designs. The default pins in (a) were computed
# on the B1 commit 14d3e4d (plus the B2 item-0 KR change, which does not touch
# the NGM) BEFORE any B2 edit, so they prove that no default output changed.
# GPQ tests use small M: Monte-Carlo checks, not oracles.

ngm_arm_fits <- function() {
  lc <- lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE)
  fit <- function(f, d) suppressWarnings(suppressMessages(lme4::lmer(f, data = d, control = lc)))
  set.seed(20261108)
  ow <- data.frame(g = factor(rep(1:6, each = 4)))
  ow$y <- 10 + rnorm(6, sd = 2)[ow$g] + rnorm(24)
  ou <- data.frame(g = factor(rep(1:7, times = c(2, 5, 3, 4, 1, 6, 3))))
  ou$y <- 20 + rnorm(7, sd = 1.5)[ou$g] + rnorm(nrow(ou))
  ne <- expand.grid(r = 1:2, b = 1:3, a = factor(1:5))
  ne$b <- factor(paste(ne$a, ne$b))
  ne$y <- 5 + rnorm(5, sd = 1.5)[ne$a] + rnorm(15)[ne$b] + rnorm(nrow(ne))
  cr <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:6))
  cr$y <- 3 + rnorm(4)[cr$a] + rnorm(6, sd = 1.2)[cr$b] + rnorm(24, sd = 0.5)[interaction(cr$a, cr$b)] + rnorm(nrow(cr))
  oc <- data.frame(g = factor(rep(1:8, each = 3)), x = rep(c(-1, 0, 1), 8))
  oc$y <- 4 + 0.7 * oc$x + rnorm(8, sd = 1.3)[oc$g] + rnorm(24, sd = 0.8)
  ss <- lme4::sleepstudy
  d3 <- data.frame(Days = c(0, 5, 12))
  list(
    oneway_bal   = list(fit = fit(y ~ 1 + (1 | g), ow), nd = NULL),
    oneway_unbal = list(fit = fit(y ~ 1 + (1 | g), ou), nd = NULL),
    nested       = list(fit = fit(y ~ 1 + (1 | a/b), ne), nd = NULL),
    crossed      = list(fit = fit(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), cr), nd = NULL),
    fixed_slope  = list(fit = fit(Reaction ~ Days + (1 | Subject), ss), nd = d3),
    oneway_cov   = list(fit = fit(y ~ x + (1 | g), oc), nd = data.frame(x = c(-1, 0.5))),
    rs_un        = list(fit = fit(Reaction ~ Days + (1 + Days | Subject), ss), nd = d3),
    rs_ind       = list(fit = fit(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), ss), nd = d3))
}

## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
## under change control: data-raw/validation/out/pin_regeneration.csv
ngm_default_pins <- 
list(oneway_bal.two.sided = list(estimate = 9.2427550562483418, 
    lower = 3.6186058835710924, upper = 14.866904228925591, df = 5, 
    method = "anova-mls", df_rule = "anova-single"), oneway_bal.lower = list(
    estimate = 9.2427550562483418, lower = 4.834051748430781, 
    upper = Inf, df = 5, method = "anova-mls", df_rule = "anova-single"), 
    oneway_bal.upper = list(estimate = 9.2427550562483418, lower = -Inf, 
        upper = 13.651458364065903, df = 5, method = "anova-mls", 
        df_rule = "anova-single"), oneway_unbal.two.sided = list(
        estimate = 19.504128856611779, lower = 16.12022477522828, 
        upper = 22.888032937995277, df = 6, method = "anova-mls", 
        df_rule = "anova-single"), oneway_unbal.lower = list(
        estimate = 19.504128856611779, lower = 16.816849509371373, 
        upper = Inf, df = 6, method = "anova-mls", df_rule = "anova-single"), 
    oneway_unbal.upper = list(estimate = 19.504128856611779, 
        lower = -Inf, upper = 22.191408203852184, df = 6, method = "anova-mls", 
        df_rule = "anova-single"), nested.two.sided = list(estimate = 4.4094252906530693, 
        lower = -1.24930999189791, upper =  10.068160573204, 
        df = 4, method = "ems-mls", df_rule = "top-factor"), 
    nested.lower = list(estimate = 4.4094252906530693, lower = 0.0644603553855472, 
        upper = Inf, df = 4, method = "ems-mls", df_rule = "top-factor"), 
    nested.upper = list(estimate = 4.4094252906530693, lower = -Inf, 
        upper = 8.75439022592053, df = 4, method = "ems-mls", 
        df_rule = "top-factor"), crossed.two.sided = list(estimate = 2.9478954746320909, 
        lower = -0.711681380462792, upper = 6.60747232972709, 
        df = 10.9404552686109, method = "ems-mls", df_rule = "satterthwaite-vf"), 
    crossed.lower = list(estimate = 2.9478954746320909, lower = -0.0376254563623424, 
        upper = Inf, df = 10.9404552686109, method = "ems-mls", 
        df_rule = "satterthwaite-vf"), crossed.upper = list(estimate = 2.9478954746320909, 
        lower = -Inf, upper = 5.93341640562664, df = 10.9404552686109, 
        method = "ems-mls", df_rule = "satterthwaite-vf"), fixed_slope.two.sided = list(
        estimate = c(251.40510484848488, 303.74153464646469, 
        377.0125363636364), lower = c(167.93376370382401, 220.51103655203306, 
        293.10618249633643), upper = c(334.87644599314575, 386.97203274089634, 
        460.91889023093637), df = c(17.287236039257884, 17.003533017312794, 
        17.803156426577548), method = "anova-mls", df_rule = c("anova-satterthwaite", 
        "anova-satterthwaite", "anova-satterthwaite")), fixed_slope.lower = list(
        estimate = c(251.40510484848488, 303.74153464646469, 
        377.0125363636364), lower = c(182.55915584594965, 235.11520696927161, 
        307.77113704326501), upper = c(Inf, Inf, Inf), df = c(17.287236039257884, 
        17.003533017312794, 17.803156426577548), method = "anova-mls", 
        df_rule = c("anova-satterthwaite", "anova-satterthwaite", 
        "anova-satterthwaite")), fixed_slope.upper = list(estimate = c(251.40510484848488, 
    303.74153464646469, 377.0125363636364), lower = c(-Inf, -Inf, 
    -Inf), upper = c(320.25105385102012, 372.36786232365773, 
    446.25393568400779), df = c(17.287236039257884, 17.003533017312794, 
    17.803156426577548), method = "anova-mls", df_rule = c("anova-satterthwaite", 
    "anova-satterthwaite", "anova-satterthwaite")), oneway_cov.two.sided = list(
        estimate = c(3.4123256486403002, 4.8559687518979837), 
        lower = c(-0.88368358481097209, 0.56435428602630644), 
        upper = c(7.708334882091572, 9.147583217769661), df = c(7.1864148984516181, 
        7.0464840597856444), method = "anova-mls", df_rule = c("anova-satterthwaite", 
        "anova-satterthwaite")), oneway_cov.lower = list(estimate = c(3.4123256486403002, 
    4.8559687518979837), lower = c(-0.034368778857155835, 1.4162667111042642
    ), upper = c(Inf, Inf), df = c(7.1864148984516181, 7.0464840597856444
    ), method = "anova-mls", df_rule = c("anova-satterthwaite", 
    "anova-satterthwaite")), oneway_cov.upper = list(estimate = c(3.4123256486403002, 
    4.8559687518979837), lower = c(-Inf, -Inf), upper = c(6.8590200761377567, 
    8.2956707926917037), df = c(7.1864148984516181, 7.0464840597856444
    ), method = "anova-mls", df_rule = c("anova-satterthwaite", 
    "anova-satterthwaite")), rs_un.two.sided = list(estimate = c(251.40510484848207, 
    303.74153464646298, 377.01253636363629), lower = c(193.333292672556, 
    216.771862787381, 207.888303418755), upper = c(309.476917024411, 
    390.711206505543, 546.136769308507), df = c(   8.98500464938, 
     15.636821865968, 14.3796681810304), method = "reml", 
        df_rule = c("satterthwaite", "satterthwaite", "satterthwaite"
        )), rs_un.lower = list(estimate = c(251.40510484848207, 
    303.74153464646298, 377.01253636363629), lower = c(204.350313087835, 
    232.149406398224,   238.0420267779), upper = c(Inf, Inf, 
    Inf), df = c(   8.98500464938,  15.636821865968, 14.3796681810304
    ), method = "reml", df_rule = c("satterthwaite", "satterthwaite", 
    "satterthwaite")), rs_un.upper = list(estimate = c(251.40510484848207, 
    303.74153464646298, 377.01253636363629), lower = c(-Inf, 
    -Inf, -Inf), upper = c(298.459896609132, 375.333662894699, 
    515.983045949362), df = c(   8.98500464938,  15.636821865968, 
    14.3796681810304), method = "reml", df_rule = c("satterthwaite", 
    "satterthwaite", "satterthwaite")), rs_ind.two.sided = list(
        estimate = c(251.40510484848457, 303.74153464646389, 
        377.01253636363492), lower = c(193.345573175199, 220.662516728936, 
        210.202485584563), upper = c(309.464636521773, 386.820552563989, 
        543.822587142696), df = c(9.78636383140811, 22.9409232991379, 
        15.2344871060725), method = "reml", df_rule = c("satterthwaite", 
        "satterthwaite", "satterthwaite")), rs_ind.lower = list(
        estimate = c(251.40510484848457, 303.74153464646389, 
        377.01253636363492), lower = c(204.212243650853, 234.913397602812, 
          239.7712858239), upper = c(Inf, Inf, Inf), df = c(9.78636383140811, 
        22.9409232991379, 15.2344871060725), method = "reml", 
        df_rule = c("satterthwaite", "satterthwaite", "satterthwaite"
        )), rs_ind.upper = list(estimate = c(251.40510484848457, 
    303.74153464646389, 377.01253636363492), lower = c(-Inf, 
    -Inf, -Inf), upper = c(298.597966046119, 372.569671690113, 
    514.253786903359), df = c(9.78636383140811, 22.9409232991379, 
    15.2344871060725), method = "reml", df_rule = c("satterthwaite", 
    "satterthwaite", "satterthwaite")))

F_b2 <- ngm_arm_fits()

## muffle the documented limitation warnings only (a user-chosen arm's
## validation warning, once per session)
quiet <- function(expr) withCallingHandlers(expr,
  reintervals_validation_warning = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_limitation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))
## ... and the arm warning (tested separately in (g))
quiet_arm <- function(expr) withCallingHandlers(expr,
  reintervals_validation_warning = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_limitation  = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))
ngm <- function(fx, ..., sides = "two.sided")
  quiet_arm(new_group_mean_lmm(fx$fit, newdata = fx$nd, sides = sides,
                               control = lmm_interval_control(...)))
## the validation warnings of a call, counted with the notice memory reset
## (restored afterwards)
n_validation <- function(expr) {
  old <- .validation_state$seen
  .reset_validation_notices()
  on.exit(.validation_state$seen <- old, add = TRUE)
  n <- 0L
  withCallingHandlers(expr,
    reintervals_validation_warning = function(w) { n <<- n + 1L; invokeRestart("muffleWarning") },
    reintervals_warning_limitation  = function(w) invokeRestart("muffleWarning"),
    reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
    reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))
  n
}
## an interval without its arm fields (which record the option, not the numbers)
drop_arm <- function(r) {
  d <- attr(r, "diagnostics"); d$ngm_arm <- NULL; d$slope_ngm_arm <- NULL
  out <- as.data.frame(r); attr(out, "diagnostics") <- d; out
}
ow_parts <- function(fm) {                         # one-way pieces off a fit
  g <- lme4::getME(fm, "flist")[[1]]; y <- lme4::getME(fm, "y")
  vc <- as.data.frame(lme4::VarCorr(fm))
  list(I = nlevels(g), n_i = as.numeric(table(g)), gm = as.numeric(tapply(y, g, mean)),
       mu = unname(lme4::fixef(fm)[1]), VF = as.numeric(stats::vcov(fm)[1, 1]),
       s2g = vc$vcov[1], s2e = vc$vcov[2])
}

test_that("B2 (a): the 0.2.0 NGM constructions are unchanged (pinned before the B2 edits)", {
  ## 1.0.0: the random-slope default moved to slope_ngm_method = "fv-anova"
  ## (step 13), so the random-slope pins are now pins of the explicit "reml"
  ## arm (old: default call -> new: slope_ngm_method = "reml")
  reml <- lmm_interval_control(slope_ngm_method = "reml")
  for (key in names(ngm_default_pins)) {
    nm <- sub("\\..*$", "", key); sd <- sub("^[^.]*\\.", "", key)
    if (startsWith(nm, "rs_")) skip_on_cran()   # CRAN runs the random-intercept pins
    p <- ngm_default_pins[[key]]
    r <- quiet(new_group_mean_lmm(F_b2[[nm]]$fit, newdata = F_b2[[nm]]$nd, sides = sd,
                                  control = reml))
    d <- attr(r, "diagnostics")
    expect_pin(r$estimate, p$estimate, tight = 1e-12, info = key)
    ## limits and df: 1e-9 (was 1e-12). The scale-free derivatives
    ## (.nd_deriv: steps in psi = phi / s) evaluate at s * (phi / s), an ulp
    ## from phi; on the random-slope fits that moves nu_G by up to 1.1e-10 and
    ## the limits by up to 4e-12 relative (a 1-ulp perturbation of phi alone
    ## moves these dfs 3e-10 - 1e-9 on the old code). Estimates are unaffected.
    expect_pin(r$lower, p$lower, tight = 1e-9, info = key, halfwidth = half_width(r))
    expect_pin(r$upper, p$upper, tight = 1e-9, info = key, halfwidth = half_width(r))
    expect_pin(d$df, p$df, tight = 1e-9, info = key)
    expect_identical(unique(r$method), p$method, info = key)
    expect_identical(d$df_rule, p$df_rule, info = key)
    rs <- grepl("^rs_", nm)
    expect_identical(unique(d$ngm_arm), if (rs) "not_applicable" else "package", info = key)
    expect_identical(unique(d$slope_ngm_arm), if (rs) "reml" else "not_applicable", info = key)
  }
})

test_that("B2 (b): broad-inference recomputes from W and its Satterthwaite df", {
  ## one-way, unbalanced: Var(mu_hat) = 1 / sum n_i / (s2e + n_i s2g), whose
  ## gradient in (s2g, s2e) is written here in closed form (independent of the
  ## package's numerical gradient); A = the observed-information covariance.
  fm <- F_b2$oneway_unbal$fit; p <- ow_parts(fm)
  d_i <- p$s2e + p$n_i * p$s2g
  VF <- 1 / sum(p$n_i / d_i)
  g <- VF^2 * c(sum(p$n_i^2 / d_i^2), sum(p$n_i / d_i^2)) + c(1, 0)
  A <- .theta_cov(fm)$cov_theta
  W <- p$VF + p$s2g
  nu <- 2 * W^2 / as.numeric(t(g) %*% A %*% g)
  r <- ngm(F_b2$oneway_unbal, ngm_method = "broad-inference")
  d <- attr(r, "diagnostics")
  expect_equal(VF, p$VF, tolerance = 1e-6)               # lme4's vcov at the optimum
  expect_equal(d$W, W, tolerance = 1e-12)
  expect_equal(d$df, nu, tolerance = 1e-6)
  expect_false(d$ngm_df_failed)
  expect_identical(d$df_rule, "satterthwaite-broad")
  hw <- stats::qt(0.975, d$df) * sqrt(W)
  expect_equal(c(r$lower, r$upper), p$mu + c(-1, 1) * hw, tolerance = 1e-12)
  ## one-sided: t_{1 - alpha} on the same W and df
  lo <- ngm(F_b2$oneway_unbal, ngm_method = "broad-inference", sides = "lower")
  expect_equal(lo$lower, p$mu - stats::qt(0.95, d$df) * sqrt(W), tolerance = 1e-12)
  expect_identical(lo$upper, Inf)
  skip_on_cran()   # CRAN runs the unbalanced one-way fit
  ## nested and crossed: W = V_F + every between-group variance component
  for (nm in c("nested", "crossed", "fixed_slope", "oneway_cov")) {
    fx <- F_b2[[nm]]
    r <- ngm(fx, ngm_method = "broad-inference")
    vc <- as.data.frame(lme4::VarCorr(fx$fit))
    nd <- if (is.null(fx$nd)) stats::model.frame(fx$fit)[1, , drop = FALSE] else fx$nd
    L <- stats::model.matrix(stats::delete.response(stats::terms(fx$fit, fixed.only = TRUE)), nd)
    VF <- diag(L %*% as.matrix(stats::vcov(fx$fit)) %*% t(L))
    expect_equal(attr(r, "diagnostics")$W, unname(VF + sum(vc$vcov[vc$grp != "Residual"])),
                 tolerance = 1e-12, info = nm)
    expect_true(all(is.finite(attr(r, "diagnostics")$df)), info = nm)
  }
})

test_that("B2 (b): broad-inference gives NA limits, no fallback, when its df fails", {
  ## a singular one-way fit: the observed-information covariance is unavailable
  set.seed(3)
  d <- data.frame(g = factor(rep(1:5, each = 4)))
  d$y <- rnorm(20)
  fm <- suppressMessages(suppressWarnings(lme4::lmer(y ~ 1 + (1 | g), data = d)))
  skip_if_not(lme4::isSingular(fm), "fixture fit is not singular")
  r <- quiet_arm(new_group_mean_lmm(fm, control = lmm_interval_control(ngm_method = "broad-inference")))
  expect_true(is.na(r$lower) && is.na(r$upper))
  expect_true(is.finite(r$estimate))
  expect_true(attr(r, "diagnostics")$ngm_df_failed)
  ## a non-positive df also fails (mocked; no fallback)
  fx <- F_b2$oneway_unbal
  for (bad in c(0, -1, Inf)) {
    local_mocked_bindings(.ngm_ri_broad_df = function(fx, theta, W) rep(bad, length(W)))
    r <- ngm(fx, ngm_method = "broad-inference")
    expect_true(all(is.na(r$lower) & is.na(r$upper)), info = bad)
    expect_true(all(attr(r, "diagnostics")$ngm_df_failed), info = bad)
  }
})

test_that("B2 (b): broad-inference uses a positive df below 1 as is (fractional qt)", {
  fx <- F_b2$oneway_unbal
  local_mocked_bindings(.ngm_ri_broad_df = function(fx, theta, W) rep(0.4, length(W)))
  for (sd in c("two.sided", "lower", "upper")) {
    r <- ngm(fx, ngm_method = "broad-inference", sides = sd)
    d <- attr(r, "diagnostics")
    expect_false(any(d$ngm_df_failed), info = sd)
    expect_identical(d$df, rep(0.4, nrow(r)), info = sd)
    tq <- if (sd == "two.sided") stats::qt(0.975, 0.4) else stats::qt(0.95, 0.4)
    expect_true(is.finite(tq))
    if (sd != "upper") expect_equal(r$lower, r$estimate - tq * d$se, tolerance = 1e-12, info = sd)
    if (sd != "lower") expect_equal(r$upper, r$estimate + tq * d$se, tolerance = 1e-12, info = sd)
    expect_true(all(is.finite(c(r$lower, r$upper)[c(sd != "upper", sd != "lower")])), info = sd)
  }
})

test_that("B2 (b): hts and classical recompute from their formulas; classical == 2b on balanced data", {
  fx <- F_b2$oneway_bal; p <- ow_parts(fx$fit)
  h <- ngm(fx, ngm_method = "hts")
  expect_equal(c(h$lower, h$upper),
               p$mu + c(-1, 1) * stats::qt(0.975, p$I - 2) * sqrt(p$s2g + p$VF), tolerance = 1e-12)
  expect_identical(attr(h, "diagnostics")$df, p$I - 2)
  hu <- ngm(fx, ngm_method = "hts", sides = "upper")
  expect_equal(hu$upper, p$mu + stats::qt(0.95, p$I - 2) * sqrt(p$s2g + p$VF), tolerance = 1e-12)
  ## classical (Meeker, Hahn & Escobar 2017, eq. 4.7, applied to the group
  ## means): Ybar +/- t_{I-1} S_L sqrt(1 + 1/I)
  cl <- ngm(fx, ngm_method = "classical")
  hw <- stats::qt(0.975, p$I - 1) * stats::sd(p$gm) * sqrt(1 + 1 / p$I)
  expect_equal(c(cl$lower, cl$upper), mean(p$gm) + c(-1, 1) * hw, tolerance = 1e-12)
  ## identity with the package's 2b (anova-single) on balanced one-way data
  for (sd in c("two.sided", "lower", "upper")) {
    a <- ngm(fx, ngm_method = "classical", sides = sd)
    b <- ngm(fx, sides = sd)
    expect_equal(c(a$estimate, a$lower, a$upper), c(b$estimate, b$lower, b$upper),
                 tolerance = 1e-12, info = sd)
    expect_identical(attr(a, "diagnostics")$df, attr(b, "diagnostics")$df)
  }
})

test_that("B2 (c): an arm not defined for the model or design is a no-op, with no warning", {
  cases <- list(
    list("nested",       list(ngm_method = "hts")),
    list("crossed",      list(ngm_method = "classical")),
    list("oneway_unbal", list(ngm_method = "classical")),
    list("oneway_cov",   list(ngm_method = "hts")),
    list("fixed_slope",  list(ngm_method = "classical")),
    list("oneway_bal",   list(slope_ngm_method = "gpq")),
    list("oneway_unbal", list(slope_ngm_method = "broad-inference")),
    list("nested",       list(slope_ngm_method = "broad-inference")),
    list("fixed_slope",  list(slope_ngm_method = "broad-inference")),
    list("fixed_slope",  list(slope_ngm_method = "fv-anova")),
    list("rs_un",        list(ngm_method = "broad-inference")),
    list("rs_ind",       list(ngm_method = "hts")))
  for (cs in cases) {
    if (startsWith(cs[[1]], "rs_")) skip_on_cran()   # CRAN runs the random-intercept cases
    fx <- F_b2[[cs[[1]]]]; info <- paste(cs[[1]], names(cs[[2]]), cs[[2]][[1]])
    ctl <- do.call(lmm_interval_control, cs[[2]])
    expect_identical(n_validation(r <- new_group_mean_lmm(fx$fit, newdata = fx$nd, control = ctl)), 0L,
                     info = info)
    b <- quiet(new_group_mean_lmm(fx$fit, newdata = fx$nd))
    d <- attr(r, "diagnostics")
    expect_equal(drop_arm(r), drop_arm(b), tolerance = 0, info = info)
    opt <- names(cs[[2]]); field <- if (opt == "ngm_method") "ngm_arm" else "slope_ngm_arm"
    expect_identical(unique(d[[field]]), "not_applicable", info = info)
  }
  ## and the NGM options are no-ops on the other verbs
  ctl <- lmm_interval_control(ngm_method = "broad-inference", slope_ngm_method = "gpq")
  for (nm in c("oneway_bal", "rs_un")) {
    fx <- F_b2[[nm]]
    expect_identical(n_validation(a <- ci_lmm(fx$fit, newdata = fx$nd, control = ctl)), 0L)
    expect_equal(as.data.frame(a), as.data.frame(quiet(ci_lmm(fx$fit, newdata = fx$nd))), tolerance = 0)
    ## (CI rows record the NGM fields as not_applicable under any control)
    expect_identical(unique(attr(a, "diagnostics")$ngm_arm), "not_applicable")
    expect_identical(unique(attr(a, "diagnostics")$slope_ngm_arm), "not_applicable")
  }
})

test_that("B2 (d): GPQ NGM leaves the TI pivots unchanged and uses the A2 machinery", {
  ## Z_new is drawn after U, Q, Z: the TI draws are identical with or without it
  a <- .gpq_pivots(df_resid = 140, K = 18, M = 2000, seed = 11L)
  b <- .gpq_pivots(df_resid = 140, K = 18, M = 2000, seed = 11L, z_new = TRUE)
  expect_identical(a[c("U", "Q", "Z", "seed")], b[c("U", "Q", "Z", "seed")])
  expect_null(a$Z_new); expect_length(b$Z_new, 2000L)

  fit <- F_b2$rs_un$fit
  g <- function(t0, seed = 5L, sides = "two.sided", M = 2000L)
    quiet_arm(new_group_mean_lmm(fit, newdata = data.frame(Days = t0), sides = sides,
              control = lmm_interval_control(slope_ngm_method = "gpq", seed = seed, M = M)))
  ## common random numbers: a t0's limits do not depend on the other t0
  all3 <- g(c(0, 5, 12)); one <- g(5)
  expect_identical(c(all3$lower[2], all3$upper[2]), c(one$lower, one$upper))
  ## seed contract: the recorded gpq_seed reproduces the call
  set.seed(99); r1 <- g(5, seed = NULL)
  d1 <- attr(r1, "diagnostics")
  r2 <- g(5, seed = d1$gpq_seed)
  expect_identical(c(r1$lower, r1$upper), c(r2$lower, r2$upper))
  expect_identical(d1$rng_kind, RNGkind())
  expect_identical(d1$mc_sections, 20L)
  expect_true(all(is.finite(c(d1$mc_se_lower, d1$mc_se_upper)) & c(d1$mc_se_lower, d1$mc_se_upper) > 0))
  expect_identical(d1$n_na_draws, 0L)
  expect_identical(d1$slope_ngm_arm, "gpq")
  ## one-sided: the alpha / 1 - alpha quantiles, the other limit infinite
  lo <- g(5, sides = "lower"); up <- g(5, sides = "upper")
  expect_identical(lo$upper, Inf); expect_identical(up$lower, -Inf)
  expect_true(lo$lower > one$lower && up$upper < one$upper)
  expect_true(is.na(attr(lo, "diagnostics")$mc_se_upper))
  ## M >= 2000 rule (the control) and the per-lot time-point guard
  expect_error(lmm_interval_control(slope_ngm_method = "gpq", M = 1000), class = "reintervals_error_input")
  ss <- lme4::sleepstudy; ss <- ss[!(ss$Subject == "308" & ss$Days > 0), ]
  f1 <- suppressMessages(suppressWarnings(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), data = ss)))
  for (arm in c("gpq", "fv-anova")) {
    expect_error(quiet_arm(new_group_mean_lmm(f1, newdata = data.frame(Days = 5),
                 control = lmm_interval_control(slope_ngm_method = arm, seed = 1L, M = 2000))),
                 class = "reintervals_error_time_points", info = arm)
  }
})

test_that("B2 (d): GPQ NGM is within 15% (half-width) of the reml NGM on sleepstudy UN at M = 20000", {
  ## large-K asymptotics: both target the same new-lot mean; a sanity check,
  ## not an oracle (K = 18)
  skip_on_cran()
  nd <- data.frame(Days = 5)
  a <- quiet_arm(new_group_mean_lmm(F_b2$rs_un$fit, newdata = nd,
                 control = lmm_interval_control(slope_ngm_method = "gpq", seed = 20261108L)))
  b <- quiet(new_group_mean_lmm(F_b2$rs_un$fit, newdata = nd))
  hw <- (b$upper - b$lower) / 2
  expect_lt(abs(a$lower - b$lower), 0.15 * hw)
  expect_lt(abs(a$upper - b$upper), 0.15 * hw)
})

## Reference pins for fv-anova: lotline() of the simstudy pilot,
## the reintervals-simstudy repository, pilot/methods.R at commit f4ce68e (only the
## lotline() definition evaluated; the file is not sourced here), run on
## 2026-11-08. Fixtures: balanced sleepstudy; sleepstudy with Days > 5 dropped
## for subjects 308, 309, 310, 330, 331, 332; stab_unbal_v2_a.csv (simulated,
## from the simstudy repository; fixtures/sim_designs/README.md).
lotline_pins <- list(
  list(fixture = "ss_bal", t0 = 0, Ybar = 251.4051048484848, S2L = 838.34229346931807),
  list(fixture = "ss_bal", t0 = 5, Ybar = 303.74153464646457, S2L = 1652.4035567741391),
  list(fixture = "ss_bal", t0 = 15, Ybar = 408.41439424242418, S2L = 9732.0770255355601),
  list(fixture = "ss_unbal", t0 = 0, Ybar = 250.29596049062047, S2L = 970.07180249464454),
  list(fixture = "ss_unbal", t0 = 5, Ybar = 305.10737590668589, S2L = 2126.3709244837728),
  list(fixture = "ss_unbal", t0 = 15, Ybar = 414.73020673881672, S2L = 17304.888176338911),
  list(fixture = "v2a", t0 = 0, Ybar = 100.08906479362707, S2L = 1.7139804552481497),
  list(fixture = "v2a", t0 = 12, Ybar = 97.032951671300268, S2L = 1.3852426512589382),
  list(fixture = "v2a", t0 = 48, Ybar = 87.864612304319834, S2L = 12.741702923289127))

lotline_data <- function() {
  ss <- lme4::sleepstudy
  ub <- ss[!(ss$Subject %in% c("308", "309", "310", "330", "331", "332") & ss$Days > 5), ]
  v2 <- utils::read.csv(test_path("fixtures", "sim_designs", "stab_unbal_v2_a.csv"),
                        stringsAsFactors = TRUE)
  list(ss_bal = list(y = ss$Reaction, t = ss$Days, g = ss$Subject, d = ss, f = Reaction ~ Days + (1 + Days | Subject), tv = "Days"),
       ss_unbal = list(y = ub$Reaction, t = ub$Days, g = ub$Subject, d = ub, f = Reaction ~ Days + (1 + Days | Subject), tv = "Days"),
       v2a = list(y = v2$y, t = v2$month, g = v2$lot, d = v2, f = y ~ month + (1 + month | lot), tv = "month"))
}

# oracle: simstudy-lotline-f4ce68e (fixtures/oracles.csv)
test_that("B2 (e): fv-anova reproduces the pilot lotline() pins and recomputes from its formula", {
  D <- lotline_data()
  for (p in lotline_pins) {
    x <- D[[p$fixture]]; info <- paste(p$fixture, p$t0)
    L <- .lotline(x$y, x$t, x$g, p$t0)
    expect_equal(L$Ybar, p$Ybar, tolerance = 1e-10, info = info)
    expect_equal(L$S2L, p$S2L, tolerance = 1e-10, info = info)
  }
  for (nm in names(D)) {
    x <- D[[nm]]
    fm <- suppressMessages(suppressWarnings(lme4::lmer(x$f, data = x$d)))
    t0 <- vapply(Filter(function(p) p$fixture == nm, lotline_pins), function(p) p$t0, 0)
    nd <- stats::setNames(data.frame(t0), x$tv)
    pin <- Filter(function(p) p$fixture == nm, lotline_pins)
    K <- nlevels(factor(x$g))
    for (sd in c("two.sided", "lower", "upper")) {
      r <- quiet_arm(new_group_mean_lmm(fm, newdata = nd, sides = sd,
                     control = lmm_interval_control(slope_ngm_method = "fv-anova")))
      Yb <- vapply(pin, function(p) p$Ybar, 0); W <- vapply(pin, function(p) p$S2L, 0) * (1 + 1 / K)
      tq <- if (sd == "two.sided") stats::qt(0.975, K - 1) else stats::qt(0.95, K - 1)
      expect_equal(r$estimate, Yb, tolerance = 1e-10, info = paste(nm, sd))
      if (sd != "upper") expect_equal(r$lower, Yb - tq * sqrt(W), tolerance = 1e-10, info = paste(nm, sd))
      if (sd != "lower") expect_equal(r$upper, Yb + tq * sqrt(W), tolerance = 1e-10, info = paste(nm, sd))
      d <- attr(r, "diagnostics")
      expect_identical(unique(d$df), K - 1); expect_identical(unique(d$df_rule), "k-minus-1")
    }
  }
})

## ---- (f) simulated designs: regression pins -------------------------------
## The designs of fixtures/sim_designs/ (README there: data, lmer models,
## evaluation points). The tests below are REGRESSION PINS on the package's own
## SE and df (tolerance 1e-6 relative), guarding against unintended changes.
## The external reference for the broad-inference and reml arms is the
## independent implementation in test-ngm-independent.R (oracles
## indep-ngm-ri-broad, indep-ngm-rs-reml-broad).
sim_ngm_specs <- list(
  OW_BAL      = list(y ~ 1 + (1 | grp),                    "oneway_bal.csv"),
  OW_UNBAL    = list(y ~ 1 + (1 | grp),                    "oneway_unbal.csv"),
  NEST_BAL    = list(y ~ 1 + (1 | a) + (1 | a:b),          "nested_bal.csv"),
  FS_BAL      = list(y ~ month + (1 | lot),                "stab_bal.csv"),
  FS_UNBAL    = list(y ~ month + (1 | lot),                "stab_unbal.csv"),
  RS_UN_BAL   = list(y ~ month + (1 + month | lot),        "stab_bal.csv"),
  RS_VC_BAL   = list(y ~ month + (1 | lot) + (0 + month | lot), "stab_bal.csv"))
sim_ngm_fit <- function(tag) {
  d <- utils::read.csv(test_path("fixtures", "sim_designs", sim_ngm_specs[[tag]][[2]]), stringsAsFactors = TRUE)
  suppressMessages(lme4::lmer(sim_ngm_specs[[tag]][[1]], data = d, REML = TRUE))
}
## evaluation points: the intercept (one-way, nested) or months 0-48
sim_ngm_nd <- function(tag) {
  if (grepl("^(FS|RS)", tag)) data.frame(month = c(0, 12, 24, 36, 48)) else NULL
}
## package values (pins), random-intercept broad-inference arm
## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
## under change control: data-raw/validation/out/pin_regeneration.csv
broad_ri_pins <- list(
  OW_BAL = list(se = 1.878283795, df = 4.486552671),
  OW_UNBAL = list(se = 1.118632402, df = 2.395642346),
  NEST_BAL = list(se = 1.080213028, df =  4.41302907),
  FS_BAL = list(se = c(0.7268004889, 0.7118578746, 0.7385369349, 0.8026982388, 0.8963284044),
    df = c(5.25803011, 4.831178871, 5.611535319, 7.83932555, 12.01134057)),
  FS_UNBAL = list(se = c(0.7425081074, 0.7309576545, 0.7821960951, 0.8853887311, 1.024961714),
    df = c(5.131033897, 4.809823965, 6.303919638, 10.17194044, 17.01333628)))
## package values (pins), random-slope default reml
## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
## under change control: data-raw/validation/out/pin_regeneration.csv
reml_rs_pins <- list(
  RS_UN_BAL = list(se = c(0.9879588223, 0.7175932332, 0.9506884467, 1.463785523, 2.057065544),
                   df = c(4.389517519,  4.94858186, 3.401626114, 2.956823425, 2.869830559)),
  RS_VC_BAL = list(se = c(0.7975131528, 0.9155381277, 1.237250968, 1.647351485, 2.094550294),
                   df = c( 3.73591112, 4.370652138, 3.361775809, 2.588911574, 2.248096115)))

test_that("B2 (f): random-intercept broad-inference on the simulated designs: regression pins", {
  for (tag in names(broad_ri_pins)) {
    fm <- sim_ngm_fit(tag)
    r <- quiet_arm(new_group_mean_lmm(fm, newdata = sim_ngm_nd(tag),
                   control = lmm_interval_control(ngm_method = "broad-inference")))
    d <- attr(r, "diagnostics")
    expect_pin(d$se, broad_ri_pins[[tag]]$se, tight = 1e-6, info = tag)
    expect_pin(d$df, broad_ri_pins[[tag]]$df, tight = 1e-6, info = tag)
  }
})

test_that("B2 (f): reml random-slope NGM on the simulated designs: regression pins", {
  skip_on_cran()   # numerical-Hessian intervals
  for (tag in names(reml_rs_pins)) {
    fm <- sim_ngm_fit(tag)
    ## explicit "reml" (old: the default; the 1.0.0 default is "fv-anova")
    r <- quiet(new_group_mean_lmm(fm, newdata = sim_ngm_nd(tag),
                                  control = lmm_interval_control(slope_ngm_method = "reml")))
    d <- attr(r, "diagnostics")
    expect_pin(d$se, reml_rs_pins[[tag]]$se, tight = 1e-6, info = tag)
    expect_pin(d$df, reml_rs_pins[[tag]]$df, tight = 1e-6, info = tag)
  }
})

## ---- B2b: slope_ngm_method = "broad-inference" (random slope) ---------------
## A new lot's mean in the broad inference space (McLean, Sanders & Stroup
## 1991 define the space; W and its df are the package's construction,
## R/ngm-arms.R):
## the default "reml" W = V_F + V_G(t0), with the Satterthwaite df of the whole
## W. Package values on RS_UN_BAL, RS_VC_BAL pinned (regression pins; the
## external reference is test-ngm-independent.R).
## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
## under change control: data-raw/validation/out/pin_regeneration.csv
broad_rs_pins <- list(
  RS_UN_BAL = list(se = c(0.9879588223, 0.7175932332, 0.9506884467, 1.463785523, 2.057065544),
                   df = c(4.652124387, 5.160784683, 3.741293737,  3.32456735, 3.242461361)),
  RS_VC_BAL = list(se = c(0.7975131528, 0.9155381277, 1.237250968, 1.647351485, 2.094550294),
                   df = c(4.131418643, 4.503133545,  3.58306299, 2.871804834, 2.564379944)))

test_that("B2b: random-slope broad-inference on the simulated designs: regression pins", {
  skip_on_cran()   # numerical-Hessian intervals
  for (tag in names(broad_rs_pins)) {
    fm <- sim_ngm_fit(tag)
    r <- quiet_arm(new_group_mean_lmm(fm, newdata = sim_ngm_nd(tag),
                   control = lmm_interval_control(slope_ngm_method = "broad-inference")))
    d <- attr(r, "diagnostics")
    expect_pin(d$se, broad_rs_pins[[tag]]$se, tight = 1e-6, info = tag)
    expect_pin(d$df, broad_rs_pins[[tag]]$df, tight = 1e-6, info = tag)
  }
})

test_that("B2b: random-slope broad-inference recomputes from its formula; SE == reml, df >= reml", {
  ## df >= reml df on the simulated designs (the whole-W df adds the V_F information)
  for (tag in names(broad_rs_pins))
    expect_true(all(broad_rs_pins[[tag]]$df >= reml_rs_pins[[tag]]$df), info = tag)
  skip_on_cran()   # numerical-Hessian intervals; test-ngm-independent.R covers the arm on CRAN
  for (nm in c("rs_un", "rs_ind")) {
    fx <- F_b2[[nm]]; fm <- fx$fit
    for (sd in c("two.sided", "lower", "upper")) {
      r <- ngm(fx, slope_ngm_method = "broad-inference", sides = sd)
      ## the "reml" arm explicitly (old: the default; 1.0.0 default "fv-anova")
      b <- ngm(fx, slope_ngm_method = "reml", sides = sd)
      d <- attr(r, "diagnostics"); db <- attr(b, "diagnostics")
      expect_identical(d$se, db$se, info = paste(nm, sd))
      expect_identical(r$estimate, b$estimate, info = paste(nm, sd))
      expect_identical(unique(d$df_rule), "satterthwaite-broad")
      expect_identical(unique(d$slope_ngm_arm), "broad-inference")
      expect_false(any(d$ngm_df_failed))
      ## formula: 2 W^2 / (g' A g), g = grad V_F + grad V_G, A = .vfun_vc_cov
      parsed <- .vfun_parse(fm); A <- .vfun_vc_cov(parsed)$cov; phi <- parsed$phi
      nu <- vapply(fx$nd$Days, function(t0) {
        x0 <- c(1, t0)
        W <- as.numeric(t(x0) %*% parsed$vcov_beta %*% x0) + .vfun_value_VG(parsed$type, phi, t0)
        g <- numDeriv::grad(function(p) parsed$vF_fun(p, x0), phi) +
          .vfun_grad_VG(parsed$type, t0)[names(phi)]
        2 * W^2 / as.numeric(t(g) %*% A %*% g)
      }, 0)
      expect_equal(d$df, nu, tolerance = 1e-10, info = paste(nm, sd))
      ## the limits from the engine's own df (checked against the formula just
      ## above): the composition is then exact, whereas t quantiles at nu and
      ## at d$df (equal to 1e-10) differed by 1.8e-12 relative on a CI runner
      tq <- if (sd == "two.sided") stats::qt(0.975, d$df) else stats::qt(0.95, d$df)
      if (sd != "upper") expect_equal(r$lower, r$estimate - tq * d$se, tolerance = 1e-12)
      if (sd != "lower") expect_equal(r$upper, r$estimate + tq * d$se, tolerance = 1e-12)
    }
  }
})

test_that("B2b: random-slope broad-inference: NA limits when the df fails", {
  skip_on_cran()   # numerical-Hessian intervals
  fx <- F_b2$rs_un
  local_mocked_bindings(.vfun_df_satterthwaite = function(value, grad_vec, vc_cov) NA_real_)
  r <- ngm(fx, slope_ngm_method = "broad-inference")
  expect_true(all(is.na(r$lower) & is.na(r$upper)))
  expect_true(all(is.finite(r$estimate)))
  expect_true(all(attr(r, "diagnostics")$ngm_df_failed))
})

test_that("B2b: random-slope broad-inference uses a positive df below 1 as is (fractional qt)", {
  skip_on_cran()   # numerical-Hessian intervals
  fx <- F_b2$rs_un
  local_mocked_bindings(.ngm_rs_broad_df = function(parsed, phi, cov, t0, W = NULL)
    c(W = W, df = 0.4))
  for (sd in c("two.sided", "lower", "upper")) {
    r <- ngm(fx, slope_ngm_method = "broad-inference", sides = sd)
    d <- attr(r, "diagnostics")
    expect_false(any(d$ngm_df_failed), info = sd)
    expect_true(all(d$df == 0.4), info = sd)
    tq <- if (sd == "two.sided") stats::qt(0.975, 0.4) else stats::qt(0.95, 0.4)
    if (sd != "upper") {
      expect_true(all(is.finite(r$lower)), info = sd)
      expect_equal(r$lower, r$estimate - tq * d$se, tolerance = 1e-12, info = sd)
    }
    if (sd != "lower") {
      expect_true(all(is.finite(r$upper)), info = sd)
      expect_equal(r$upper, r$estimate + tq * d$se, tolerance = 1e-12, info = sd)
    }
  }
  ## a non-positive df still fails, without fallback
  local_mocked_bindings(.ngm_rs_broad_df = function(parsed, phi, cov, t0, W = NULL)
    c(W = W, df = 0))
  r <- ngm(fx, slope_ngm_method = "broad-inference")
  expect_true(all(is.na(r$lower) & is.na(r$upper)))
  expect_true(all(attr(r, "diagnostics")$ngm_df_failed))
})

test_that("B2b: random-slope broad-inference accepts a lot with one time point, as reml does", {
  ss <- lme4::sleepstudy
  ss <- ss[!(ss$Subject == "308" & ss$Days > 0), ]           # lot 308: Day 0 only
  fm <- suppressMessages(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), data = ss))
  nd <- data.frame(Days = c(0, 5))
  expect_error(quiet(new_group_mean_lmm(fm, newdata = nd)), class = "reintervals_error_time_points")
  expect_error(quiet_arm(new_group_mean_lmm(fm, newdata = nd,
                 control = lmm_interval_control(slope_ngm_method = "fv-anova"))),
               class = "reintervals_error_time_points")
  skip_on_cran()   # numerical-Hessian intervals
  ## "reml" explicitly (old: the default; the 1.0.0 default "fv-anova" refuses it)
  b <- quiet_arm(new_group_mean_lmm(fm, newdata = nd,
                 control = lmm_interval_control(slope_ngm_method = "reml")))
  r <- quiet_arm(new_group_mean_lmm(fm, newdata = nd,
                 control = lmm_interval_control(slope_ngm_method = "broad-inference")))
  expect_identical(attr(r, "diagnostics")$se, attr(b, "diagnostics")$se)
  expect_true(all(is.finite(c(r$lower, r$upper))))
})

test_that("B2 (g): a non-default NGM arm is reported by its validation class, with one warning per session", {
  ## 1.0.0 (old -> new): every non-default arm signalled one unvalidated
  ## warning -> class b arms (broad-inference, hts, reml, gpq) are class b in
  ## validation_class with one validation warning per session, class a arms
  ## (classical) class a and silent; M = 2000 is class c
  cls <- function(x) unique(x$validation_class)
  for (a in c("broad-inference", "hts")) {
    ctl <- lmm_interval_control(ngm_method = a)
    expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$oneway_bal$fit, control = ctl)),
                     1L, info = a)
    expect_identical(cls(x), "b", info = a)
  }
  ctl <- lmm_interval_control(ngm_method = "classical")
  expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$oneway_bal$fit, control = ctl)), 0L)
  expect_identical(cls(x), "a")
  ## defaults are silent and class a here (the balanced one-way model is
  ## outside the fixed-slope limitation region of ngm_method = "package")
  expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$oneway_bal$fit)), 0L)
  expect_identical(cls(x), "a")
  expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$rs_un$fit, newdata = data.frame(Days = 5))), 0L)
  expect_identical(cls(x), "a")
  ## the warning names the option, the default and the region, once per session
  local_validation_notices()
  hts <- lmm_interval_control(ngm_method = "hts")
  w <- tryCatch(new_group_mean_lmm(F_b2$oneway_bal$fit, control = hts),
                reintervals_validation_warning = function(w) w)
  expect_identical(w$option, "ngm_method"); expect_identical(w$value, "hts")
  expect_identical(w$limitation, "ngm_method:hts")
  expect_match(conditionMessage(w), "ngm_method = \"hts\" is class b (validated with limitations)", fixed = TRUE)
  expect_match(conditionMessage(w), quoted_worst("ngm_method:hts", "two.sided"), fixed = TRUE)
  expect_no_warning(x <- new_group_mean_lmm(F_b2$oneway_bal$fit, control = hts))
  note <- attr(x, "validation_notes")                          # the full list and the default
  expect_length(note, 1L)
  expect_match(note, "The default, ngm_method = \"package\"", fixed = TRUE)
  for (q in quoted_regions("ngm_method:hts", "two.sided")) expect_match(note, q, fixed = TRUE)
  skip_on_cran()   # the random-slope arms
  for (a in c("broad-inference", "gpq", "reml")) {
    ctl <- lmm_interval_control(slope_ngm_method = a, seed = 1L)
    expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$rs_un$fit,
      newdata = data.frame(Days = c(0, 5)), control = ctl)), 1L, info = a)
    expect_identical(cls(x), "b", info = a)
  }
  ## a non-default M on the GPQ arm: not validated (class c; the class-b arm
  ## warning and the M warning)
  expect_identical(n_validation(x <- new_group_mean_lmm(F_b2$rs_un$fit, newdata = data.frame(Days = 5),
    control = lmm_interval_control(slope_ngm_method = "gpq", seed = 1L, M = 2000))), 2L)
  expect_identical(cls(x), "c")
})

test_that("claims: lme4's default convergence moves the nested-fixture limits by about 1e-4 of the half-width; tight settings remove it", {
  local_default_convergence()   # exception to tight fixtures: the default fit is the subject
  skip_on_cran()                # the default optimum varies across platforms
  d <- ngm_arm_fits()$nested$fit
  mf <- model.frame(d); f <- formula(d)
  ctl <- function(...) lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE, ...)
  t <- suppressWarnings(lme4::lmer(f, mf, control = ctl(optCtrl = TIGHT_OPTCTRL)))
  b <- suppressWarnings(lme4::lmer(f, mf, control = ctl(optimizer = "bobyqa",
                                                         optCtrl = list(rhobeg = 0.2, rhoend = 1e-12, maxfun = 100000L))))
  shift <- function(x, y) {
    sh <- c(abs(x$lower - y$lower), abs(x$upper - y$upper)) / rep(half_width(y), 2)
    max(sh[is.finite(sh)])
  }
  sides <- c("two.sided", "lower", "upper")
  for (v in list(ci_lmm, pi_lmm, new_group_mean_lmm)) {
    xd <- quiet(v(d, sides = sides)); xt <- quiet(v(t, sides = sides)); xb <- quiet(v(b, sides = sides))
    s_def <- shift(xd, xt)
    expect_gt(s_def, 1e-5); expect_lt(s_def, 1e-3)        # about 1e-4 of the half-width
    expect_lt(shift(xb, xt), 1e-6)                         # tight settings: optimizer-independent
  }
})

oq_pin_check("test-ngm-arms.R")
