# B1: the step-13 degrees-of-freedom arms as lmm_interval_control() options
# (H1 ci_df, H2 slope_ci_df, H6 pi_df). Not oracles, except where a published
# identity is named (the balanced random-coefficient K - 1 df). The default
# pins below were computed on the clean A2 commit 716e880 (CI / PI code
# identical to 2e09497) BEFORE the B1 edits, so they prove that no default
# output changed.

df_arm_fits <- function() {
  lc <- lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE)
  fit <- function(f, d) suppressWarnings(suppressMessages(lme4::lmer(f, data = d, control = lc)))
  set.seed(20261108)
  ow <- data.frame(g = factor(rep(1:6, each = 4)))
  ow$y <- 10 + rnorm(6, sd = 2)[ow$g] + rnorm(24)
  ne <- expand.grid(r = 1:2, b = 1:3, a = factor(1:5))
  ne$b <- factor(paste(ne$a, ne$b))
  ne$y <- 5 + rnorm(5, sd = 1.5)[ne$a] + rnorm(15)[ne$b] + rnorm(nrow(ne))
  cr <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:6))
  cr$y <- 3 + rnorm(4)[cr$a] + rnorm(6, sd = 1.2)[cr$b] + rnorm(24, sd = 0.5)[interaction(cr$a, cr$b)] + rnorm(nrow(cr))
  ss <- lme4::sleepstudy
  list(
    oneway  = list(fit = fit(y ~ 1 + (1 | g), ow), nd = data.frame(g = "1")),
    nested  = list(fit = fit(y ~ 1 + (1 | a/b), ne), nd = NULL),
    crossed = list(fit = fit(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), cr), nd = NULL),
    fixed_slope = list(fit = fit(Reaction ~ Days + (1 | Subject), ss), nd = data.frame(Days = c(0, 5, 9))),
    rs_un  = list(fit = fit(Reaction ~ Days + (1 + Days | Subject), ss), nd = data.frame(Days = c(0, 5, 9))),
    rs_ind = list(fit = fit(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), ss), nd = data.frame(Days = c(0, 5, 9))))
}

## muffle only the documented limitation warnings (a user-chosen arm's
## validation warning, once per session)
quiet <- function(expr) withCallingHandlers(expr,
  reintervals_validation_warning = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_limitation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))
## muffle the B1 arm warning (tested separately in (d))
quiet_arm <- function(expr) withCallingHandlers(expr,
  reintervals_validation_warning = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_limitation  = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_extrapolation = function(w) invokeRestart("muffleWarning"),
  reintervals_warning_df_fallback   = function(w) invokeRestart("muffleWarning"))

## regenerated 2026-12-04 on fixtures fitted at tight convergence (helper-convergence.R),
## under change control: data-raw/validation/out/pin_regeneration.csv
default_pins <- list(
  oneway_ci = list(lower = c( 7.117026492),
    upper = c(11.3684836205),
    df = c(5.0000000593)),
  oneway_pi = list(lower = c(3.6690451262),
    upper = c(14.8164649863),
    df = c(6.8511288789)),
  nested_ci = list(lower = c(1.7760355498),
    upper = c( 7.166389462),
    df = c(3.9999999571)),
  nested_pi = list(lower = c(-1.8939843187),
    upper = c(10.8364093304),
    df = c(5.6250350683)),
  crossed_ci = list(lower = c(1.2580969983),
    upper = c(3.5303283351),
    df = c(5.6170109265)),
  crossed_pi = list(lower = c(-0.8300080676),
    upper = c(5.6184334011),
    df = c(19.4080216722)),
  fixed_slope_ci = list(lower = c(231.2331986493, 284.6347295949, 325.4387722861),
    upper = c(271.5770110477,  322.848339698, 365.7825846836),
    df = c(22.8101991043, 17.0671834346, 22.8101991137)),
  fixed_slope_pi = list(lower = c(151.7980295736, 204.3995317878, 246.0036032099),
    upper = c(351.0121801234, 403.0835375052, 445.2177537598),
    df = c(41.2819542283, 41.2819542283, 41.2819542283)),
  rs_un_ci = list(lower = c(237.0065499268, 283.5268810769, 314.7466378532),
    upper = c(265.8036597702, 323.9561882161, 376.4747191165),
    df = c(17.0000026038, 16.9999995814, 16.9999994193)),
  rs_un_pi = list(lower = c(178.0123615642,  205.229968437, 206.1731972193),
    upper = c(324.7978481327, 402.2531008559, 485.0481597504),
    df = c(37.6683921081, 30.7771354287, 20.9637289664)),
  rs_ind_ci = list(lower = c(236.9483710529, 284.3790937896, 315.4444280127),
    upper = c( 265.861838644, 323.1039755034,  375.776928957),
    df = c(18.1562038666, 25.0662443005, 19.7306583366)),
  rs_ind_pi = list(lower = c(177.6968465071, 207.9548279696, 208.9393279606),
    upper = c(325.1133631899, 399.5282413234,  482.282029009),
    df = c(39.2948621598, 46.5867402854, 24.4931390987))
)

F_b1 <- df_arm_fits()
ri_designs <- c("oneway", "nested", "crossed", "fixed_slope")
rs_designs <- c("rs_un", "rs_ind")

test_that("B1 (a): the 0.2.0 df arms are unchanged -- explicit 0.2.0 arm == pre-B1 pin; default == explicit 1.0.0 default", {
  ## 1.0.0: the defaults moved to ci_df = "capped-kr", slope_ci_df = "k-minus-1",
  ## pi_df = "capped" (validation steps 13 / 13b), so the pre-B1 pins below are
  ## now pins of the explicit 0.2.0 arms (old: default call -> new: explicit call)
  explicit <- lmm_interval_control(ci_df = "satterthwaite",
                                   slope_ci_df = "hessian-satterthwaite",
                                   pi_df = "francq-satterthwaite")
  new_default <- lmm_interval_control(ci_df = "capped-kr", slope_ci_df = "k-minus-1",
                                      pi_df = "capped")
  for (nm in names(F_b1)) for (vb in c("ci", "pi")) {
    if (nm != "oneway") skip_on_cran()   # CRAN runs the one-way fit
    f <- if (vb == "ci") ci_lmm else pi_lmm
    fx <- F_b1[[nm]]; info <- paste(nm, vb)
    expect_no_warning(d <- quiet(f(fx$fit, newdata = fx$nd)))      # the default does not warn
    expect_identical(d, quiet(f(fx$fit, newdata = fx$nd, control = new_default)), info = info)
    a <- quiet_arm(f(fx$fit, newdata = fx$nd, control = explicit))
    pin <- default_pins[[paste(nm, vb, sep = "_")]]
    expect_pin(a$lower, pin$lower, tight = 1e-10, info = info, halfwidth = half_width(a))
    expect_pin(a$upper, pin$upper, tight = 1e-10, info = info, halfwidth = half_width(a))
    ## df: 1e-9 (was 1e-10). The scale-free derivatives (.nd_deriv: steps in
    ## psi = phi / s) evaluate at s * (phi / s), which differs from phi by an
    ## ulp; the numerical Hessian / gradient carry that to 1.2e-10 - 2.3e-10
    ## relative in these dfs (crossed CI, fixed-slope CI / PI, rs_ind CI); a
    ## 1-ulp perturbation of phi alone moves them 3e-10 - 1e-9 on the old code.
    expect_pin(attr(a, "diagnostics")$df, pin$df, tight = 1e-9, info = info)
    d <- attr(a, "diagnostics")
    rs <- nm %in% rs_designs
    expect_identical(unique(d$ci_df_rule),
                     if (vb == "ci" && !rs) "satterthwaite" else "not_applicable", info = info)
    expect_identical(unique(d$slope_ci_df_rule),
                     if (vb == "ci" && rs) "hessian-satterthwaite" else "not_applicable", info = info)
    expect_identical(unique(d$pi_df_rule),
                     if (vb == "pi" && !rs) "francq-satterthwaite" else "not_applicable", info = info)
  }
})

test_that("B1 (b): containment arms use the rank-rule df / K - 1 and recompute from qt()", {
  ## the 0(a) rule on these fixtures: A - 1 = 5, A - 1 = 4, min(A, B) - 1 = 3, K - 1 = 17
  expected <- c(oneway = 5, nested = 4, crossed = 3, fixed_slope = 17)
  q <- stats::qt(0.975, 1:200)
  for (nm in ri_designs) {
    if (nm == "fixed_slope") skip_on_cran()   # CRAN runs the one-way, nested and crossed fits
    fx <- F_b1[[nm]]; fit <- fx$fit
    expect_identical(.ddf_containment(fit), expected[[nm]], info = nm)
    fxd <- .fixed(fit, fx$nd)
    s2T <- sum(as.data.frame(lme4::VarCorr(fit))$vcov)
    ci <- quiet_arm(ci_lmm(fit, newdata = fx$nd,
                           control = lmm_interval_control(ci_df = "containment")))
    pi <- quiet_arm(pi_lmm(fit, newdata = fx$nd,
                           control = lmm_interval_control(pi_df = "containment")))
    dc <- attr(ci, "diagnostics"); dp <- attr(pi, "diagnostics")
    expect_identical(dc$df, rep(expected[[nm]], nrow(ci)), info = nm)
    expect_identical(dp$df, rep(expected[[nm]], nrow(pi)), info = nm)
    expect_identical(unique(dc$ci_df_rule), "containment", info = nm)
    expect_identical(unique(dp$pi_df_rule), "containment", info = nm)
    tq <- stats::qt(0.975, expected[[nm]])
    se_ci <- unname(sqrt(fxd$var_fix))              # unadjusted l C11 l'
    se_pi <- unname(sqrt(fxd$var_fix + s2T))        # same PI variance V_F + sigma2_T
    expect_equal(ci$lower, ci$estimate - tq * se_ci, tolerance = 1e-10, info = nm)
    expect_equal(ci$upper, ci$estimate + tq * se_ci, tolerance = 1e-10, info = nm)
    expect_equal(pi$lower, pi$estimate - tq * se_pi, tolerance = 1e-10, info = nm)
    expect_equal(pi$upper, pi$estimate + tq * se_pi, tolerance = 1e-10, info = nm)
  }
  for (nm in rs_designs) {
    fx <- F_b1[[nm]]; fit <- fx$fit
    K <- nlevels(lme4::getME(fit, "flist")[[1]])
    ci <- quiet_arm(ci_lmm(fit, newdata = fx$nd,
                           control = lmm_interval_control(slope_ci_df = "k-minus-1")))
    d <- attr(ci, "diagnostics")
    expect_identical(d$df, rep(K - 1, nrow(ci)), info = nm)
    expect_identical(d$df_rule, rep("k-minus-1", nrow(ci)), info = nm)
    expect_identical(unique(d$slope_ci_df_rule), "k-minus-1", info = nm)
    L <- cbind(1, fx$nd$Days)
    se <- sqrt(rowSums((L %*% as.matrix(stats::vcov(fit))) * L))   # unadjusted
    expect_equal(d$se, se, tolerance = 1e-10, info = nm)
    tq <- stats::qt(0.975, K - 1)
    expect_equal(ci$lower, ci$estimate - tq * se, tolerance = 1e-10, info = nm)
    expect_equal(ci$upper, ci$estimate + tq * se, tolerance = 1e-10, info = nm)
  }
})

test_that("B1 (c): slope_ci_df = 'kenward-roger' on random-slope fits; phase-0 equalities (UN only)", {
  skip_on_cran()   # Kenward-Roger on 180-observation fits; the refusal test below runs the arm on CRAN
  t0 <- c(0, 5, 9, 20); nd <- data.frame(Days = t0)
  kr  <- lmm_interval_control(slope_ci_df = "kenward-roger")
  km1 <- lmm_interval_control(slope_ci_df = "k-minus-1")
  ## UN fit (balanced sleepstudy): KR df == K - 1 == 17 at every t0, SE ratio 1
  un <- F_b1$rs_un$fit
  a <- quiet_arm(ci_lmm(un, newdata = nd, control = kr))
  b <- quiet_arm(ci_lmm(un, newdata = nd, control = km1))
  da <- attr(a, "diagnostics"); db <- attr(b, "diagnostics")
  expect_pin(da$df, rep(17, 4), tight = 1e-10)
  expect_pin(da$se / db$se, rep(1, 4), tight = 1e-10)   # KR-adjusted / unadjusted
  expect_equal(c(a$lower, a$upper), c(b$lower, b$upper), tolerance = 1e-8)
  expect_identical(da$df_rule, rep("kenward-roger", 4))
  ## || fit: KR runs and is finite; regression pin (values reported in B1 step 0)
  ind <- quiet_arm(ci_lmm(F_b1$rs_ind$fit, newdata = nd, control = kr))
  di <- attr(ind, "diagnostics")$df
  expect_true(all(is.finite(di) & di >= 1))
  expect_true(all(abs(di - c(18.19, 24.65, 19.60, 17.04)) < 1e-2),
              info = paste(signif(di, 6), collapse = ", "))
  ## unbalanced subset: drop the last four days of six subjects
  ss <- lme4::sleepstudy
  ss <- ss[!(ss$Subject %in% c("308", "309", "310", "330", "331", "332") & ss$Days > 5), ]
  ub <- suppressWarnings(suppressMessages(
    lme4::lmer(Reaction ~ Days + (1 + Days | Subject), data = ss)))
  u <- quiet_arm(ci_lmm(ub, newdata = nd, control = kr))
  du <- attr(u, "diagnostics")$df
  expect_true(all(is.finite(du) & du >= 1))
  expect_true(all(is.finite(c(u$lower, u$upper))))
})

test_that("B1 (c'): a failed Kenward-Roger df on a random slope aborts; it never falls back", {
  ## A validation arm must not fall back to another df: step 13 would credit the
  ## fallback's coverage to Kenward-Roger. Force each failure mode of
  ## pbkrtest::Lb_ddf (error, NA, Inf, non-positive) and require the classed
  ## numerical error naming the arm.
  kr <- lmm_interval_control(slope_ci_df = "kenward-roger")
  nd <- data.frame(Days = 5)
  for (bad in list(function(...) stop("forced"), function(...) NA_real_,
                   function(...) Inf, function(...) 0, function(...) -3)) {
    local({
      testthat::local_mocked_bindings(Lb_ddf = bad, .package = "pbkrtest")
      expect_error(quiet_arm(ci_lmm(F_b1$rs_ind$fit, newdata = nd, control = kr)),
                   class = "reintervals_error_numerical",
                   regexp = "slope_ci_df = \"kenward-roger\"", fixed = FALSE)
    })
  }
  ## unmocked again: the arm runs (the mock did not leak)
  ok <- quiet_arm(ci_lmm(F_b1$rs_ind$fit, newdata = nd, control = kr))
  expect_true(is.finite(attr(ok, "diagnostics")$df))
})

test_that("B1 (d): a non-default arm is reported by its validation class, with one warning per session", {
  ## 1.0.0: class a (validated) -> class a, no condition; class b -> class b
  ## on the sides of its failing region; class c -> class c; a user-chosen
  ## arm of class b or c signals one reintervals_validation_warning per
  ## session per option and value (was: one warning per call)
  fx <- F_b1$oneway; fs <- F_b1$rs_un
  run <- function(expr) {
    ws <- list()
    out <- withCallingHandlers(expr, reintervals_validation_warning = function(w) {
      ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning") })
    list(class = unique(out$validation_class), n = length(ws), w = ws,
         notes = attr(out, "validation_notes"))
  }
  local_validation_notices()
  ## ci_df = "containment": class b (was unvalidated); once per session
  ctl <- lmm_interval_control(ci_df = "containment")
  r <- run(ci_lmm(fx$fit, newdata = fx$nd, control = ctl))
  expect_identical(r$class, "b"); expect_identical(r$n, 1L)
  expect_identical(class(r$w[[1]]), c("reintervals_validation_warning", "warning", "condition"))
  expect_identical(r$w[[1]]$option, "ci_df"); expect_identical(r$w[[1]]$value, "containment")
  expect_identical(r$w[[1]]$limitation, "ci_df:containment")
  ## the warning is the worst case in one line, the note the full list
  expect_match(conditionMessage(r$w[[1]]), quoted_worst("ci_df:containment", "two.sided"), fixed = TRUE)
  expect_length(r$notes, 1L)
  for (q in quoted_regions("ci_df:containment", "two.sided")) expect_match(r$notes, q, fixed = TRUE)
  r2 <- run(ci_lmm(fx$fit, newdata = fx$nd, control = ctl))
  expect_identical(r2$class, "b"); expect_identical(r2$n, 0L)
  expect_identical(r2$notes, r$notes)
  ## pi_df = "containment": class a (was unvalidated)
  r <- run(pi_lmm(fx$fit, newdata = fx$nd, control = lmm_interval_control(pi_df = "containment")))
  expect_identical(r$class, "a"); expect_identical(r$n, 0L); expect_length(r$notes, 0L)
  ## pi_df = "ratio-guard" outside [1.25, 1.5]: class c on every call, one
  ## warning per session
  rg <- lmm_interval_control(pi_df = "ratio-guard", pi_df_ratio = 2)
  r <- run(pi_lmm(fx$fit, newdata = fx$nd, control = rg))
  expect_identical(r$class, "c"); expect_identical(r$n, 1L)
  expect_match(conditionMessage(r$w[[1]]), "pi_df = \"ratio-guard\" with pi_df_ratio = 2 is class c (not validated)",
               fixed = TRUE)
  r <- run(pi_lmm(fx$fit, newdata = fx$nd, control = rg))
  expect_identical(r$class, "c"); expect_identical(r$n, 0L)
  .reset_validation_notices()
  expect_warning(pi_lmm(fx$fit, newdata = fx$nd, control = rg),
                 class = "reintervals_validation_warning")
  expect_no_warning(pi_lmm(fx$fit, newdata = fx$nd, control = rg))
  ## ... and inside it: class a
  r <- run(pi_lmm(fx$fit, newdata = fx$nd,
                  control = lmm_interval_control(pi_df = "ratio-guard", pi_df_ratio = 1.25)))
  expect_identical(r$class, "a"); expect_identical(r$n, 0L)
  ## defaults: class a, never a condition
  for (x in list(ci_lmm(fx$fit, newdata = fx$nd), pi_lmm(fx$fit, newdata = fx$nd),
                 ci_lmm(fs$fit, newdata = fs$nd)))
    expect_identical(unique(x$validation_class), "a")
  expect_no_warning(ci_lmm(fx$fit, newdata = fx$nd))
  expect_no_warning(pi_lmm(fx$fit, newdata = fx$nd))
  ## ci_df = "kenward-roger" on a random intercept: class b (was: no warning)
  r <- run(ci_lmm(fx$fit, newdata = fx$nd, control = lmm_interval_control(ci_df = "kenward-roger")))
  expect_identical(r$class, "b"); expect_identical(r$n, 1L)
  ## class b applies only to the sides where the study found a stratum below
  ## nominal: ci_df = "kenward-roger" passes one-sided lower in step 13b but
  ## not in step 13, so the lower side is class b too
  x <- ci_lmm(fx$fit, newdata = fx$nd, sides = "lower",
              control = lmm_interval_control(ci_df = "kenward-roger"))
  expect_identical(unique(x$validation_class), "b")
  expect_match(attr(x, "validation_notes"), "Lower one-sided", fixed = TRUE)
  skip_on_cran()   # the random-slope arms
  ## slope_ci_df = "hessian-satterthwaite" (the 0.2.0 default): class a
  r <- run(ci_lmm(fs$fit, newdata = fs$nd,
                  control = lmm_interval_control(slope_ci_df = "hessian-satterthwaite")))
  expect_identical(r$class, "a"); expect_identical(r$n, 0L)
  ## slope_ci_df = "kenward-roger": class a (was unvalidated)
  r <- run(ci_lmm(fs$fit, newdata = fs$nd, control = lmm_interval_control(slope_ci_df = "kenward-roger")))
  expect_identical(r$class, "a"); expect_identical(r$n, 0L)
})

test_that("B1 (e): an option where it does not apply is a no-op, recorded as not_applicable", {
  fs <- F_b1$rs_un; fx <- F_b1$oneway
  arms <- lmm_interval_control(ci_df = "containment", slope_ci_df = "k-minus-1",
                               pi_df = "containment")
  chk <- function(a, b, info) {
    expect_identical(c(a$lower, a$upper), c(b$lower, b$upper), info = info)
    expect_identical(attr(a, "diagnostics")$df, attr(b, "diagnostics")$df, info = info)
  }
  ## slope_ci_df on a random-intercept CI; ci_df on a random-slope CI
  expect_no_warning(a <- quiet(ci_lmm(fx$fit, newdata = fx$nd,
                    control = lmm_interval_control(slope_ci_df = "k-minus-1"))))
  chk(a, quiet(ci_lmm(fx$fit, newdata = fx$nd)), "ri CI")
  expect_identical(attr(a, "diagnostics")$slope_ci_df_rule, "not_applicable")
  skip_on_cran()   # the random-slope intervals
  expect_no_warning(a <- ci_lmm(fs$fit, newdata = fs$nd,
                                control = lmm_interval_control(ci_df = "containment")))
  chk(a, ci_lmm(fs$fit, newdata = fs$nd), "rs CI")
  ## non-default pi_df on a random-slope PI: same numbers, not_applicable, no
  ## warning of its own (only the 0.95 limitation of the default slope_pi_method)
  expect_no_warning(a <- expect_reml_limitation(pi_lmm(fs$fit, newdata = fs$nd,
                                control = lmm_interval_control(pi_df = "containment"))))
  chk(a, expect_reml_limitation(pi_lmm(fs$fit, newdata = fs$nd)), "rs PI")
  expect_identical(unique(attr(a, "diagnostics")$pi_df_rule), "not_applicable")
  ## every arm at once on the new-group mean (no df arm in B1) and on the PI of
  ## a random-slope model
  for (m in list(fx, fs)) {
    expect_no_warning(a <- quiet(new_group_mean_lmm(m$fit, newdata = m$nd, control = arms)))
    chk(a, quiet(new_group_mean_lmm(m$fit, newdata = m$nd)), "ngm")
    d <- attr(a, "diagnostics")
    expect_identical(unlist(lapply(d[c("ci_df_rule", "slope_ci_df_rule", "pi_df_rule")], unique),
                            use.names = FALSE), rep("not_applicable", 3))
  }
})

oq_pin_check("test-df-arms.R")
