# Gates of the claims register (data-raw/validation/claims_map.csv): each test
# asserts a behaviour that the documentation states (vignettes, README, NEWS,
# Rd, condition messages) and that no other test asserted. The register names
# these tests; data-raw/validation/make_claims.R checks that they exist.

lmer_q <- function(f, d, ...) suppressWarnings(suppressMessages(lme4::lmer(f, data = d, ...)))

## every condition of an expression: the value (or error), the warnings,
## and the validation notes and classes of the value; run with the
## validation-notice memory reset (restored afterwards)
caught <- function(expr) {
  old <- .validation_state$seen
  .reset_validation_notices()
  on.exit(.validation_state$seen <- old, add = TRUE)
  ws <- list()
  val <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws[[length(ws) + 1L]] <<- w
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  list(val = val, warn = ws,
       notes = if (inherits(val, "error")) NULL else attr(val, "validation_notes"),
       class = if (inherits(val, "error")) NULL else val$validation_class)
}
warn_ids <- function(r, class) {
  w <- Filter(function(x) inherits(x, class), r$warn)
  vapply(w, function(x) if (!is.null(x$limitation)) x$limitation else
    if (!is.null(x$option)) x$option else "", "")
}

fs_fit <- function(B, seed = 2) {
  d <- vfun_sim(B = B, times = c(0, 3, 6, 9, 12), s2_0 = 2, s2_1 = 0, s01 = 0,
                s2e = 0.7, seed = seed)
  lmer_q(y ~ time + (1 | batch), d)
}
sing_rs_fit <- function() {
  lc <- lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE)
  dn <- vfun_sim(B = 10, times = c(0, 3, 6, 9, 12, 18, 24), s2_0 = 2.0,
                 s2_1 = 1e-6, s01 = 0, s2e = 0.7, seed = 1)
  lmer_q(y ~ time + (1 | batch) + (0 + time | batch), dn, control = lc)
}
ss_rs <- function() lmer_q(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
ss_ri <- function() lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)

test_that("claims: lmm_interval_control() defaults to M = 20000 and returns the documented elements", {
  ctl <- lmm_interval_control()
  expect_identical(ctl$M, 20000L)
  expect_named(ctl, c("seed", "M", "ci_df", "slope_ci_df", "pi_df", "ngm_method",
                      "slope_ngm_method", "slope_pi_method", "gpq_two_sided",
                      "pi_df_ratio", "reroute", "ti_reroute_R", "ti_reroute_dfT"))
  ## the studies ran every GPQ unit at the default M
  cl <- reintervals:::.validation_evidence$classes
  expect_match(cl$evidence[cl$option == "M" & startsWith(cl$value, "below 20000")],
               "M = 20000", fixed = TRUE)
})

test_that("claims: pbkrtest is a hard dependency (Imports)", {
  imp <- utils::packageDescription("reintervals")$Imports
  expect_match(imp, "pbkrtest", fixed = TRUE)
})

test_that("claims: the default random-slope PI at 0.95 is class b (slope_pi_method:reml) on every random-slope fit, singular or not, silently; a random-intercept fit is not", {
  fs <- sing_rs_fit()
  skip_if_not(isTRUE(lme4::isSingular(fs)), "fixture fit is not singular here")
  fn <- ss_rs()
  expect_false(lme4::isSingular(fn))
  side_word <- c(two.sided = "Two-sided intervals", lower = "Lower one-sided limits",
                 upper = "Upper one-sided limits")
  s <- reintervals:::.validation_evidence$numbers$slope_pi_singular
  for (fit in list(list(m = fs, nd = data.frame(time = c(0, 6))),
                   list(m = fn, nd = data.frame(Days = 5)))) for (sd in names(side_word)) {
    if (identical(fit$m, fn)) skip_on_cran()   # CRAN runs the singular fit
    r <- caught(pi_lmm(fit$m, fit$nd, sides = sd))
    expect_false(inherits(r$val, "error"))
    ## a default: no validation warning, every row class b, one note
    expect_length(Filter(function(x) inherits(x, "reintervals_validation_warning"), r$warn), 0L)
    expect_identical(r$class, rep("b", nrow(fit$nd)))
    expect_length(r$notes, 1L)
    msg <- r$notes[[1]]
    expect_match(msg, paste0("The random-slope prediction interval at confidence 0.95 ",
                             "(slope_pi_method = \"reml\", the default) is class b (validated with limitations)"),
                 fixed = TRUE)
    ## the regions of the requested side, from the evidence
    reg <- quoted_regions("slope_pi_method:reml", sd)
    expect_gt(length(reg), 0L)
    for (x in reg) expect_match(msg, x, fixed = TRUE)
    expect_match(msg, side_word[[sd]], fixed = TRUE)
    for (o in setdiff(names(side_word), sd))
      expect_false(grepl(side_word[[o]], msg, fixed = TRUE))
    ## the step-13 coverage on singular fits, and the hybrid alternative
    x <- s[s$side == sd & s$below_nominal > 0, ]
    expect_match(msg, sprintf("singular fits: %.3f at nominal 0.95 in validation study 1", min(x$lo)),
                 fixed = TRUE)
    expect_match(msg, "slope_pi_method = \"hybrid\"", fixed = TRUE)
    expect_match(msg, "vignette(\"validation-summary\")", fixed = TRUE)
    expect_match(msg, "returned as computed", fixed = TRUE)
  }
  ## the interval is the same with the validation messages switched off
  r <- caught(pi_lmm(fn, data.frame(Days = 5)))
  withr::local_options(reintervals.validation_messages = FALSE)
  expect_identical(r$val, pi_lmm(fn, data.frame(Days = 5)))
  ## a random-intercept fit is class a
  r2 <- caught(pi_lmm(ss_ri(), data.frame(Days = 5), sides = "two.sided"))
  expect_identical(r2$class, "a")
  expect_length(r2$notes, 0L)
})

test_that("claims: the default new-group mean of a fixed-slope model is class b (ngm_method:package) up to the evidence's lot count and not above", {
  n_max <- as.integer(reintervals:::.warn_text_example("ngm_lots"))
  expect_true(is.finite(n_max) && n_max >= 3L)
  for (B in c(3L, n_max)) {
    r <- caught(new_group_mean_lmm(fs_fit(B), data.frame(time = 6)))
    expect_identical(r$class, "b")
    expect_length(r$warn, 0L)
    expect_length(r$notes, 1L)
    expect_match(r$notes, sprintf(paste0("fixed time slope and %d lots (ngm_method = \"package\", the ",
                                          "default) is class b (validated with limitations)"), B),
                 fixed = TRUE)
  }
  r <- caught(new_group_mean_lmm(fs_fit(n_max + 1L), data.frame(time = 6)))
  expect_identical(r$class, "a")
  expect_length(r$notes, 0L)
  ## the lot count is read per requested side (the side's own failing sizes)
  w <- reintervals:::.validation_evidence$warn
  w <- w[w$id == "ngm_method:package", ]
  f_max <- fs_fit(n_max)
  for (sd in c("two.sided", "lower", "upper")) {
    mx <- max(as.numeric(unlist(strsplit(w$sizes[w$side == sd], ","))))
    r <- caught(new_group_mean_lmm(f_max, data.frame(time = 6), sides = sd))
    expect_identical(r$class, if (n_max <= mx) "b" else "a")
    expect_length(r$notes, as.integer(n_max <= mx))
  }
  ## mbl_appendix_a (11 lots) is above the region: class a
  r <- caught(new_group_mean_lmm(lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a),
                                 data.frame(Month = 12)))
  expect_identical(r$class, "a")
  expect_length(r$notes, 0L)
  expect_identical(nlevels(factor(mbl_appendix_a$Lot)), 11L)
})

test_that("claims: a forced MLS engine is class b two-sided and class c one-sided, with one validation warning per session each", {
  f <- fit_52()
  r <- caught(ti_lmm(f, method = "ems-mls"))
  expect_identical(warn_ids(r, "reintervals_validation_warning"), "ti_forced:ems-mls")
  expect_identical(unique(r$class), "b")
  r <- caught(ti_lmm(lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a), data.frame(Month = 12),
                     method = "ems-mls"))
  expect_identical(warn_ids(r, "reintervals_validation_warning"), "ti_forced:ems-mls")
  for (s in c("lower", "upper")) {
    r <- caught(ti_lmm(f, method = "ems-mls", sides = s))
    expect_identical(warn_ids(r, "reintervals_validation_warning"), "method")
    expect_identical(unique(r$class), "c")
  }
  ## once per session per (option, value): a repeat call is silent, its class kept
  local_validation_notices()
  expect_warning(ti_lmm(f, method = "ems-mls", sides = "lower"), class = "reintervals_validation_warning")
  expect_no_warning(x <- ti_lmm(f, method = "ems-mls", sides = "lower"))
  expect_identical(unique(x$validation_class), "c")
})

test_that("claims: a random-slope model with more than one fixed effect is refused by all four verbs", {
  d <- lme4::sleepstudy
  d$x <- stats::rnorm(nrow(d))
  m <- lmer_q(Reaction ~ Days + x + (Days | Subject), d)
  nd <- data.frame(Days = 5, x = 0)
  for (v in list(ci_lmm, pi_lmm, ti_lmm, new_group_mean_lmm))
    expect_error(v(m, nd), class = "reintervals_error_unsupported",
                 regexp = "exactly one fixed covariate, a continuous one")
})

test_that("claims: a failed Kenward-Roger computation on a random-intercept fit is a classed error (default and kenward-roger)", {
  f <- fit_52()
  for (ctl in list(lmm_interval_control(), lmm_interval_control(ci_df = "kenward-roger"))) {
    for (bad in list(function(...) stop("forced"), function(...) NA_real_,
                     function(...) Inf, function(...) -1)) {
      local({
        testthat::local_mocked_bindings(Lb_ddf = bad, .package = "pbkrtest")
        expect_error(suppressWarnings(ci_lmm(f, control = ctl)),
                     class = "reintervals_error_numerical")
      })
    }
    local({
      testthat::local_mocked_bindings(vcovAdj = function(...) stop("forced"), .package = "pbkrtest")
      expect_error(suppressWarnings(ci_lmm(f, control = ctl)),
                   class = "reintervals_error_numerical")
    })
  }
  ## the message names the classes of the two alternatives, from the evidence
  cw <- c(reintervals:::.class_word("ci_df", "satterthwaite"),
          reintervals:::.class_word("ci_df", "containment"))
  words <- if (identical(cw[1], cw[2])) paste("both", cw[1]) else paste(paste(cw, collapse = " and "), "respectively")
  local({
    testthat::local_mocked_bindings(Lb_ddf = function(...) NA_real_, .package = "pbkrtest")
    expect_error(suppressWarnings(ci_lmm(f)), paste0("lmm_interval_control(ci_df = \"containment\") (", words, ")."),
                 fixed = TRUE, class = "reintervals_error_numerical")
  })
  expect_true(is.finite(ci_lmm(f)$upper))     # the mocks did not leak
})

test_that("claims: the construction column names the default constructions", {
  f <- fit_52()
  expect_identical(ci_lmm(f)$construction, "capped-kr")
  expect_identical(ci_lmm(ss_ri(), data.frame(Days = 5))$construction, "capped-kr:containment")
  expect_identical(suppressWarnings(pi_lmm(f))$construction, "capped:containment")
  expect_identical(ci_lmm(ss_rs(), data.frame(Days = 5))$construction, "k-minus-1")
  expect_identical(suppressWarnings(new_group_mean_lmm(f))$construction, "package:anova-single")
  expect_identical(ti_lmm(f)$construction, "anova-mls")
})

test_that("claims: ci_lmm() and pi_lmm() refuse a TI-only engine on a random-intercept fit", {
  f <- fit_52()
  for (m in c("anova-mls", "gpq")) {
    expect_error(ci_lmm(f, method = m), class = "reintervals_error_method")
    expect_error(suppressWarnings(pi_lmm(f, method = m)), class = "reintervals_error_method")
  }
})

test_that("claims: slope_ngm_method = 'gpq' rows report method and construction 'gpq'", {
  skip_on_cran()   # test-verify-slope-ngm-gpq.R runs the option on CRAN
  r <- caught(new_group_mean_lmm(ss_rs(), data.frame(Days = 5),
                                 control = lmm_interval_control(slope_ngm_method = "gpq", seed = 1)))
  expect_identical(r$val$method, "gpq")
  expect_identical(r$val$construction, "gpq")
})

test_that("claims: a factor time column and an out-of-range P are input errors", {
  expect_error(ti_lmm(ss_rs(), data.frame(Days = factor(5))), class = "reintervals_error_input")
  expect_error(suppressWarnings(new_group_mean_lmm(lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a),
                                                   data.frame(Month = factor(12)))),
               class = "reintervals_error_input")
  expect_error(ti_lmm(fit_52(), P = 1.2), class = "reintervals_error_input")
})

test_that("claims: anova-mls and ems-mls differ on unbalanced one-way data", {
  d <- lme4::Dyestuff[-c(1, 2, 8), ]
  m <- lmer_q(Yield ~ 1 + (1 | Batch), d)
  a <- ti_lmm(m, method = "anova-mls")
  e <- suppressWarnings(ti_lmm(m, method = "ems-mls"))
  expect_identical(a$method, "anova-mls")
  expect_false(isTRUE(all.equal(c(a$lower, a$upper), c(e$lower, e$upper))))
})

test_that("claims: every choice argument of lmm_interval_control() rejects an unknown value with reintervals_error_input", {
  ch <- c("ci_df", "slope_ci_df", "pi_df", "ngm_method", "slope_ngm_method",
          "slope_pi_method", "gpq_two_sided")
  for (a in ch) {
    expect_error(do.call(lmm_interval_control, stats::setNames(list("no-such-value"), a)),
                 class = "reintervals_error_input", regexp = a, fixed = TRUE)
  }
})

test_that("claims: on a single-observation fixed-slope design CI and PI use ems-mls and the TI anova-mls", {
  m <- lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a)
  nd <- data.frame(Month = 12)
  expect_identical(ci_lmm(m, nd)$method, "ems-mls")
  expect_identical(suppressWarnings(pi_lmm(m, nd))$method, "ems-mls")
  expect_identical(ti_lmm(m, nd)$method, "anova-mls")
})

test_that("claims: the CI construction ends in ':containment' exactly when diagnostics df_method is 'containment'", {
  fits <- list(fit_52(), ss_ri(), lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a))
  nds <- list(NULL, data.frame(Days = 5), data.frame(Month = 12))
  seen <- character(0)
  for (i in seq_along(fits)) {
    r <- if (is.null(nds[[i]])) ci_lmm(fits[[i]]) else ci_lmm(fits[[i]], nds[[i]])
    dm <- attr(r, "diagnostics")$df_method
    expect_identical(endsWith(r$construction, ":containment"), identical(dm, "containment"))
    seen <- c(seen, dm)
  }
  expect_true("containment" %in% seen)          # both branches are exercised
  expect_true(any(seen != "containment"))
})

test_that("claims: a crossed-with-interaction random intercept uses ems-mls for all four verbs", {
  m <- lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), build_44_data())
  for (v in list(ci_lmm, pi_lmm, ti_lmm, new_group_mean_lmm))
    expect_identical(suppressWarnings(v(m))$method, "ems-mls")
})

test_that("claims: the random-slope new-group mean needs two distinct time points per lot", {
  d <- lme4::sleepstudy
  d <- d[!(d$Subject == "308" & d$Days > 0), ]
  m <- lmer_q(Reaction ~ Days + (Days | Subject), d)
  expect_error(new_group_mean_lmm(m, data.frame(Days = 5)), class = "reintervals_error_time_points")
})

test_that("claims: a random slope on a non-time continuous covariate (negative, non-integer) runs on all four verbs", {
  d <- lme4::sleepstudy
  d$x <- (d$Days - 4.3) * 1.7
  m <- lmer_q(Reaction ~ x + (x | Subject), d)
  ctl <- lmm_interval_control(seed = 1, M = 2000)
  for (v in list(ci_lmm, pi_lmm, ti_lmm, new_group_mean_lmm)) {
    r <- suppressWarnings(v(m, data.frame(x = -1.2), control = ctl))
    expect_true(is.finite(r$lower) && is.finite(r$upper))
  }
})

test_that("claims: random-intercept new-group means report ngm_arm 'package' and W in the diagnostics by default", {
  fits <- list(fit_52(), lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), build_44_data()))
  for (m in fits) {
    dg <- attr(suppressWarnings(new_group_mean_lmm(m)), "diagnostics")
    expect_identical(dg$ngm_arm, "package")
    expect_true(is.finite(dg$W) && dg$W > 0)
    expect_true(is.finite(dg$df))
  }
  dg <- attr(suppressWarnings(new_group_mean_lmm(ss_ri(), data.frame(Days = 5))), "diagnostics")
  expect_identical(dg$ngm_arm, "package")
})

test_that("claims: slope_ngm_method 'reml' and 'broad-inference' rows carry method 'reml'", {
  skip_on_cran()   # numerical-Hessian intervals
  for (a in c("reml", "broad-inference"))
    expect_identical(suppressWarnings(new_group_mean_lmm(ss_rs(), data.frame(Days = 5),
      control = lmm_interval_control(slope_ngm_method = a)))$method, "reml")
})

test_that("claims: the package exports exactly the documented functions", {
  expect_setequal(getNamespaceExports("reintervals"),
                  c("ci_lmm", "pi_lmm", "ti_lmm", "new_group_mean_lmm", "lmm_predict",
                    "lmm_interval_control", "ti_anova_raw", "ti_gpq_raw"))
})

test_that("claims: the GPQ coverage sweep at M = 20000 lies in 0.944-0.955, at most 1.4 SE below 0.95", {
  f <- testthat::test_path("..", "..", "data-raw", "gpq_coverage_results.csv")
  skip_if_not(file.exists(f), "data-raw is not shipped")
  r <- utils::read.csv(f)
  hi <- r[r$M == 20000, ]
  expect_equal(nrow(hi), 5L)
  expect_printed(range(hi$coverage), c("0.944", "0.955"))
  expect_true(all((hi$coverage - 0.95) / hi$se > -1.4))
  expect_true(all(hi$N_sim == 3000) && all(hi$gamma == 0.95))
  expect_true(any(r$M == 4000 & r$coverage < 0.94))
})

test_that("claims: the evidence lists an unflagged random-slope GPQ two-sided group-mean failing region", {
  u <- .validation_evidence$numbers$unflagged
  g <- u[u$route == "gpq_rs:two_sided", ]
  expect_equal(nrow(g), 1L)
  expect_identical(g$target, "group_mean")
  expect_match(g$region, "10 lots, staggered schedule")
  expect_match(g$region, "near-zero slope variance")
})

test_that("claims: ti_lmm() takes a single over; the random-slope CI and reml PI accept a lot with one time point", {
  expect_error(ti_lmm(fit_52(), over = c("group_mean", "observation")))
  d <- lme4::sleepstudy
  d <- d[!(d$Subject == "308" & d$Days > 0), ]
  m <- lmer_q(Reaction ~ Days + (Days | Subject), d)
  for (v in list(ci_lmm, pi_lmm))
    expect_s3_class(suppressWarnings(v(m, data.frame(Days = 5))), "lmm_interval")
})

test_that("claims: the GPQ Monte-Carlo SE is in the diagnostics and not printed", {
  r <- suppressWarnings(ti_lmm(ss_rs(), data.frame(Days = 5),
                               control = lmm_interval_control(seed = 1, M = 2000)))
  dg <- attr(r, "diagnostics")
  expect_true(is.finite(dg$mc_se_lower) && is.finite(dg$mc_se_upper))
  out <- paste(utils::capture.output(print(r)), collapse = "\n")
  expect_false(grepl("mc_se", out))
  expect_false(any(grepl("mc_se", names(r))))
})

test_that("claims: numDeriv zero.tol is 1e-12 and the half-step guard triggers below about 1.8e-5 of the residual variance", {
  expect_identical(.nd_zero_tol, 1e-12)
  expect_true(.nd_unstable_psi(c(1.7e-5, 1), s = 1))
  expect_false(.nd_unstable_psi(c(1.9e-5, 1), s = 1))
  expect_true(.df_stable(10, 10 * (1 + 9e-4)))
  expect_false(.df_stable(10, 10 * (1 + 2e-3)))
})

test_that("claims: the vignettes have the sections NEWS lists", {
  v <- testthat::test_path("..", "..", "vignettes")
  skip_if_not(dir.exists(v), "vignette sources are not available")
  vs <- readLines(file.path(v, "validation-summary.Rmd"), warn = FALSE)
  h <- grep("^#+ [A-Z]", vs, value = TRUE)
  for (k in c("three studies", "efaults", "class", "imitations", "rrata", "pointwise"))
    expect_true(any(grepl(k, h)), info = k)
  expect_true(any(grepl("A method *passes*", vs, fixed = TRUE)))   # the decision rule
  e <- which(grepl("^#+ .*rrata", vs))
  nxt <- c(which(grepl("^#+ [A-Z]", vs)), length(vs) + 1L)
  blk <- vs[(e + 1L):(min(nxt[nxt > e]) - 1L)]
  expect_equal(sum(grepl("^[-*] ", blk)), 3L)
  ch <- paste(readLines(file.path(v, "choosing-an-interval.Rmd"), warn = FALSE), collapse = "\n")
  for (k in c("method = \"gpq\"", "reroute", "ti_anova_raw()", "ti_gpq_raw()", "forced"))
    expect_true(grepl(k, ch, fixed = TRUE), info = k)
})

test_that("claims: random-slope CI and PI rows report the random-intercept df fields as NA", {
  ci <- attr(suppressWarnings(ci_lmm(ss_rs(), data.frame(Days = 5))), "diagnostics")
  pi <- attr(suppressWarnings(pi_lmm(ss_rs(), data.frame(Days = 5))), "diagnostics")
  for (f in c("df_KR", "df_C", "ci_cap_binds")) expect_true(all(is.na(ci[[f]])), info = f)
  for (f in c("df_F", "df_C", "pi_guard_fired", "pi_cap_binds")) expect_true(all(is.na(pi[[f]])), info = f)
})

test_that("claims: 'hts' on a one-way model with two groups is a no-op (the default is computed)", {
  set.seed(2)
  d <- data.frame(g = factor(rep(1:2, each = 5)), y = rep(c(0, 3), each = 5) + rnorm(10))
  m <- lmer_q(y ~ 1 + (1 | g), d)
  r <- suppressWarnings(new_group_mean_lmm(m, control = lmm_interval_control(ngm_method = "hts")))
  expect_identical(attr(r, "diagnostics")$ngm_arm, "not_applicable")
  expect_equal(r[, c("lower", "upper")], suppressWarnings(new_group_mean_lmm(m))[, c("lower", "upper")])
})

test_that("claims: pi_df_ratio is ignored by the pi_df values other than ratio-guard", {
  for (a in c("capped", "containment", "francq-satterthwaite")) {
    x <- suppressWarnings(pi_lmm(fit_52(), control = lmm_interval_control(pi_df = a, pi_df_ratio = 1.1)))
    y <- suppressWarnings(pi_lmm(fit_52(), control = lmm_interval_control(pi_df = a, pi_df_ratio = 3)))
    expect_identical(x[, c("lower", "upper")], y[, c("lower", "upper")])
  }
})

test_that("claims: rerouted rows carry construction 'gpq-content'; with nothing rerouted the caller's stream is untouched", {
  fm <- lmer_q(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  nd <- data.frame(Days = c(0, 30))
  base <- suppressWarnings(ti_lmm(fm, nd))
  R <- attr(base, "diagnostics")$ti_R; dfT <- attr(base, "diagnostics")$ti_df_T[1]
  ctl <- lmm_interval_control(seed = 3, M = 2000, reroute = TRUE, ti_reroute_R = min(R), ti_reroute_dfT = dfT)
  x <- suppressWarnings(ti_lmm(fm, nd, control = ctl))
  rr <- attr(x, "diagnostics")$rerouted
  expect_true(any(rr))
  expect_identical(x$construction[rr], rep("gpq-content", sum(rr)))
  ## nothing rerouted, seed = NULL: the caller's RNG stream does not advance
  ctl0 <- lmm_interval_control(reroute = TRUE, ti_reroute_R = Inf)
  set.seed(9); invisible(suppressWarnings(ti_lmm(fm, nd, control = ctl0))); a <- stats::runif(1)
  set.seed(9); b <- stats::runif(1)
  expect_identical(a, b)
})

test_that("claims: fv-anova NGM ignores the random-effects structure (correlated and independent-slope fits agree)", {
  a <- suppressWarnings(new_group_mean_lmm(ss_rs(), data.frame(Days = c(2, 12))))
  b <- suppressWarnings(new_group_mean_lmm(lmer_q(Reaction ~ Days + (Days || Subject), lme4::sleepstudy),
                                           data.frame(Days = c(2, 12))))
  expect_identical(a$construction, rep("fv-anova", 2L))
  expect_equal(a[, c("estimate", "lower", "upper")], b[, c("estimate", "lower", "upper")], tolerance = 1e-10)
})

test_that("claims: fv-anova NGM and PI over-state the target variance by sigma^2 h(t0) in a balanced design (exact moments)", {
  skip_on_cran()   # 400000 simulated designs
  set.seed(7)
  K <- 6; tt <- c(0, 3, 6, 9, 12); t0 <- 12; nrep <- 400000
  vI <- 4; vS <- 0.04; s2 <- 1
  h <- 1 / length(tt) + (t0 - mean(tt))^2 / sum((tt - mean(tt))^2)
  VG <- vI + t0^2 * vS
  ## per-lot OLS fitted value at t0 = true lot mean at t0 + N(0, s2 h)
  fit <- matrix(rnorm(nrep * K, 0, sqrt(VG + s2 * h)), nrep)
  W <- apply(fit, 1, stats::var) * (1 + 1 / K)          # S_L^2 (1 + 1/K)
  target_ngm <- VG + (VG + s2 * h) / K                  # Var(mu_new(t0) - Ybar_fit)
  ## the excess is s2 h (0.6 here), not s2 h (1 + 1/K) (0.7); MC SE about 0.012
  expect_lt(abs(mean(W) - target_ngm - s2 * h), 0.04)
  ## PI: S2_E (unbiased for s2) on both sides, the same excess
  expect_lt(abs(mean(W) + s2 - (target_ngm + s2) - s2 * h), 0.04)
})

test_that("claims: one-sided new-group-mean limits use the same centre, W and df with t_{1-alpha}", {
  cases <- list(list(fit_52(), NULL, NULL),
                list(lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), build_44_data()), NULL, NULL),
                list(ss_ri(), data.frame(Days = 5), NULL),
                list(ss_rs(), data.frame(Days = 5), lmm_interval_control(slope_ngm_method = "reml")))
  for (cs in cases) {
    ctl <- if (is.null(cs[[3]])) lmm_interval_control() else cs[[3]]
    lo <- suppressWarnings(new_group_mean_lmm(cs[[1]], cs[[2]], sides = "lower", control = ctl))
    up <- suppressWarnings(new_group_mean_lmm(cs[[1]], cs[[2]], sides = "upper", control = ctl))
    dg <- attr(lo, "diagnostics")
    W <- if (!is.null(dg$W)) dg$W else dg$se^2
    q <- stats::qt(0.95, dg$df) * sqrt(W)
    expect_equal(lo$lower, lo$estimate - q, tolerance = 1e-10)
    expect_equal(up$upper, up$estimate + q, tolerance = 1e-10)
  }
})

test_that("claims: the gpq new-group-mean arm reports df = NA", {
  r <- suppressWarnings(new_group_mean_lmm(ss_rs(), data.frame(Days = 5),
         control = lmm_interval_control(slope_ngm_method = "gpq", seed = 1, M = 2000)))
  expect_true(is.na(attr(r, "diagnostics")$df))
})

test_that("claims: newdata = NULL uses the first model-frame row", {
  m <- ss_ri()
  a <- suppressWarnings(ci_lmm(m))
  b <- suppressWarnings(ci_lmm(m, newdata = stats::model.frame(m)[1, , drop = FALSE]))
  expect_equal(a[, c("estimate", "lower", "upper")], b[, c("estimate", "lower", "upper")])
})

test_that("claims: the random-slope boundary flag does not change the interval", {
  skip_on_cran()   # numerical-Hessian intervals
  nd <- data.frame(Days = 5)
  get <- function() suppressWarnings(list(ci_lmm(ss_rs(), nd), pi_lmm(ss_rs(), nd),
    new_group_mean_lmm(ss_rs(), nd, control = lmm_interval_control(slope_ngm_method = "reml"))))
  local_mocked_bindings(.vfun_is_boundary = function(...) TRUE)
  t1 <- get()
  local_mocked_bindings(.vfun_is_boundary = function(...) FALSE)
  t0 <- get()
  for (i in seq_along(t0)) {
    expect_true(all(t1[[i]]$boundary) && !any(t0[[i]]$boundary))
    expect_identical(t1[[i]][, c("lower", "upper", "method", "construction")],
                     t0[[i]][, c("lower", "upper", "method", "construction")])
  }
})

test_that("claims: df_fallback_reason on a singular random-slope fit: the reason on reml / hessian-satterthwaite rows, NA on the arms with no fallback", {
  skip_on_cran()   # test-rs-diagnostics.R checks the reasons on CRAN
  set.seed(3); d <- lme4::sleepstudy
  d$Reaction <- 250 + 10 * d$Days + rep(rnorm(18, 0, 20), each = 10) + rnorm(180, 0, 25)
  m <- lmer_q(Reaction ~ Days + (Days | Subject), d)
  skip_if_not(lme4::isSingular(m))
  nd <- data.frame(Days = 5)
  r <- function(v, ...) attr(suppressWarnings(v(m, nd, control = lmm_interval_control(seed = 1, M = 2000, ...))),
                             "diagnostics")$df_fallback_reason
  expect_identical(r(pi_lmm, slope_pi_method = "reml"), "singular fit: a variance component is estimated as zero")
  expect_identical(r(new_group_mean_lmm, slope_ngm_method = "reml"), "singular fit: a variance component is estimated as zero")
  expect_identical(r(ci_lmm, slope_ci_df = "hessian-satterthwaite"), "singular fit: a variance component is estimated as zero")
  for (x in list(r(pi_lmm, slope_pi_method = "fv-anova"), r(new_group_mean_lmm, slope_ngm_method = "fv-anova"),
                 r(new_group_mean_lmm, slope_ngm_method = "broad-inference"), r(new_group_mean_lmm, slope_ngm_method = "gpq"),
                 r(ci_lmm, slope_ci_df = "k-minus-1"), r(ci_lmm, slope_ci_df = "kenward-roger")))
    expect_true(is.na(x))
})

test_that("claims: grouping is oneway / nested / crossed / NA; a random slope with two grouping factors is refused", {
  expect_identical(attr(suppressWarnings(ci_lmm(fit_52())), "grouping"), "oneway")
  d <- lme4::sleepstudy; d$site <- factor(rep(1:3, length.out = nrow(d)))
  nest <- lmer_q(Reaction ~ 1 + (1 | site/Subject), d)
  expect_identical(attr(suppressWarnings(ci_lmm(nest)), "grouping"), "nested")
  cr <- lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), build_44_data())
  expect_identical(attr(suppressWarnings(ci_lmm(cr)), "grouping"), "crossed")
  expect_true(is.na(attr(suppressWarnings(ci_lmm(ss_rs(), data.frame(Days = 5))), "grouping")))
  m2 <- lmer_q(Reaction ~ Days + (Days | Subject) + (1 | site), d)
  expect_error(ci_lmm(m2, data.frame(Days = 5)), class = "reintervals_error_unsupported")
})

test_that("claims: the default random-intercept CI and PI do not signal a df fallback on a singular fit", {
  set.seed(1)
  m <- lmer_q(y ~ 1 + (1 | g), data.frame(g = factor(rep(1:6, each = 3)), y = rnorm(18)))
  skip_if_not(lme4::isSingular(m))
  w <- character()
  withCallingHandlers({ci_lmm(m); pi_lmm(m)}, warning = function(x) {
    w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") })
  expect_false("reintervals_warning_df_fallback" %in% w)
})

test_that("claims: lmm_predict is a plain function, not a predict() method", {
  ns <- asNamespace("reintervals")
  expect_false(any(grepl("^predict\\.", ls(ns, all.names = TRUE))))
  reg <- ls(get(".__S3MethodsTable__.", envir = ns))
  expect_false(any(startsWith(reg, "predict.")))
  expect_false(inherits(lmm_predict, "standardGeneric"))
})

test_that("claims: Hoffman-Kringle and ems-mls differ on unbalanced and on singular one-way data", {
  set.seed(4)
  ub <- data.frame(g = factor(rep(1:6, c(2, 3, 4, 2, 5, 3))))
  ub$y <- rnorm(6, 0, 2)[ub$g] + rnorm(nrow(ub))
  m <- lmer_q(y ~ 1 + (1 | g), ub)
  a <- suppressWarnings(ti_lmm(m)); b <- suppressWarnings(ti_lmm(m, method = "ems-mls"))
  expect_gt(abs(a$upper - b$upper), 1e-6)
  set.seed(1)
  s <- lmer_q(y ~ 1 + (1 | g), data.frame(g = factor(rep(1:6, each = 3)), y = rnorm(18)))
  skip_if_not(lme4::isSingular(s))
  a <- suppressWarnings(ti_lmm(s)); b <- suppressWarnings(ti_lmm(s, method = "ems-mls"))
  expect_gt(abs(a$upper - b$upper), 1e-6)
})

test_that("claims: the random-slope GPQ TI ignores the random-effects structure (correlated and independent-slope fits agree)", {
  ctl <- lmm_interval_control(seed = 1, M = 2000)
  a <- suppressWarnings(ti_lmm(ss_rs(), data.frame(Days = 5), control = ctl))
  b <- suppressWarnings(ti_lmm(lmer_q(Reaction ~ Days + (Days || Subject), lme4::sleepstudy), data.frame(Days = 5), control = ctl))
  expect_identical(a[, c("lower", "upper")], b[, c("lower", "upper")])
})

test_that("claims: evidence statements of ?ti_lmm and ?pi_lmm", {
  ev <- .validation_evidence
  ## random-intercept GPQ: content passes every observation-target unit; approx one-sided has no failing row
  co <- ev$numbers$gpq_content_obs
  expect_true(all(co$n_pass == co$n_units))
  w <- ev$warn
  expect_false(any(w$id == "gpq_ri:observation:approx" & w$side != "two.sided"))
  expect_true(all(grepl("fixed-slope", w$region[w$id == "gpq_ri:observation:approx"])))
  ## rule 5.5 validated no warning threshold; rule 5.3 (slope PI) no construction passes
  expect_false(any(ev$numbers$rule55$validated))
  cl <- ev$classes
  expect_false(any(cl$class[cl$option == "slope_pi_method"] == "a"))
  ## the forced engines: no two-sided unit passes
  expect_match(cl$evidence[cl$option == "method (ti_lmm)" & cl$value == "forced ems-mls"], "^validation study 2: 0/")
})

test_that("claims: raw engines: ti_anova_raw never calls lme4; design and construction columns", {
  d <- mbl_appendix_a
  local_mocked_bindings(lmer = function(...) stop("lme4 used"), VarCorr = function(...) stop("lme4 used"),
                        getME = function(...) stop("lme4 used"), .package = "lme4")
  r <- ti_anova_raw(d$Y, d$Month, d$Lot, t0 = 12)
  expect_identical(r$design, "random_intercept_fixed_slope")
  expect_identical(r$type, "ti")
  expect_true(all(c("df", "n_E", "U", "Vhat_Y", "C1", "C2", "beta_hat") %in% names(attr(r, "diagnostics"))))
  r0 <- ti_anova_raw(hk_assay$conc, NULL, hk_assay$run)
  expect_identical(r0$design, "random_intercept")
})

test_that("claims: ti_gpq_raw returns method 'gpq', a construction and design 'random_slope_correlated'", {
  s <- lme4::sleepstudy
  r <- suppressWarnings(ti_gpq_raw(s$Reaction, s$Days, s$Subject, t0 = 5, control = lmm_interval_control(seed = 1, M = 2000)))
  expect_identical(r$method, "gpq")
  expect_identical(r$design, "random_slope_correlated")
  expect_true(r$construction %in% c("gpq-approx", "gpq-content"))
})

test_that("claims: the shipped datasets have the documented shape and values", {
  expect_identical(dim(mbl_appendix_a), c(26L, 3L))
  expect_identical(as.vector(table(mbl_appendix_a$Lot)), c(6L, 5L, 2L, 5L, 2L, rep(1L, 6)))
  expect_identical(sort(unique(mbl_appendix_a$Lot)), LETTERS[1:11])
  expect_identical(dim(hk_assay), c(18L, 3L))
  expect_identical(nlevels(hk_assay$run), 6L)
  expect_identical(sort(unique(hk_assay$replicate)), 1:3)
  o <- oliva_hauser_dgp
  expect_identical(c(o$beta0, o$beta1, o$s2e, o$kappa, o$t0), c(100, -0.03, 1, 1, 20))
  expect_equal(o$tau2_at_t0, 8.439388, tolerance = 1e-7)
})

test_that("claims: generated message wording follows the evidence", {
  expect_identical(.ratio_guard_range_text(), "1.25 to 1.5")
  co <- .validation_evidence$numbers$gpq_content_obs
  expect_identical(grepl("every", .content_obs_text()), all(co$n_pass == co$n_units))
  expect_identical(.rule54_text() == "no switching threshold met the validation criteria",
                   !any(tapply(.validation_evidence$numbers$rule54$PASS, .validation_evidence$numbers$rule54$dfT, all)))
  expect_identical(.validation_evidence$meta$design$M, 20000)
  expect_identical(eval(formals(lmm_interval_control)$M), 20000L)
  ## warnings point to the summary vignette, which has the sections the messages name
  v <- testthat::test_path("..", "..", "vignettes", "validation-summary.Rmd")
  skip_if_not(file.exists(v))
  expect_true(any(grepl("^#+ Where low coverage cannot be detected from the data", readLines(v, warn = FALSE))))
})

test_that("claims: limitation and not-validated notes carry their stated text", {
  ## the validation notes of a call (its warnings muffled)
  w <- function(expr) attr(suppressWarnings(expr, classes = "reintervals_validation_warning"),
                           "validation_notes")
  m <- w(pi_lmm(fit_52(), control = lmm_interval_control(pi_df = "ratio-guard", pi_df_ratio = 2)))
  expect_true(any(grepl("is class c (not validated)", m, fixed = TRUE) &
                  grepl("the validation studies support ratios from 1.25 to 1.5", m, fixed = TRUE)))
  ## the forced ems-mls tail on a single-observation fixed-slope design
  d <- mbl_appendix_a
  fm <- lmer_q(Y ~ Month + (1 | Lot), d)
  m <- paste(w(ti_lmm(fm, data.frame(Month = 12), method = "ems-mls")), collapse = " ")
  fe <- .validation_evidence$numbers$forced_ems_stag
  expect_match(m, "With staggered entry or lots with a single observation, the designs where \"auto\" uses", fixed = TRUE)
  expect_match(m, .worst_by_group(fe$lo, fe$levels, word = ""), fixed = TRUE)
  ## every limitation note ends by pointing to the summary vignette
  lim <- w(ci_lmm(fit_52(), control = lmm_interval_control(ci_df = "kenward-roger")))
  expect_true(length(lim) > 0 && all(grepl("vignette(\"validation-summary\")", lim, fixed = TRUE)))
})

test_that("claims: internal guard messages are classed errors and warnings", {
  ## GPQ data preparation
  expect_error(.gpq_prepare(rnorm(4), c(0, 1, 2, 3), rep(1, 4)), "needs at least 2 lots", class = "reintervals_error_groups")
  expect_error(.gpq_prepare(rnorm(9), c(0, 1e-15, 1e-15, 0, 1, 2, 0, 1, 2), rep(1:3, each = 3)), "too close to tell apart numerically",
               class = "reintervals_error_time_points")
  expect_error(.gpq_prepare_ri(rnorm(4), matrix(0, 4, 0), rep(1, 4)), "needs at least 2 lots", class = "reintervals_error_groups")
  y0 <- rep(c(1, 5, 9), each = 3)
  expect_warning(.gpq_prepare_ri(y0, matrix(0, 9, 0), rep(1:3, each = 3)), "estimated as zero",
                 class = "reintervals_warning_limitation")
  ## fv-anova
  expect_error(.lotline(rnorm(4), c(0, 1, 2, 3), rep(1, 4), t0 = 1), "needs at least 2 lots", class = "reintervals_error_groups")
  tt <- rep(0:3, 3); yy <- 10 + 2 * tt + rep(c(-0.1, 0.1, 0, 0.05), 3)
  expect_error(.ngm_fv_anova(yy, tt, rep(1:3, each = 4), t0s = 2), "the between-lot variance is zero there",
               class = "reintervals_error_numerical")
  ## the new-group-mean W guard: identical group means
  dd <- data.frame(g = factor(rep(1:4, each = 3)), y = rep(c(-1, 0, 1), 4))
  mm <- lmer_q(y ~ 1 + (1 | g), dd)
  expect_error(new_group_mean_lmm(mm, control = lmm_interval_control(ngm_method = "classical")),
               "estimated variance of a new group mean is zero", class = "reintervals_error_numerical")
  expect_error(new_group_mean_lmm(mm), "estimated variance of a new group mean is zero", class = "reintervals_error_numerical")
  ## raw ANOVA: no residual df
  expect_error(ti_anova_raw(c(1, 2, 3), c(0, 1, 0), c(1, 1, 2), t0 = 1), "too few observations within lots",
               class = "reintervals_error_residual_df")
  ## constructors and extraction
  expect_error(re_components(components = c(run = 1, Residual = 1), dfs = c(ci = 5, pi = 10), mean = 1,
                             var_mean = 0.1, design = 1), "`design` must be a single character string",
               fixed = TRUE, class = "reintervals_error_input")
  expect_error(ci_mean(re_components(components = c(run = 1, Residual = 1), dfs = c(pi = 10), mean = 1,
                                     var_mean = 0.1)), "Build `comp` with vc_extract(), which supplies it",
               fixed = TRUE, class = "reintervals_error_input")
  expect_error(vc_extract(1), "`model` must be a linear mixed model fitted with lme4::lmer()", fixed = TRUE, class = "reintervals_error_input")
  expect_error(vfun_components(type = "M1", phi = c(s2_0 = 0.5, s2e = 0.5), mean = 100, var_mean = 0.05,
                               V_G = 0.5, V_T = 1, dfs = c(F = 5, T = 7), t0 = 12, cov = matrix(NA_real_, 2, 2)),
               "entries must be finite", class = "reintervals_error_input")
  d <- lme4::sleepstudy; d$site <- factor(rep(1:3, length.out = nrow(d)))
  expect_error(vfun_extract(lmer_q(Reaction ~ Days + (Days | Subject) + (1 | site), d), t0 = 5),
               "need a single grouping factor", class = "reintervals_error_unsupported")
  expect_error(.solve_k_observable(matrix(c(1, 1, 1, 1), 2, 2)), "have no unique solution",
               class = "reintervals_error_numerical")
  syn <- ems_synthesis(build_44_counts(), "crossed")
  expect_error(ems_list_from_synthesis(syn, c(A = 1)), "has no value for: ", class = "reintervals_error_input")
  ## the guard after the design check, reached by mocking the decomposition away
  local_mocked_bindings(.design_components_fit = function(...) list(ems = NULL))
  nest <- lmer_q(Reaction ~ 1 + (1 | site/Subject), d)
  expect_error(new_group_mean_lmm(nest), "is not available for this design", class = "reintervals_error_design")
})

test_that("claims: DESCRIPTION, NEWS and cran-comments name the same version", {
  root <- testthat::test_path("..", "..")
  news <- file.path(root, "NEWS.md"); cc <- file.path(root, "cran-comments.md")
  skip_if_not(file.exists(news) && file.exists(cc), "NEWS.md / cran-comments.md are not available")
  ver <- as.character(utils::packageVersion("reintervals"))
  expect_identical(readLines(news, warn = FALSE)[1], paste("# reintervals", ver))
  expect_true(any(grepl(paste0("reintervals 0.2.0 (on CRAN) to ", ver), readLines(cc, warn = FALSE), fixed = TRUE)))
})

test_that("claims: the README installs the package from CRAN and the development version from the repository of DESCRIPTION", {
  readme <- testthat::test_path("..", "..", "README.Rmd")
  skip_if_not(file.exists(readme), "README.Rmd is not available")
  r <- readLines(readme, warn = FALSE)
  expect_true("install.packages(\"reintervals\")" %in% r)
  repo <- sub("^https://github.com/", "", utils::packageDescription("reintervals")$URL)
  expect_true(any(grepl(paste0("remotes::install_github(\"", repo, "\")"), r, fixed = TRUE)))
})

test_that("claims: the validation summary states the recorded environment of the tight-tolerance tests", {
  v <- testthat::test_path("..", "..", "vignettes", "validation-summary.Rmd")
  skip_if_not(file.exists(v), "vignette sources are not available")
  vs <- gsub("[[:space:]]+", " ", paste(readLines(v, warn = FALSE), collapse = " "))
  e <- read.dcf(testthat::test_path("oq-environment.dcf"))[1, ]
  expect_identical(unname(e[c("OS.family", "arch", "BLAS")]), c("Darwin", "aarch64", "reference"))
  expect_true(grepl(paste0("R ", e[["R"]], " on macOS (Apple silicon) with the reference BLAS, lme4 ", e[["lme4"]],
                           ", pbkrtest ", e[["pbkrtest"]], ", Matrix ", e[["Matrix"]], ", nloptr ", e[["nloptr"]],
                           " and numDeriv ", e[["numDeriv"]], "."), vs, fixed = TRUE))
})

test_that("claims: NEWS states the OQ re-qualification that the dcf and the fixture change log record", {
  news <- testthat::test_path("..", "..", "NEWS.md")
  skip_if_not(file.exists(news), "NEWS.md is not available")
  nw <- gsub("[[:space:]]+", " ", paste(readLines(news, warn = FALSE), collapse = " "))
  e <- read.dcf(testthat::test_path("oq-environment.dcf"))[1, ]
  expect_true(grepl(paste0("the OQ tier was re-qualified on R ", e[["R"]], "** (Matrix ", e[["Matrix"]], ";"),
                    nw, fixed = TRUE))
  ## the run: its entry in the change log, dated as the dcf, with the same
  ## counts and the same largest difference as NEWS
  cl <- readLines(testthat::test_path("fixtures", "CHANGELOG.md"), warn = FALSE)
  cl <- grep(paste0("- ", e[["Recorded"]], " | `tests/testthat/oq-environment.dcf`"), cl, fixed = TRUE, value = TRUE)
  expect_length(cl, 1L)
  expect_true(grepl("14 files, 225 pins (628 values), 0 failures; largest relative difference 2.9e-3 against a pin tolerance of 1e-2",
                    cl, fixed = TRUE))
  expect_true(grepl("All 225 pinned values were reproduced within their tolerances; the largest relative difference was 2.9e-3,",
                    nw, fixed = TRUE))
})

## the three fits of the section "Which interval answers which question?" of
## vignette choosing-an-interval
which_fits <- function() list(
  fs = lmer_q(Y ~ Month + (1 | Lot), mbl_appendix_a),
  rs = lmer_q(assay ~ month + (month | lot), stability_rs),
  hk = lmer_q(conc ~ 1 + (1 | run), hk_assay))
S3 <- c("two.sided", "lower", "upper")

test_that("claims: the examples of 'Which interval answers which question?' are silent and have the stated classes", {
  f <- which_fits(); m12 <- data.frame(Month = 12); r12 <- data.frame(month = 12); r24 <- data.frame(month = 24)
  gpq <- lmm_interval_control(seed = 1)
  silent <- function(expr) { r <- NULL; expect_no_message(expect_no_warning(r <- expr)); r }
  local_validation_notices()
  expect_equal(r24$month, max(stability_rs$month))              # the last observed month
  ci  <- silent(ci_lmm(f$rs, r24, sides = "lower"))
  ngm <- silent(new_group_mean_lmm(f$rs, r24, sides = "lower"))
  expect_identical(c(ci$validation_class, ngm$validation_class), c("a", "a"))
  expect_lt(ngm$lower, ci$lower)                                # lower: between-lot variation
  ti <- silent(ti_lmm(f$fs, m12, P = 0.99, sides = c("two.sided", "lower")))
  expect_identical(ti$validation_class, c("b", "a"))
  expect_match(attr(ti, "validation_notes"), "the data cannot reveal", fixed = TRUE)
  tc <- silent(ti_lmm(f$fs, m12, P = 0.99, method = "gpq",
                      control = lmm_interval_control(seed = 1, gpq_two_sided = "content")))
  expect_identical(tc$validation_class, "a")
  trs <- silent(ti_lmm(f$rs, r12, P = 0.95, sides = S3, control = gpq))
  expect_identical(trs$validation_class, c("a", "a", "b"))
  p1 <- silent(pi_lmm(f$fs, m12)); p2 <- silent(pi_lmm(f$rs, r12))
  expect_identical(c(p1$validation_class, p2$validation_class), c("a", "b"))
  n1 <- silent(new_group_mean_lmm(f$fs, m12)); n2 <- silent(new_group_mean_lmm(f$rs, r12))
  expect_identical(c(n1$validation_class, n2$validation_class), c("a", "a"))
  p3 <- silent(pi_lmm(f$hk)); t3 <- silent(ti_lmm(f$hk, P = 0.90))
  expect_identical(c(p3$validation_class, t3$validation_class), c("a", "a"))
})

test_that("claims: a tolerance interval widens with P and confidence, and is wider than the prediction interval at level P", {
  f <- which_fits(); m12 <- data.frame(Month = 12)
  w <- function(x) x$upper - x$lower
  expect_lt(w(ti_lmm(f$fs, m12, P = 0.95)), w(ti_lmm(f$fs, m12, P = 0.99)))
  expect_lt(w(ti_lmm(f$fs, m12, P = 0.95, level = 0.90)), w(ti_lmm(f$fs, m12, P = 0.95, level = 0.95)))
  expect_lt(w(pi_lmm(f$fs, m12)), w(ti_lmm(f$fs, m12, P = 0.99)))
  expect_lt(w(pi_lmm(f$hk, level = 0.90)), w(ti_lmm(f$hk, P = 0.90)))
})

test_that("claims: a group-mean tolerance interval is class b at 0.95 on every model that has it; at 0.90 only the two-sided random-slope one is class a", {
  f <- which_fits(); ctl <- lmm_interval_control(seed = 1)
  k <- function(m, nd, P, level, method)
    caught(ti_lmm(m, nd, P = P, level = level, over = "group_mean", method = method,
                  sides = S3, control = ctl))$class
  tp <- .validation_evidence$tested_pairs                       # the studied pairs
  expect_setequal(tp$level, c(0.90, 0.95))
  expect_error(ti_lmm(f$fs, data.frame(Month = 12), over = "group_mean"),
               class = "reintervals_error")
  skip_on_cran()   # GPQ calls at every pair
  for (i in seq_len(nrow(tp))) {
    P <- tp$P[i]; level <- tp$level[i]
    expect_identical(k(f$rs, data.frame(month = 12), P, level, "auto"),
                     if (level == 0.90) c("a", "b", "b") else rep("b", 3))
    expect_identical(k(f$fs, data.frame(Month = 12), P, level, "gpq"), rep("b", 3))
    expect_identical(k(f$hk, NULL, P, level, "gpq"), rep("b", 3))
  }
})

test_that("claims: a prediction interval at level 0.667 is class c", {
  r <- caught(suppressMessages(pi_lmm(which_fits()$hk, level = 0.667)))
  expect_identical(r$class, "c")
  expect_match(r$notes, "was not checked by simulation at confidence 0.667", fixed = TRUE)
})

test_that("claims: a tolerance interval at P = 0.667 is class c, with one message per session", {
  local_validation_notices()
  hk <- which_fits()$hk
  expect_message(r <- ti_lmm(hk, P = 0.667), "was not studied", class = "reintervals_validation_message")
  expect_no_message(ti_lmm(hk, P = 0.667))
  expect_identical(r$validation_class, "c")
})

## the shelf-life calculation of vignette choosing-an-interval, run from its source
test_that("claims: the shelf lives of the vignette are where the lower bounds cross the criterion, inside the observed months", {
  v <- testthat::test_path("..", "..", "vignettes", "choosing-an-interval.Rmd")
  skip_if_not(file.exists(v), "vignette sources are not available")
  l <- readLines(v, warn = FALSE)
  i <- which(l == "```{r which-shelf}"); expect_length(i, 1L)
  j <- min(which(l == "```" & seq_along(l) > i))
  env <- new.env(parent = environment())
  env$fit_rs <- which_fits()$rs
  expect_no_message(expect_no_warning(
    out <- eval(parse(text = l[(i + 1L):(j - 1L)], keep.source = FALSE), env)))
  shelf <- env$shelf; crit <- env$criterion
  expect_named(shelf, c("process_mean", "future_lot"))
  expect_equal(out, floor(shelf))
  expect_true(all(shelf > min(stability_rs$month) & shelf < max(stability_rs$month)))
  expect_lt(out[["future_lot"]], out[["process_mean"]])
  low <- function(f, m) f(env$fit_rs, data.frame(month = m), sides = "lower")$lower
  grid <- seq(0, 24, by = 0.25)
  for (k in names(shelf)) {
    f <- if (k == "process_mean") ci_lmm else new_group_mean_lmm
    expect_equal(low(f, shelf[[k]]), crit, tolerance = 1e-5)
    ## the only crossing: the bound is above the criterion before it and below after it
    expect_identical(low(f, grid) >= crit, grid <= shelf[[k]])
    ## the rounded month meets the criterion and the next one does not
    expect_gte(low(f, out[[k]]), crit)
    expect_lt(low(f, out[[k]] + 1), crit)
  }
})

test_that("claims: the published interval at content 0.667 and confidence 0.90 is reproduced and class c", {
  r <- caught(suppressMessages(ti_lmm(which_fits()$hk, P = 0.667, level = 0.90)))
  expect_identical(sprintf("%.3f", c(r$val$lower, r$val$upper)), c("0.914", "1.046"))
  expect_identical(r$class, "c")
})

test_that("claims: the covariate of a random-intercept model: constant within groups or a two-level factor is studied, a three-level factor is class c", {
  set.seed(4)
  d <- data.frame(g = factor(rep(1:8, each = 6)), f2 = factor(rep(c("a", "b"), 24)),
                  f3 = factor(rep(c("a", "b", "c"), 16)))
  d$z <- c(3, 8, 1, 6, 2, 9, 4, 7)[d$g]
  d$h2 <- factor(ifelse(as.integer(d$g) %% 2 == 0, "u", "v"))   # two levels, constant within groups
  d$y <- 10 + rnorm(8)[d$g] + rnorm(48)
  run <- function(x) {
    m <- lmer_q(stats::reformulate(c(x, "(1 | g)"), "y"), d)
    nd <- d[1, x, drop = FALSE]
    lapply(list(ci_lmm, pi_lmm, new_group_mean_lmm, ti_lmm), function(f) caught(f(m, nd)))
  }
  design_warn <- function(r) any(vapply(r$warn, inherits, TRUE, "reintervals_design_warning"))
  for (x in c("z", "f2", "h2")) for (r in run(x)) {
    expect_false(design_warn(r), info = x); expect_true(r$class %in% c("a", "b"), info = x)
  }
  for (r in run("f3")) { expect_true(design_warn(r)); expect_identical(r$class, "c") }
})
