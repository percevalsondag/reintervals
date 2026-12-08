# =============================================================================
# data-raw/validation/pin_convergence_premise.R
#
# Evidence for rule 1 of tests/testthat/helper-tolerance.R: how well the REML
# optimum of the test fixtures is determined.
#   (a) default versus tight convergence (lme4's default nloptwrap settings
#       against TIGHT_OPTCTRL of tests/testthat/helper-convergence.R): how far
#       the default stopping point is from the optimum;
#   (b) tight nloptwrap versus tight bobyqa: how well the optimum itself is
#       determined, independently of the optimizer;
#   (c) on the rs_un fixture, the pinned quantities (CI / PI / new-group-mean
#       df and limits at Days = 0, 5, 12) under the two tight optimizers.
# The fixtures are taken from the test files (ngm_arm_fits() in
# tests/testthat/test-ngm-arms.R: nested, crossed and rs_un).
# Writes data-raw/validation/out/pin_convergence_premise.md. Run from the
# package root with the package's dependencies installed.
# =============================================================================

if (!file.exists("DESCRIPTION")) stop("run from the package root")
suppressMessages(pkgload::load_all(quiet = TRUE, helpers = FALSE))

## the fixtures and the tight settings, from the test files
src <- parse("tests/testthat/test-ngm-arms.R", keep.source = FALSE)
fx_def <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                   identical(e[[2]], as.name("ngm_arm_fits")), as.list(src))
stopifnot(length(fx_def) == 1L)
eval(fx_def[[1]])
hc <- parse("tests/testthat/helper-convergence.R", keep.source = FALSE)
tight_def <- Filter(function(e) is.call(e) && identical(e[[2]], as.name("TIGHT_OPTCTRL")), as.list(hc))
stopifnot(length(tight_def) == 1L)
eval(tight_def[[1]])

ctl <- function(...) lme4::lmerControl(check.conv.singular = "ignore", calc.derivs = FALSE, ...)
ctl_default <- ctl()
ctl_tight <- ctl(optimizer = "nloptwrap", optCtrl = TIGHT_OPTCTRL)
ctl_bobyqa <- ctl(optimizer = "bobyqa", optCtrl = list(rhobeg = 0.2, rhoend = 1e-12, maxfun = 100000L))
refit <- function(fm, control) {
  suppressWarnings(suppressMessages(lme4::lmer(formula(fm), data = model.frame(fm), control = control)))
}
rel <- function(a, b) max(abs(a / b - 1))

fs <- ngm_arm_fits()
rows <- list(); comp <- list()
for (nm in c("nested", "crossed", "rs_un")) {
  f0 <- fs[[nm]]$fit
  d <- refit(f0, ctl_default); t <- refit(f0, ctl_tight); b <- refit(f0, ctl_bobyqa)
  th_d <- lme4::getME(d, "theta"); th_t <- lme4::getME(t, "theta"); th_b <- lme4::getME(b, "theta")
  rows[[nm]] <- data.frame(
    fixture = nm,
    theta_tight_vs_bobyqa = rel(th_t, th_b),
    reml_tight_minus_bobyqa = lme4::REMLcrit(t) - lme4::REMLcrit(b),
    theta_default_vs_tight = rel(th_d, th_t),
    reml_default_minus_tight = lme4::REMLcrit(d) - lme4::REMLcrit(t))
  comp[[nm]] <- data.frame(fixture = nm, component = seq_along(th_t), theta = th_t,
                           tight_vs_bobyqa = abs(th_t / th_b - 1), default_vs_tight = abs(th_d / th_t - 1),
                           determinacy_1e12 = NA_real_)
  if (nm == "rs_un") {
    ## the REML curvature: the theta change a criterion change of 1e-12 allows
    dev <- lme4::lmer(formula(f0), data = model.frame(f0), devFunOnly = TRUE)
    H <- numDeriv::hessian(dev, th_t)
    comp[[nm]]$determinacy_1e12 <- sqrt(2e-12 / diag(H)) / abs(th_t)
    ## the pinned quantities under the two tight optimizers
    nd <- fs[[nm]]$nd; sides <- c("two.sided", "lower", "upper")
    pq <- lapply(c("ci_lmm", "pi_lmm", "new_group_mean_lmm"), function(v) {
      f <- get(v)
      x <- suppressWarnings(f(t, nd, sides = sides)); y <- suppressWarnings(f(b, nd, sides = sides))
      hw <- ifelse(is.finite(x$upper - x$lower), (x$upper - x$lower) / 2,
                   abs(ifelse(is.finite(x$upper), x$upper, x$lower) - x$estimate))
      lim <- c(abs(x$lower - y$lower) / hw, abs(x$upper - y$upper) / hw)
      data.frame(verb = v, df_rel = max(abs(attr(x, "diagnostics")$df / attr(y, "diagnostics")$df - 1)),
                 limits_halfwidth = max(lim[is.finite(lim)]))
    })
    pinned <- do.call(rbind, pq)
  }
}
tab <- do.call(rbind, rows); cmp <- do.call(rbind, comp)

## (d) default versus tight convergence on the interval limits, every fixture
## of ngm_arm_fits(), CI / PI / new-group mean, two-sided and one-sided: the
## limit shift as a fraction of the interval's half-width (the documentation
## sentence of ?reintervals-models, "Optimizer convergence")
hw_of <- function(x) {
  two <- is.finite(x$lower) & is.finite(x$upper)
  lim <- ifelse(is.finite(x$upper), x$upper, x$lower)
  ifelse(two, (x$upper - x$lower) / 2, abs(lim - x$estimate))
}
lim_rows <- list()
for (nm in names(fs)) {
  f0 <- fs[[nm]]$fit; nd <- fs[[nm]]$nd
  d <- refit(f0, ctl_default); t <- refit(f0, ctl_tight)
  for (v in c("ci_lmm", "pi_lmm", "new_group_mean_lmm")) {
    f <- get(v)
    x <- tryCatch(suppressWarnings(f(d, nd, sides = c("two.sided", "lower", "upper"))), error = function(e) NULL)
    y <- tryCatch(suppressWarnings(f(t, nd, sides = c("two.sided", "lower", "upper"))), error = function(e) NULL)
    if (is.null(x) || is.null(y)) next
    hw <- hw_of(y)
    sh <- c(abs(x$lower - y$lower) / hw, abs(x$upper - y$upper) / hw)
    lim_rows[[length(lim_rows) + 1L]] <- data.frame(fixture = nm, verb = v,
                                                    limit_shift_halfwidth = max(sh[is.finite(sh)]))
  }
}
lims <- do.call(rbind, lim_rows)
worst <- max(pinned$df_rel, pinned$limits_halfwidth)
margin <- 1e-4 / worst

e <- function(x) formatC(x, format = "e", digits = 1)
md <- function(d) {
  d[] <- lapply(d, function(z) if (is.numeric(z) && !all(z == round(z), na.rm = TRUE)) ifelse(is.na(z), "", e(z)) else z)
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
}
cmp$theta <- formatC(cmp$theta, format = "f", digits = 7)
lines <- c(
  "# Convergence of the test fixtures (premise of the tolerance rule)",
  "",
  "Written by `data-raw/validation/pin_convergence_premise.R`; evidence for rule 1",
  "of `tests/testthat/helper-tolerance.R`. Tight = nloptwrap with `TIGHT_OPTCTRL`",
  "(`tests/testthat/helper-convergence.R`); bobyqa with `rhoend = 1e-12`. Relative",
  "differences are the largest over the theta components. Not shipped.",
  "",
  sprintf("R %s, lme4 %s, nloptr %s, Matrix %s.", getRversion(), packageVersion("lme4"),
          packageVersion("nloptr"), packageVersion("Matrix")),
  "",
  "## Theta and REML criterion",
  "",
  md(tab),
  "",
  "## Per component",
  "",
  "`determinacy_1e12`: the relative theta change that a REML criterion change of",
  "1e-12 allows, from the curvature (rs_un only).",
  "",
  md(cmp),
  "",
  "## Pinned quantities on rs_un, tight nloptwrap versus tight bobyqa",
  "",
  "`df_rel`: largest relative df difference; `limits_halfwidth`: largest limit",
  "difference divided by the interval's half-width (Days = 0, 5, 12; two-sided,",
  "lower, upper).",
  "",
  md(pinned),
  "",
  sprintf("Largest difference on a pinned quantity: %s. Margin of the 1e-4 tolerance: %.0fx.",
          e(worst), margin),
  "",
  "## Interval limits at lme4's default convergence",
  "",
  "Default versus tight convergence on every fixture of `ngm_arm_fits()`:",
  "the largest limit shift divided by the interval's half-width (two-sided and",
  "one-sided rows).",
  "",
  md(lims),
  "",
  sprintf("Largest limit shift at the default convergence: %s of the half-width.",
          e(max(lims$limit_shift_halfwidth))))
writeLines(lines, "data-raw/validation/out/pin_convergence_premise.md")
cat(lines, sep = "\n")
