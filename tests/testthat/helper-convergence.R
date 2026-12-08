# Test fixtures are fitted at tight convergence (rule 1 of helper-tolerance.R).
#
# For the whole test session, lme4's lmerControl() is replaced by
# tight_lmer_control(): when a call leaves the optimizer at its default
# ("nloptwrap") and gives no optCtrl, the optimizer runs with TIGHT_OPTCTRL.
# lmer()'s default `control = lmerControl()` and every lmerControl(...) a test
# builds itself go through it, so this is the one place that sets how test
# fixtures are fitted. A call that names another optimizer or its own optCtrl
# is left as written.
#
# Exceptions: tests whose subject is the default fit itself call
# local_default_convergence() first; it restores lme4's own lmerControl() for
# that test.
#
# The package never refits a model (no lmer(), refit() or update() in R/), so
# this changes only how the tests build their fits.

TIGHT_OPTCTRL <- list(xtol_rel = 1e-12, ftol_rel = 1e-15, ftol_abs = 0, xtol_abs = 0,
                      maxeval = 100000L)

## lme4's own lmerControl(), also when the helpers are sourced a second time
## (pkgload::load_all() sources them before test_file() does)
.lmerControl_default <- local({
  f <- lme4::lmerControl
  if (is.null(attr(f, "lme4_original"))) f else attr(f, "lme4_original")
})

## lme4's lmerControl() with one change: the default of optCtrl is
## TIGHT_OPTCTRL when the optimizer is "nloptwrap" (list() otherwise, as in
## lme4). A copy, not a wrapper: lmerControl() resolves some arguments against
## its own formals.
tight_lmer_control <- .lmerControl_default
formals(tight_lmer_control)$optCtrl <- bquote(
  if (identical(optimizer, "nloptwrap")) .(TIGHT_OPTCTRL) else list())
attr(tight_lmer_control, "lme4_original") <- .lmerControl_default

## until the end of the test run (teardown_env() under test_dir() / R CMD check;
## the helpers' own environment under test_file())
testthat::local_mocked_bindings(lmerControl = tight_lmer_control, .package = "lme4",
                                .env = tryCatch(testthat::teardown_env(),
                                                error = function(e) environment()))

## For a test whose subject is the default fit: lme4's own lmerControl().
local_default_convergence <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(lmerControl = .lmerControl_default, .package = "lme4",
                                  .env = env)
}
