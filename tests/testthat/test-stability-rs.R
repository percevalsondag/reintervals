## The simulated example data set stability_rs: equal to its generator, and the
## classes the documentation states for it.

## the generator of data-raw/stability_rs.R (data-raw is not in the built package)
gen_stability_rs <- function() {
  withr::with_seed(20261228, {
    v0 <- 1.5; v1 <- 0.01; rho <- 0.6; ve <- 1
    cv <- rho * sqrt(v0 * v1)
    b <- matrix(stats::rnorm(12), 6) %*% chol(matrix(c(v0, cv, cv, v1), 2))
    d <- expand.grid(month = c(0, 3, 6, 9, 12, 18, 24), lot = factor(paste0("L", 1:6)))
    k <- as.integer(d$lot)
    y <- 100 + b[k, 1] + (-0.3 + b[k, 2]) * d$month + stats::rnorm(nrow(d), 0, sqrt(ve))
    data.frame(lot = d$lot, month = d$month, assay = round(y, 1))
  }, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
  .rng_sample_kind = "Rejection")
}

test_that("stability_rs equals its generator, and has the documented design", {
  expect_equal(stability_rs, gen_stability_rs(), tolerance = 1e-12)
  expect_named(stability_rs, c("lot", "month", "assay"))
  expect_identical(dim(stability_rs), c(42L, 3L))
  expect_true(all(table(stability_rs$lot, stability_rs$month) == 1L))
  ## in the source tree, the script gives the same data
  script <- test_path("..", "..", "data-raw", "stability_rs.R")
  if (file.exists(script)) {
    e <- new.env()
    withr::with_preserve_seed(sys.source(script, envir = e, keep.source = FALSE))
    expect_identical(withr::with_preserve_seed(e$make_stability_rs()), stability_rs)
  }
})

test_that("stability_rs: classes of the default intervals at month 12 and month 36, no validation signal", {
  fm <- lme4::lmer(assay ~ month + (month | lot), data = stability_rs)
  expect_false(lme4::isSingular(fm))
  ctl <- lmm_interval_control(seed = 1)
  old <- .validation_state$seen
  withr::defer(.validation_state$seen <- old)
  .reset_validation_notices()
  classes <- function(month) {
    nd <- data.frame(month = month)
    c(ci = ci_lmm(fm, nd)$validation_class,
      pi = pi_lmm(fm, nd)$validation_class,
      ngm = new_group_mean_lmm(fm, nd)$validation_class,
      ti = ti_lmm(fm, nd, P = 0.95, control = ctl)$validation_class)
  }
  want <- c(ci = "a", pi = "b", ngm = "a", ti = "a")
  expect_no_condition(at12 <- classes(12))
  expect_identical(at12, want)
  ## beyond the last month: the same classes, with the extrapolation warning only
  w <- list()
  at36 <- withCallingHandlers(classes(36), warning = function(c) {
    w[[length(w) + 1L]] <<- c
    invokeRestart("muffleWarning")
  })
  expect_identical(at36, want)
  expect_length(w, 4L)
  expect_true(all(vapply(w, inherits, NA, "reintervals_warning_extrapolation")))
})
