# Verification of the Monte-Carlo controls `seed` and `M` (lmm_interval_control)
# on the GPQ routes: the random-slope tolerance interval (auto), the
# random-intercept tolerance interval (method = "gpq") and the random-slope
# new-group-mean arm (slope_ngm_method = "gpq").
#   seed: the same seed gives bit-identical output; different seeds give
#         different limits; seed = NULL draws one seed from the caller's
#         stream (set.seed() reproduces it), reported as gpq_seed, which
#         reproduces the call.
#   M:    the limits at M = 5000 (below the validated 20000), 20000 and 50000
#         agree with the limits at M = 200000 within 4 combined Monte-Carlo
#         SE, sqrt(se_M^2 + se_200000^2) (the package's 20-section SE; a
#         two-sided 6e-5 false-alarm rate per limit under normal MC error,
#         deterministic under the fixed seeds); at M = 200000 the limit's SE
#         is about 1/sqrt(10) of that at M = 20000, so this bounds the
#         deviation of the M = 20000 limit from its large-M value by its own
#         Monte-Carlo error.

gpq_calls <- function() {
  ms <- ind_fit(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy)
  mi <- ind_fit(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  nd <- data.frame(Days = c(0, 15))
  list(
    ti_rs = function(ctl, sides = "two.sided") ind_quiet(ti_lmm(ms, nd, sides = sides, control = ctl)),
    ti_ri = function(ctl, sides = "two.sided") ind_quiet(ti_lmm(mi, nd, sides = sides, method = "gpq",
                                                                control = ctl)),
    ngm = function(ctl, sides = "two.sided") ind_quiet(new_group_mean_lmm(ms, nd, sides = sides,
      control = lmm_interval_control(slope_ngm_method = "gpq", seed = ctl$seed, M = ctl$M))))
}

test_that("seed: the same seed reproduces the output bit for bit; different seeds differ; seed = NULL is reproducible from set.seed() and from gpq_seed", {
  for (k in names(gpq_calls())) {
    if (k != "ti_rs") skip_on_cran()   # CRAN runs the random-slope route
    f <- gpq_calls()[[k]]
    a <- f(lmm_interval_control(seed = 101, M = 2000))
    b <- f(lmm_interval_control(seed = 101, M = 2000))
    expect_identical(a, b, info = k)
    c2 <- f(lmm_interval_control(seed = 102, M = 2000))
    expect_true(all(a$lower != c2$lower) && all(a$upper != c2$upper), info = k)
    set.seed(55); n1 <- f(lmm_interval_control(M = 2000))
    set.seed(55); n2 <- f(lmm_interval_control(M = 2000))
    expect_identical(n1, n2, info = k)
    s <- ind_dg(n1)$gpq_seed[1]
    expect_identical(n1$lower, f(lmm_interval_control(seed = s, M = 2000))$lower, info = k)
    expect_identical(n1$upper, f(lmm_interval_control(seed = s, M = 2000))$upper, info = k)
  }
})

test_that("M: the GPQ limits at M = 5000, 20000 and 50000 agree with M = 200000 within 4 Monte-Carlo SE", {
  skip_on_cran()   # up to 200000 draws per call
  sides <- c("two.sided", "lower")            # one draw set per call for both sides
  for (k in names(gpq_calls())) {
    f <- gpq_calls()[[k]]
    big <- f(lmm_interval_control(seed = 9, M = 200000), sides)
    for (M in c(5000, 20000, 50000)) {
      x <- f(lmm_interval_control(seed = 3, M = M), sides)
      for (lim in c("lower", "upper")) {
        fin <- is.finite(x[[lim]])
        se <- sqrt(ind_dg(x)[[paste0("mc_se_", lim)]]^2 + ind_dg(big)[[paste0("mc_se_", lim)]]^2)
        z <- (x[[lim]] - big[[lim]])[fin] / se[fin]
        expect_true(all(abs(z) < 4), info = paste(k, M, lim, paste(round(z, 2), collapse = " ")))
      }
    }
  }
})
