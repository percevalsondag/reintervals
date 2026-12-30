# Designs outside the simulated set. Every verb signals
# reintervals_design_warning (option "design"), once per call and naming
# the design, when the fitted model's design class (.design_class_of(),
# R/design-detect.R) is not in the covered list of the evidence table
# (.validation_evidence$covered_designs: the design class of every grid cell of
# steps 13 and 13b, data-raw/validation/out/covered_designs.csv). A verb that
# refuses a design keeps its error and does not warn.
#
# (a) one fixture per covered design class: no design warning on any verb;
#     the fixtures exercise every class of the covered list;
# (b) the uncovered designs (the five class-c design routes of 1.0.0, the
#     random intercept with a within-group covariate and another covariate,
#     and the other class-c design rows): one design warning per computing
#     call, with the design named;
# (c) the intercept is read from the column space of the fixed-effects model
#     matrix: y ~ 0 + f with f a factor is y ~ 1 + f, reparametrized.

design_fixtures <- function() {
  set.seed(20261205)
  fit <- function(f, d) suppressWarnings(suppressMessages(lme4::lmer(f, data = d)))
  L <- list()
  ## random slope, one lot factor
  tt <- c(0, 3, 6, 9, 12, 18, 24); K <- 8
  dr <- data.frame(lot = factor(rep(seq_len(K), each = length(tt))), t = rep(tt, K))
  dr$site <- factor(rep(rep(1:2, length.out = K), each = length(tt)))
  dr$y <- 100 + rnorm(K)[dr$lot] + rnorm(2, 0, .5)[dr$site] +
    (-.5 + rnorm(K, 0, .1)[dr$lot]) * dr$t + rnorm(nrow(dr), 0, .5)
  ndr <- data.frame(t = 12)
  L$rs_corr <- list(fit = fit(y ~ t + (t | lot), dr), nd = ndr)
  L$rs_ind <- list(fit = fit(y ~ t + (t || lot), dr), nd = ndr)
  ## one-way: intercept only, fixed slope (clean balanced, staggered), one
  ## between- or within-group covariate
  I <- 8; tg <- c(0, 3, 6, 9, 12, 18)
  d1 <- data.frame(g = factor(rep(seq_len(I), each = length(tg))), t = rep(tg, I))
  d1$z <- rep(runif(I, 0, 10), each = length(tg))
  d1$grp <- factor(rep(c("a", "b"), length.out = nrow(d1)))
  d1$w <- factor(rep(c("a", "b", "c"), length.out = nrow(d1)))
  d1$y <- 100 + 0.3 * d1$t + 0.5 * d1$z + rnorm(I, 0, 2)[d1$g] + rnorm(nrow(d1))
  nd1 <- data.frame(t = 6, z = 5, grp = factor("a", levels = c("a", "b")),
                    w = factor("a", levels = c("a", "b", "c")))
  L$oneway <- list(fit = fit(y ~ 1 + (1 | g), d1), nd = nd1)
  L$fs_clean <- list(fit = fit(y ~ t + (1 | g), d1), nd = nd1)
  L$fs_staggered <- list(fit = fit(y ~ t + (1 | g), d1[!(d1$g %in% c("7", "8") & d1$t > 9), ]),
                         nd = nd1)
  L$oneway_between <- list(fit = fit(y ~ z + (1 | g), d1), nd = nd1)
  L$oneway_within <- list(fit = fit(y ~ grp + (1 | g), d1), nd = nd1)
  ## nested a / b and crossed a x b with interaction, intercept only or one
  ## within-group factor, balanced and unbalanced
  dn <- expand.grid(r = 1:2, b = 1:3, a = 1:6)
  dn$a <- factor(dn$a); dn$b <- factor(paste(dn$a, dn$b, sep = ":"))
  dn$grp <- factor(rep(c("a", "b"), length.out = nrow(dn)))
  dn$t <- rep(c(0, 6), length.out = nrow(dn)); dn$z <- as.numeric(dn$a) / 2
  dn$x <- rnorm(nrow(dn))
  dn$y <- 10 + rnorm(6, 0, 2)[dn$a] + rnorm(18)[dn$b] + rnorm(nrow(dn), 0, .7)
  dnu <- dn[-c(2, 9, 10, 17, 30), ]
  ndn <- data.frame(t = 6, z = 1, x = 0, grp = factor("a", levels = c("a", "b")))
  L$nested <- list(fit = fit(y ~ 1 + (1 | a) + (1 | b), dn), nd = ndn)
  L$nested_unbal <- list(fit = fit(y ~ 1 + (1 | a) + (1 | b), dnu), nd = ndn)
  L$nested_within <- list(fit = fit(y ~ grp + (1 | a) + (1 | b), dn), nd = ndn)
  L$nested_within_unbal <- list(fit = fit(y ~ grp + (1 | a) + (1 | b), dnu), nd = ndn)
  dc <- expand.grid(r = 1:2, fb = factor(1:4), fa = factor(1:5))
  dc$fab <- interaction(dc$fa, dc$fb)
  dc$grp <- factor(rep(c("a", "b"), length.out = nrow(dc)))
  dc$t <- rep(c(0, 6), length.out = nrow(dc)); dc$x <- rnorm(nrow(dc))
  dc$d4 <- factor(rep(1:3, length.out = nrow(dc)))
  dc$y <- 10 + rnorm(5, 0, 2)[dc$fa] + rnorm(4, 0, 1.5)[dc$fb] + rnorm(20, 0, .7)[dc$fab] +
    rnorm(nrow(dc), 0, .7)
  dcu <- dc[-c(1, 8, 15, 22), ]
  ndc <- data.frame(t = 6, x = 0, grp = factor("a", levels = c("a", "b")))
  L$crossed <- list(fit = fit(y ~ 1 + (1 | fa) + (1 | fb) + (1 | fab), dc), nd = ndc)
  L$crossed_unbal <- list(fit = fit(y ~ 1 + (1 | fa) + (1 | fb) + (1 | fab), dcu), nd = ndc)
  L$crossed_within <- list(fit = fit(y ~ grp + (1 | fa) + (1 | fb) + (1 | fab), dc), nd = ndc)
  ## ---- uncovered designs: the five class-c design routes of 1.0.0 ----
  dn3 <- dn; dn3$c <- factor(paste(dn3$b, dn3$r))
  dn3 <- rbind(dn3, transform(dn3, y = y + rnorm(nrow(dn3), 0, .7)))
  U <- list()
  U$crossed_noint <- list(fit = fit(y ~ 1 + (1 | fa) + (1 | fb), dc), nd = ndc,
                          computes = c("CI", "PI"))
  U$nested3 <- list(fit = fit(y ~ 1 + (1 | a) + (1 | b) + (1 | c), dn3), nd = ndn,
                    computes = c("CI", "PI"))
  U$four <- list(fit = fit(y ~ 1 + (1 | fa) + (1 | fb) + (1 | fab) + (1 | d4), dc), nd = ndc,
                 computes = c("CI", "PI"))
  U$nested_fixedslope <- list(fit = fit(y ~ t + (1 | a) + (1 | b), dn), nd = ndn,
                              computes = c("CI", "PI", "NGM"))
  U$crossed_fixedslope <- list(fit = fit(y ~ t + (1 | fa) + (1 | fb) + (1 | fab), dc), nd = ndc,
                               computes = c("CI", "PI", "NGM"))
  ## ---- uncovered designs added in 1.0.0 ----
  all4 <- c("CI", "PI", "NGM", "TI")
  ## a random intercept with a within-group covariate and another covariate
  U$oneway_within_plus <- list(fit = fit(y ~ t + z + (1 | g), d1), nd = nd1, computes = all4)
  U$oneway_factor_plus <- list(fit = fit(y ~ grp + z + (1 | g), d1), nd = nd1, computes = all4)
  U$oneway_3level <- list(fit = fit(y ~ w + (1 | g), d1), nd = nd1, computes = all4)
  U$nested_between <- list(fit = fit(y ~ z + (1 | a) + (1 | b), dn), nd = ndn, computes = all4)
  U$nested_2cov <- list(fit = fit(y ~ grp + x + (1 | a) + (1 | b), dn), nd = ndn, computes = all4)
  U$crossed_2cov <- list(fit = fit(y ~ grp + x + (1 | fa) + (1 | fb) + (1 | fab), dc), nd = ndc,
                         computes = all4)
  U$crossed_within_unbal <- list(fit = fit(y ~ grp + (1 | fa) + (1 | fb) + (1 | fab), dcu),
                                 nd = ndc, computes = all4)
  U$rs_plus_site <- list(fit = fit(y ~ t + (t | lot) + (1 | site), dr), nd = ndr,
                         computes = c("NGM", "TI"))
  U$no_intercept <- list(fit = fit(y ~ 0 + z + (1 | g), d1), nd = nd1, computes = all4)
  list(covered = L, uncovered = U)
}

dfx <- design_fixtures()
verbs <- list(CI = ci_lmm, PI = pi_lmm, NGM = new_group_mean_lmm, TI = ti_lmm)
ctl_fast <- lmm_interval_control(seed = 1L, M = 2000L)
## run a verb; the design warnings it signals and its error, if any
run_verb <- function(v, x) {
  dw <- list(); err <- NULL; out <- NULL
  tryCatch(out <- withCallingHandlers(verbs[[v]](x$fit, x$nd, control = ctl_fast),
    warning = function(w) {
      if (inherits(w, "reintervals_design_warning") && identical(w$option, "design"))
        dw[[length(dw) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }), error = function(e) err <<- e)
  list(design_warnings = dw, error = err, out = out)
}

test_that("every covered design class gives no unvalidated-design warning on any verb", {
  cov <- .validation_evidence$covered_designs
  keys <- vapply(dfx$covered, function(x) .design_class_of(x$fit)$key, "")
  ## the fixtures exercise every covered class, and only covered classes
  expect_setequal(unname(keys), cov$design)
  for (nm in names(dfx$covered)) for (v in names(verbs)) {
    if (nm != names(dfx$covered)[1]) skip_on_cran()   # CRAN runs the first design
    r <- run_verb(v, dfx$covered[[nm]])
    expect_null(r$error, info = paste(nm, v))
    expect_length(r$design_warnings, 0L)
  }
})

test_that("designs outside the covered list warn exactly once per call, naming the design", {
  cov <- .validation_evidence$covered_designs$design
  ## the case named in the stage-D inventory: a random intercept with a
  ## within-group covariate and another covariate
  expect_warning(ci_lmm(dfx$uncovered$oneway_within_plus$fit, data.frame(t = 6, z = 5)),
                 "2 fixed-effect terms (`t` varies within groups, `z` is constant within groups)", fixed = TRUE,
                 class = "reintervals_design_warning")
  ## lmm_predict carries the warning of its verb
  expect_warning(lmm_predict(dfx$uncovered$nested_between$fit, newdata = data.frame(z = 1),
                             interval = "tolerance"),
                 class = "reintervals_design_warning")
  ## the designs that some verb refuses come first
  refused <- vapply(dfx$uncovered, function(x) !all(names(verbs) %in% x$computes), TRUE)
  for (nm in names(dfx$uncovered)[order(!refused)]) {
    if (!refused[[nm]]) skip_on_cran()   # CRAN runs the designs with a refusal
    x <- dfx$uncovered[[nm]]
    dc <- .design_class_of(x$fit)
    expect_false(dc$key %in% cov, info = nm)
    row <- .uncovered_design_row(dc)
    expect_false(is.na(row), info = nm)
    for (v in names(verbs)) {
      r <- run_verb(v, x)
      if (v %in% x$computes) {
        expect_null(r$error, info = paste(nm, v))
        expect_length(r$design_warnings, 1L)
        w <- r$design_warnings[[1]]
        expect_true(grepl(paste0("This design was not part of the validation studies: ", dc$label, ". "),
                          conditionMessage(w), fixed = TRUE), info = paste(nm, v))
        expect_identical(w$value, row, info = paste(nm, v))
        expect_identical(w$design, dc$key, info = paste(nm, v))
        ## every row is class c; the note is the warning's text
        expect_true(all(r$out$validation_class == "c"), info = paste(nm, v))
        expect_true(conditionMessage(w) %in% attr(r$out, "validation_notes"), info = paste(nm, v))
      } else {
        ## the verb's refusal is kept, and it does not warn
        expect_s3_class(r$error, "reintervals_error")
        expect_length(r$design_warnings, 0L)
      }
    }
  }
})

test_that("every class-c design row of the evidence is exercised, and the covered list is the evidence's", {
  cl <- .validation_evidence$classes
  rows <- cl[startsWith(cl$option, "design"), ]
  expect_true(all(rows$class == "c"))
  expect_identical(nrow(rows), 11L)
  got <- vapply(dfx$uncovered, function(x) .uncovered_design_row(.design_class_of(x$fit)), "")
  expect_setequal(unique(unname(got)), rows$value)
  cov <- .validation_evidence$covered_designs
  expect_identical(nrow(cov), 14L)
  expect_identical(sum(cov$n_cells), .validation_evidence$meta$design$n_cells)
})

test_that("a covariate constant within the levels of one crossed factor is a fixed slope, not a between-group covariate", {
  ## constant within every level of fa, varying within the levels of fb: the
  ## crossed fixed-slope design (class-c row), never a between-group covariate
  d <- expand.grid(r = 1:2, fb = factor(1:4), fa = factor(1:5))
  d$z <- as.numeric(d$fa)
  set.seed(5)
  d$y <- 10 + 0.2 * d$z + rnorm(5)[d$fa] + rnorm(4)[d$fb] +
    rnorm(20, 0, .5)[interaction(d$fa, d$fb)] + rnorm(nrow(d), 0, .5)
  f <- suppressWarnings(suppressMessages(lme4::lmer(y ~ z + (1 | fa) + (1 | fb) + (1 | fa:fb), d)))
  dc <- .design_class_of(f)
  expect_identical(dc$fixed, "fixed time slope")
  expect_identical(.uncovered_design_row(dc), "crossed random intercepts with their interaction and a fixed time slope")
})

test_that("the intercept is read from the column space of X: y ~ 0 + f (f a factor) is y ~ 1 + f", {
  ## y ~ 0 + grp spans the intercept: the same model as y ~ 1 + grp,
  ## reparametrized, so the same design class and the same (covered) behaviour
  L <- dfx$covered
  f1 <- L$oneway_within$fit
  f0 <- suppressWarnings(suppressMessages(lme4::lmer(y ~ 0 + grp + (1 | g), data = f1@frame)))
  d1 <- .design_class_of(f1); d0 <- .design_class_of(f0)
  expect_identical(d0$key, d1$key)
  expect_identical(d0$key, "random intercept, one grouping factor | one within-group covariate | ")
  expect_true(d0$key %in% .validation_evidence$covered_designs$design)
  for (v in names(verbs)) {
    r1 <- run_verb(v, list(fit = f1, nd = L$oneway_within$nd))
    r0 <- run_verb(v, list(fit = f0, nd = L$oneway_within$nd))
    expect_identical(is.null(r0$error), is.null(r1$error), info = v)
    expect_length(r0$design_warnings, 0L)
    expect_length(r1$design_warnings, 0L)
  }
  ## a fixed part whose span excludes the constant is still intercept-free
  ## and warns on every verb
  x <- dfx$uncovered$no_intercept
  dc <- .design_class_of(x$fit)
  expect_identical(dc$fixed, "no intercept")
  for (v in names(verbs)) {
    r <- run_verb(v, x)
    expect_length(r$design_warnings, 1L)
    expect_identical(r$design_warnings[[1]]$value, unname(.uncovered_design_rows["N6"]))
  }
})
