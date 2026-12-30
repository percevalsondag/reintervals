# No failing cell of a default is returned as class a at any tested level.
# The failing cells that no observable sign identifies (numbers$unflagged of
# the evidence) make every row of their route class b in their design block,
# side, target and confidence group (.note_unflagged(), R/validation-policy.R);
# the step-13c per-level failures (level_warn) are reached by the observable
# signs. For each listed cell a representative call in that design block, side
# and level returns class b, silently (a default).

uf_q <- function(e) suppressMessages(suppressWarnings(e))
uf_fit <- function(f, d) uf_q(lme4::lmer(f, data = d))
## one fit per design block of the evidence tables, with an evaluation point
## within the observed range (so no observable extrapolation sign)
uf_fixtures <- function() {
  set.seed(20261208)
  L <- list()
  ## G4, not clean balanced (auto: anova-mls): single-observation lots
  L$G4 <- list(fit = uf_fit(Y ~ Month + (1 | Lot), mbl_appendix_a), nd = data.frame(Month = 12))
  ## G5 / G5-W3: random slope, correlated
  L$G5 <- list(fit = uf_fit(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy),
               nd = data.frame(Days = 5))
  L[["G5-W3"]] <- L$G5
  ## G6-nested: nested random intercept with a within-cell factor (auto: ems-mls)
  dn <- expand.grid(r = 1:2, b = 1:3, a = 1:6)
  dn$a <- factor(dn$a); dn$b <- factor(paste(dn$a, dn$b, sep = ":"))
  dn$grp <- factor(rep(c("a", "b"), length.out = nrow(dn)))
  dn$y <- 10 + rnorm(6, 0, 2)[dn$a] + rnorm(18)[dn$b] + rnorm(nrow(dn), 0, .7)
  L[["G6-nested"]] <- list(fit = uf_fit(y ~ grp + (1 | a) + (1 | b), dn),
                           nd = data.frame(grp = factor("a", levels = c("a", "b"))))
  L
}
uf_fx <- uf_fixtures()
uf_ctl <- lmm_interval_control(seed = 1L)
## the evidence's first level of a level list ("0.9, 0.95" -> 0.9)
uf_num <- function(x) as.numeric(strsplit(x, ",")[[1]][1])

test_that("every unflagged failing cell of a default: a representative call in its block, side and level is class b, silently", {
  local_validation_notices()
  u <- .validation_evidence$numbers$unflagged
  expect_gt(nrow(u), 0L)
  for (i in seq_len(nrow(u))) {
    x <- u[i, ]; f <- uf_fx[[x$block]]
    info <- paste(x$route, x$block, x$side, x$target, x$level_group)
    expect_false(is.null(f), info = info)
    expect_true(x$block %in% .design_blocks_of(f$fit), info = info)
    ## the note quotes the lowest coverage over the studies of the same rows
    same <- u$route == x$route & u$block == x$block & u$side == x$side &
      u$target == x$target & u$level_group == x$level_group
    lo <- min(u$lo[same])
    P <- uf_num(x$P); lv <- uf_num(x$levels)
    over <- if (x$target == "group_mean") "group_mean" else "observation"
    expect_no_warning(expect_no_message(
      r <- ti_lmm(f$fit, f$nd, P = P, level = lv, sides = x$side, over = over, control = uf_ctl)))
    expect_identical(unique(r$validation_class), "b", info = info)
    expect_true(any(grepl(sprintf("%.3f at nominal %.2f (content P = ", lo, lv),
                          attr(r, "validation_notes"), fixed = TRUE)), info = info)
    expect_true(any(grepl("class b (validated with limitations) on every row: their coverage depends on",
                          attr(r, "validation_notes"), fixed = TRUE)), info = info)
    expect_true(any(grepl(x$where, attr(r, "validation_notes"), fixed = TRUE)), info = info)
  }
})

test_that("every step-13c per-level failure of a default: a representative call at its level and side is class b, silently", {
  local_validation_notices()
  lw <- .validation_evidence$level_warn
  expect_gt(nrow(lw), 0L)
  for (i in seq_len(nrow(lw))) {
    if (i > 3L) skip_on_cran()   # CRAN runs the first three
    x <- lw[i, ]; info <- paste(x$id, x$block, x$side, x$level)
    opt <- sub(":.*", "", x$id)
    if (opt == "ngm_method") {
      ## a fixed-slope model (G4) with the smallest failing lot count
      B <- min(as.numeric(strsplit(x$sizes, ",")[[1]]))
      d <- vfun_sim(B = B, times = c(0, 3, 6, 9, 12), s2_0 = 2, s2_1 = 0, s01 = 0, s2e = 0.7, seed = 2)
      fit <- uf_fit(y ~ time + (1 | batch), d); nd <- data.frame(time = 6)
      expect_true("G4" %in% .design_blocks_of(fit), info = info)
      call <- function() new_group_mean_lmm(fit, nd, level = x$level, sides = x$side)
    } else {
      f <- uf_fx[[x$block]]
      expect_true(x$block %in% .design_blocks_of(f$fit), info = info)
      v <- switch(opt, slope_ci_df = ci_lmm, slope_pi_method = pi_lmm)
      call <- function() v(f$fit, f$nd, level = x$level, sides = x$side)
    }
    expect_no_warning(expect_no_message(r <- call()))
    expect_identical(unique(r$validation_class), "b", info = info)
  }
})

test_that("the same routes elsewhere keep the observable rule: class a without a sign", {
  local_validation_notices()
  ## G1 (one-way intercept only, auto anova-mls): no unflagged cell
  hk <- uf_fit(conc ~ 1 + (1 | run), hk_assay)
  expect_false(any(c("G4", "G6-nested") %in% .design_blocks_of(hk)))
  expect_identical(ti_lmm(hk)$validation_class, "a")
  ## G4 one-sided rows of the anova-mls route: no unflagged cell
  r <- uf_q(ti_lmm(uf_fx$G4$fit, uf_fx$G4$nd, sides = c("lower", "upper")))
  expect_identical(r$validation_class, c("a", "a"))
  ## random-slope GPQ: observation target two-sided, group mean below 0.95
  skip_on_cran()   # GPQ calls
  r <- uf_q(ti_lmm(uf_fx$G5$fit, uf_fx$G5$nd, control = uf_ctl))
  expect_identical(r$validation_class, "a")
  r <- uf_q(ti_lmm(uf_fx$G5$fit, uf_fx$G5$nd, over = "group_mean", level = 0.90, control = uf_ctl))
  expect_identical(r$validation_class, "a")
  ## a forced engine is not the auto route: its own class (b two-sided)
  r <- uf_q(ti_lmm(uf_fx$G4$fit, uf_fx$G4$nd, method = "ems-mls"))
  expect_false(any(grepl("on every row: their coverage depends on", attr(r, "validation_notes"), fixed = TRUE)))
  ## ti_gpq_raw (the random-slope route, block G5): the group-mean target
  ## (c_resid = 0) two-sided at 0.95 is class b
  ss <- lme4::sleepstudy
  g <- uf_q(ti_gpq_raw(ss$Reaction, ss$Days, ss$Subject, t0 = 5, c_resid = 0, control = uf_ctl))
  expect_identical(g$validation_class, "b")
})
