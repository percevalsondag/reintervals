# =============================================================================
# Provenance register: every method route of the package against its published
# source. Run from the package root:
#
#   Rscript data-raw/validation/make_provenance.R
#
# 1. Recomputes the ROUTE UNIVERSE from the code: every exported interval
#    function is called on seeded synthetic designs (below) for every option
#    value that changes the computation, both sidedness classes and both TI
#    targets; each call's route is read from what the package itself reports
#    (the `construction`, `method` and `design` columns, the diagnostics
#    `mls_bound`, `gpq_two_sided`, `rerouted`, `df_fallback_reason`,
#    `vg_floored`, and the class of any error) plus the code's own routing
#    predicates (.is_oneway_intercept_only, .m1_time_name, classify_design).
#    DESIGN ROUTES: a call that computes on a design outside the covered list
#    of the evidence (the design warning, reintervals_design_warning with
#    option "design") is also the design route "design|<verb>|<class-c design
#    row>". The method routes collapse the catalogued random-intercept designs
#    into one family (C7), so before 1.0.0's design routes a reachable
#    uncovered design (nested or crossed with a fixed slope) needed no row of
#    its own and the check below could not stop on it.
# 2. Reads the hand-curated register data-raw/validation/provenance_map.csv
#    (one row per route x component) and STOPS if
#      - a reachable route (method route or design route) has no rows, or a
#        row names a route not reached;
#        an exception is a row whose route_id starts "unreached:": a guard
#        branch that no supported design reaches (its evidence in the
#        justification), which must stay unreached (if the enumeration
#        reaches it the script stops: reclassify it as a route), be
#        ENGINEERING or PUBLISHED-*, and carry justification,
#        verification_refs and validation_refs;
#      - a PUBLISHED-* row lacks a citation, a locator, or
#        checked_against_pdf = "yes";
#      - a row that is not PUBLISHED-IN-SCOPE lacks a justification,
#        verification_refs or validation_refs;
#      - a row says adequate = "no" without a proposed_fix;
#      - a verification ref names a test that does not exist.
# 3. Writes data-raw/validation/out/provenance.csv (the register joined to the
#    route universe) and out/provenance.md (grouped by verb, then design).
#
# Neither output goes into the package (data-raw is in .Rbuildignore) nor into
# the vignettes.
#
# COLLAPSE RULES (routes that run identical code on identical inputs are one
# route; each rule is checked below where it can be):
#   C1 sides: "lower" and "upper" run the same construction with the other
#      tail: both are "one-sided" (checked: same signature).
#   C2 numeric parameters (P, level / alpha, M, seed, pi_df_ratio,
#      ti_reroute_R, ti_reroute_dfT) are parameters of one construction, not
#      routes; their tested ranges are in out/traceability.csv. For the
#      coverage verbs the level is checked below: at 0.80, 0.90, 0.99 (tested
#      in step 13c) and 0.975 (untested) every design gives the 0.95 route
#      with the same df; the level changes only the class conditions (the
#      level warning at an untested level, once per call; the per-level
#      limitation and unvalidated-arm warnings, from the evidence's
#      level_classes), which are classes, not routes.
#   C3 method = "auto" and an explicit method equal to the auto route run the
#      same code (checked: same signature); a forced TI engine that differs
#      from the auto route is its own route ("forced").
#   C4 lmm_predict() is a wrapper over the four verbs (checked: identical
#      output on one fit per interval).
#   C5 an arm that does not apply to a design runs the default (the arm's
#      applicability is the code's; checked: same signature as the default).
#   C6 random-slope correlated (t | g) and independent (t || g) fits run the
#      same code with a different covariance parameterization: one family "rs"
#      (checked: same signatures).
#   C7 the coverage verbs (CI, PI) on random-intercept models run one code path
#      whatever the catalogued design (one-way, with covariates, fixed slope,
#      nested, crossed, balanced or not): family "ri"; off-catalog designs
#      (crossed without interaction, 3 and 4 factors) are family
#      "ri-offcatalog" (same code plus a warning). Nested and
#      crossed-with-interaction random intercepts with a fixed slope stay in
#      family "ri": the same code, plus the class-c design warning
#      (reintervals_design_warning, .note_uncovered_design()) on CI, PI
#      and the new-group mean; ti_lmm() refuses them. Every design outside the
#      covered list is a design route as well (above). The new-group-mean default
#      ("package") branches by design and reports the branch in its
#      construction ("package:<df rule>"); the TI routes branch by engine and,
#      for ems-mls, by the expected-mean-square decomposition (design
#      detail).
#   C8 multi-row calls (vectors of t0, P, level, sides) loop the scalar route.
# =============================================================================

suppressPackageStartupMessages({
  devtools::load_all(".", quiet = TRUE)
})
stopifnot(file.exists("DESCRIPTION"))
ns <- asNamespace("reintervals")
out_dir <- file.path("data-raw", "validation", "out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- seeded synthetic designs ----------------------------------------------
lmer_q <- function(f, d) suppressWarnings(suppressMessages(lme4::lmer(f, data = d)))
designs <- local({
  L <- list()
  set.seed(101)
  d <- data.frame(g = factor(rep(1:6, each = 4)))
  d$y <- 10 + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  L$oneway_bal <- list(fit = lmer_q(y ~ 1 + (1 | g), d))
  set.seed(102)
  d <- data.frame(g = factor(rep(1:6, c(2, 3, 4, 5, 6, 3))))
  d$y <- 10 + stats::rnorm(6)[d$g] + stats::rnorm(nrow(d), 0, .6)
  L$oneway_unbal <- list(fit = lmer_q(y ~ 1 + (1 | g), d))
  set.seed(103)
  d <- data.frame(g = factor(rep(1:6, each = 4)), trt = factor(rep(c("a", "b"), 12)))
  d$y <- 10 + .5 * (d$trt == "b") + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  L$oneway_factorcov <- list(fit = lmer_q(y ~ trt + (1 | g), d))
  set.seed(104)
  d <- data.frame(g = factor(rep(1:6, each = 4)), t = rep(c(0, 3, 6, 9), 6))
  d$y <- 100 - .3 * d$t + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  L$fs_bal <- list(fit = lmer_q(y ~ t + (1 | g), d), nd = data.frame(t = 6))
  d2 <- d[!(d$g %in% c("5", "6") & d$t > 3), ]
  L$fs_stag <- list(fit = lmer_q(y ~ t + (1 | g), d2), nd = data.frame(t = 6))
  d3 <- rbind(d, data.frame(g = "7", t = 0, y = 100.4))
  L$fs_single <- list(fit = lmer_q(y ~ t + (1 | g), d3), nd = data.frame(t = 6))
  set.seed(105)
  d <- data.frame(a = factor(rep(1:5, each = 6)), b = factor(rep(1:15, each = 2)))
  d$y <- 10 + stats::rnorm(5)[d$a] + stats::rnorm(15, 0, .7)[d$b] + stats::rnorm(30, 0, .5)
  L$nested_bal <- list(fit = lmer_q(y ~ 1 + (1 | a / b), d))
  L$nested_unbal <- list(fit = lmer_q(y ~ 1 + (1 | a / b), d[-c(2, 9, 10, 17), ]))
  set.seed(106)
  d <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:3))
  d$y <- 10 + stats::rnorm(4)[d$a] + stats::rnorm(3)[d$b] +
    stats::rnorm(12, 0, .5)[interaction(d$a, d$b)] + stats::rnorm(24, 0, .5)
  L$crossed_bal <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), d))
  L$crossed_unbal <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), d[-c(1, 8, 15), ]))
  L$crossed_noint <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b), d))
  set.seed(107)
  d <- expand.grid(r = 1:2, a = factor(1:3), b = factor(1:3), c = factor(1:3))
  d$y <- 10 + stats::rnorm(3)[d$a] + stats::rnorm(3)[d$b] + stats::rnorm(3)[d$c] + stats::rnorm(54)
  L$offcat_3factor <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | c), d))
  d$e <- factor(rep(1:2, length.out = 54)); d$y <- d$y + c(-.5, .5)[d$e]
  L$offcat_4factor <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | c) + (1 | e), d))
  set.seed(108)
  d <- data.frame(a = factor(rep(1:5, each = 6)), b = factor(rep(1:15, each = 2)),
                  t = rep(c(0, 3), 15))
  d$y <- 10 + .1 * d$t + stats::rnorm(5)[d$a] + stats::rnorm(15, 0, .7)[d$b] + stats::rnorm(30, 0, .5)
  L$nested_fixedslope <- list(fit = lmer_q(y ~ t + (1 | a / b), d), nd = data.frame(t = 3))
  set.seed(113)
  d <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:3)); d$t <- rep(c(0, 3), 12)
  d$y <- 10 + .1 * d$t + stats::rnorm(4)[d$a] + stats::rnorm(3)[d$b] + stats::rnorm(24, 0, .5)
  L$crossed_fixedslope <- list(fit = lmer_q(y ~ t + (1 | a) + (1 | b) + (1 | a:b), d),
                               nd = data.frame(t = 3))
  set.seed(114)
  d$y <- 10 + stats::rnorm(24)
  L$crossed_singular <- list(fit = lmer_q(y ~ 1 + (1 | a) + (1 | b) + (1 | a:b), d))
  set.seed(115)
  d <- data.frame(g = factor(rep(1:6, c(4, 4, 6, 4, 6, 4))))
  d$trt <- factor(unlist(lapply(table(d$g), function(n) rep(c("a", "b"), length.out = n))))
  d$y <- 10 + .5 * (d$trt == "b") + stats::rnorm(6)[d$g] + stats::rnorm(nrow(d), 0, .6)
  L$oneway_factorcov_unbal <- list(fit = lmer_q(y ~ trt + (1 | g), d))
  set.seed(109)
  d <- data.frame(g = factor(rep(1:6, each = 4)))
  d$y <- 10 + stats::rnorm(24)
  L$oneway_singular <- list(fit = lmer_q(y ~ 1 + (1 | g), d))
  set.seed(110)
  d <- data.frame(g = factor(rep(1:8, each = 5)), t = rep(c(0, 3, 6, 9, 12), 8))
  b0 <- stats::rnorm(8); b1 <- stats::rnorm(8, 0, .05)
  d$y <- 100 + b0[d$g] + (-.2 + b1[d$g]) * d$t + stats::rnorm(40, 0, .4)
  L$rs_corr <- list(fit = lmer_q(y ~ t + (t | g), d), nd = data.frame(t = 6))
  L$rs_ind <- list(fit = lmer_q(y ~ t + (t || g), d), nd = data.frame(t = 6))
  set.seed(111)
  d$y <- 100 + stats::rnorm(8)[d$g] - .2 * d$t + stats::rnorm(40, 0, .4)
  L$rs_singular <- list(fit = lmer_q(y ~ t + (t | g), d), nd = data.frame(t = 6))
  set.seed(112)
  d1 <- rbind(L$rs_corr$fit@frame[, c("y", "t", "g")], data.frame(y = 99, t = 0, g = "9"))
  L$rs_onepoint <- list(fit = lmer_q(y ~ t + (t | g), d1), nd = data.frame(t = 6))
  d2 <- data.frame(g = factor(rep(1:6, each = 2)), t = rep(c(0, 12), 6))
  d2$y <- 100 + stats::rnorm(6)[d2$g] - .2 * d2$t + stats::rnorm(12, 0, .4)
  set.seed(116)
  d4 <- L$rs_corr$fit@frame[, c("y", "t", "g")]
  d4$trt <- factor(rep(c("a", "b"), length.out = nrow(d4)))
  L$rs_2fixed <- list(fit = lmer_q(y ~ t + trt + (t | g), d4), nd = data.frame(t = 6, trt = "a"))
  ## nested and crossed random intercepts with one within-group factor (the
  ## covered G6-nested / G6-crossed design classes): their tolerance-interval
  ## routes carry the "+covariates" design detail
  set.seed(121)
  d <- data.frame(a = factor(rep(1:5, each = 6)), b = factor(rep(1:15, each = 2)))
  d$grp <- factor(rep(c("p", "q"), 15))
  d$y <- 10 + .3 * (d$grp == "q") + stats::rnorm(5)[d$a] + stats::rnorm(15, 0, .7)[d$b] +
    stats::rnorm(30, 0, .5)
  ndg <- data.frame(grp = factor("p", levels = c("p", "q")))
  L$nested_withincov <- list(fit = lmer_q(y ~ grp + (1 | a / b), d), nd = ndg)
  L$nested_withincov_unbal <- list(fit = lmer_q(y ~ grp + (1 | a / b), d[-c(3, 9, 10, 17), ]), nd = ndg)
  set.seed(122)
  d <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:3))
  d$grp <- factor(rep(c("p", "q"), 12))
  d$y <- 10 + .3 * (d$grp == "q") + stats::rnorm(4)[d$a] + stats::rnorm(3)[d$b] +
    stats::rnorm(12, 0, .5)[interaction(d$a, d$b)] + stats::rnorm(24, 0, .5)
  L$crossed_withincov <- list(fit = lmer_q(y ~ grp + (1 | a) + (1 | b) + (1 | a:b), d), nd = ndg)
  ## designs outside the covered list (evidence: covered_designs.csv) that the
  ## verbs compute on, one per class-c design row added in 1.0.0
  set.seed(117)
  d <- data.frame(g = factor(rep(1:6, each = 4)), t = rep(c(0, 3, 6, 9), 6))
  d$z <- rep(stats::runif(6, 0, 4), each = 4)
  d$y <- 100 - .3 * d$t + .5 * d$z + stats::rnorm(6)[d$g] + stats::rnorm(24, 0, .6)
  L$oneway_2cov <- list(fit = lmer_q(y ~ t + z + (1 | g), d), nd = data.frame(t = 6, z = 2))
  L$oneway_noint <- list(fit = lmer_q(y ~ 0 + z + (1 | g), d), nd = data.frame(z = 2))
  set.seed(118)
  d <- data.frame(a = factor(rep(1:5, each = 6)), b = factor(rep(1:15, each = 2)))
  d$z <- as.numeric(d$a) / 2
  d$y <- 10 + .4 * d$z + stats::rnorm(5)[d$a] + stats::rnorm(15, 0, .7)[d$b] + stats::rnorm(30, 0, .5)
  L$nested_betweencov <- list(fit = lmer_q(y ~ z + (1 | a / b), d), nd = data.frame(z = 1))
  set.seed(119)
  d <- expand.grid(r = 1:2, a = factor(1:4), b = factor(1:3))
  d$trt <- factor(rep(c("p", "q"), 12)); d$x <- stats::rnorm(24)
  d$y <- 10 + .3 * (d$trt == "q") + stats::rnorm(4)[d$a] + stats::rnorm(3)[d$b] +
    stats::rnorm(12, 0, .5)[interaction(d$a, d$b)] + stats::rnorm(24, 0, .5)
  L$crossed_2cov <- list(fit = lmer_q(y ~ trt + x + (1 | a) + (1 | b) + (1 | a:b), d),
                         nd = data.frame(trt = factor("p", levels = c("p", "q")), x = 0))
  L$crossed_unbal_withincov <- list(fit = lmer_q(y ~ trt + (1 | a) + (1 | b) + (1 | a:b), d[-c(1, 8, 15), ]),
                                    nd = data.frame(trt = factor("p", levels = c("p", "q"))))
  set.seed(120)
  d <- data.frame(g = factor(rep(1:8, each = 5)), t = rep(c(0, 3, 6, 9, 12), 8))
  d$site <- factor(rep(rep(1:2, 4), each = 5))
  d$y <- 100 + stats::rnorm(8)[d$g] + stats::rnorm(2, 0, .5)[d$site] +
    (-.2 + stats::rnorm(8, 0, .05)[d$g]) * d$t + stats::rnorm(40, 0, .4)
  L$rs_plus_site <- list(fit = lmer_q(y ~ t + (t | g) + (1 | site), d), nd = data.frame(t = 6))
  L$rs_nodf <- list(fit = suppressWarnings(suppressMessages(lme4::lmer(
    y ~ t + (t | g), data = d2, control = lme4::lmerControl(check.nobs.vs.nRE = "ignore",
      check.nlev.gtr.1 = "ignore")))), nd = data.frame(t = 6))
  L
})

# ---- route signature from the package's own output ------------------------
family_of <- function(fit) {
  if (ns$.has_random_slope(fit)) return("rs")
  ty <- ns$classify_design(lme4::getME(fit, "flist"), nrow(fit@frame))$type
  if (ty %in% c("oneway", "nested", "crossed")) "ri" else "ri-offcatalog"
}
## design detail for the TI routes (the engines branch on it; C7)
ti_detail <- function(fit) {
  if (ns$.has_random_slope(fit)) return("rs")
  ty <- ns$classify_design(lme4::getME(fit, "flist"), nrow(fit@frame))
  tn <- ns$.m1_time_name(fit)
  ## fixed effects beyond the intercept: as .is_oneway_intercept_only() reads
  ## them (an intercept-free y ~ 0 + x is not intercept-only)
  fx <- !identical(colnames(lme4::getME(fit, "X")), "(Intercept)")
  if (!ty$type %in% c("oneway", "nested", "crossed")) return("ri-offcatalog")
  if (!is.na(tn) && ty$type != "oneway") return(paste0("ri-", ty$type, "+fixed-slope"))
  if (ty$type == "oneway" && !is.na(tn))
    return(if (ns$.m1_not_clean_balanced(fit)) "ri-oneway+fixed-slope:not-clean-balanced"
           else "ri-oneway+fixed-slope:clean-balanced")
  bal <- isTRUE(ty$balanced) ||
    (ty$type == "oneway" && length(unique(table(lme4::getME(fit, "flist")[[1]]))) == 1L)
  bs <- if (bal) ":balanced" else ":unbalanced"
  if (ty$type == "oneway" && !fx) return(paste0("ri-oneway-intercept-only", bs))
  paste0("ri-", ty$type, if (fx) "+covariates" else "", bs)
}

sig_of <- function(verb, fit, sides, target, res, method = "auto", auto_constr = NULL) {
  sd <- if (sides == "two.sided") "two-sided" else "one-sided"
  fam <- if (verb %in% c("ti_lmm", "ti_anova_raw")) ti_detail(fit) else family_of(fit)
  ## C10: an error route is verb x family x class (sides and target do not
  ## change which error fires; the batch-mean refusal keeps its target); an
  ## unclassed error keeps the design detail (it is a defect to locate)
  if (inherits(res, "error")) {
    cl <- setdiff(class(res), c("rlang_error", "error", "condition", "reintervals_error"))[1]
    if (is.na(cl) || !startsWith(cl, "reintervals_")) cl <- "unclassed-error"
    if (cl != "unclassed-error") fam <- family_of(fit)
    tg <- if (cl == "reintervals_error_unsupported" && target == "group_mean" && fam != "rs") target else "*"
    return(paste(verb, fam, "*", tg, paste0("error:", cl), sep = "|"))
  }
  r <- res; dg <- attr(r, "diagnostics")
  arm <- unique(as.character(r$construction))
  flags <- character(0)
  if (verb == "ti_lmm") {
    if (!is.null(dg$mls_bound) && any(!is.na(dg$mls_bound)))
      arm <- paste0(arm, "+", unique(stats::na.omit(dg$mls_bound)))
    if (identical(method, "gpq") || "gpq" %in% r$method) arm <- unique(paste0("gpq:", r$construction))
    if (method %in% c("ems-mls", "anova-mls") && !is.null(auto_constr) &&
        !identical(arm, auto_constr))
      flags <- c(flags, "forced")
    if (any(dg$rerouted %in% TRUE)) flags <- c(flags, "rerouted")
    if (any(dg$reroute_reason %in% "the Monte-Carlo interval is not available for this model")) flags <- c(flags, "reroute-ineligible")
  }
  if (!is.null(dg$df_fallback_reason) && any(!is.na(dg$df_fallback_reason)))
    flags <- c(flags, "df-fallback")
  ## C9: "<arm>:containment" without a df fallback is the arm's own rule
  ## choosing df_C (the capped arms take min(df, df_C); the ratio guard
  ## switches to df_C when it fires): one route with the arm
  if (!"df-fallback" %in% flags) arm <- sub(":containment$", "", arm)
  if (any(r$vg_floored %in% TRUE)) flags <- c(flags, "vg-floor")
  if (all(is.na(r$lower) & is.na(r$upper))) flags <- c(flags, "na-limits")
  paste(verb, fam, sd, target, paste(c(paste(arm, collapse = "/"), flags), collapse = ";"), sep = "|")
}

run_q <- function(expr) {
  w <- character(0); dr <- character(0)
  res <- tryCatch(withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, class(cnd)[1])
    ## the design warning: its class-c design row (a design route, below)
    if (inherits(cnd, "reintervals_design_warning") && identical(cnd$option, "design"))
      dr <<- c(dr, if (is.na(cnd$value)) "(no class-c row)" else cnd$value)
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  list(res = res, warn = unique(w), design_row = dr)
}

ctl <- function(...) lmm_interval_control(seed = 1L, M = 2000L, ...)
SIDES <- c("two.sided", "lower", "upper")
calls <- list()
add <- function(verb, dn, sides, target, opt, expr, method = "auto", auto_constr = NULL) {
  o <- run_q(expr)
  if (length(o$design_row) > 1L)
    stop("more than one design warning in one call: ", verb, " on ", dn, call. = FALSE)
  calls[[length(calls) + 1L]] <<- data.frame(
    verb = verb, scenario = dn, sides = sides, target = target, options = opt,
    signature = sig_of(verb, designs[[dn]]$fit, sides, target, o$res, method, auto_constr),
    design_route = if (length(o$design_row)) paste("design", verb, o$design_row, sep = "|")
                   else NA_character_,
    warnings = paste(o$warn, collapse = " "), stringsAsFactors = FALSE)
  invisible(o$res)
}
lv <- function(x) formals(lmm_interval_control)[[x]] |> eval()

for (dn in names(designs)) {
  fit <- designs[[dn]]$fit; nd <- designs[[dn]]$nd
  rs <- ns$.has_random_slope(fit)
  for (s in SIDES) {
    ## confidence interval
    for (a in if (rs) lv("slope_ci_df") else lv("ci_df")) {
      opt <- sprintf("%s=%s", if (rs) "slope_ci_df" else "ci_df", a)
      cc <- if (rs) ctl(slope_ci_df = a) else ctl(ci_df = a)
      add("ci_lmm", dn, s, "-", opt, ci_lmm(fit, newdata = nd, sides = s, control = cc))
    }
    ## prediction interval
    pis <- if (rs) lv("slope_pi_method") else c(lv("pi_df"), "ratio-guard:2")
    for (a in pis) {
      opt <- sprintf("%s=%s", if (rs) "slope_pi_method" else "pi_df", a)
      cc <- if (rs) ctl(slope_pi_method = a)
            else if (a == "ratio-guard:2") ctl(pi_df = "ratio-guard", pi_df_ratio = 2)
            else ctl(pi_df = a)
      add("pi_lmm", dn, s, "-", opt, pi_lmm(fit, newdata = nd, sides = s, control = cc))
    }
    ## new group mean
    for (a in if (rs) lv("slope_ngm_method") else lv("ngm_method")) {
      opt <- sprintf("%s=%s", if (rs) "slope_ngm_method" else "ngm_method", a)
      cc <- if (rs) ctl(slope_ngm_method = a) else ctl(ngm_method = a)
      add("new_group_mean_lmm", dn, s, "-", opt,
          new_group_mean_lmm(fit, newdata = nd, sides = s, control = cc))
    }
    ## tolerance interval
    for (ov in c("observation", "group_mean")) {
      auto <- run_q(ti_lmm(fit, newdata = nd, sides = s, over = ov, control = ctl()))
      auto_c <- if (inherits(auto$res, "error")) NULL else {
        a0 <- unique(as.character(auto$res$construction))
        mb <- attr(auto$res, "diagnostics")$mls_bound
        if (!is.null(mb) && any(!is.na(mb))) paste0(a0, "+", unique(stats::na.omit(mb))) else
          if ("gpq" %in% auto$res$method) unique(paste0("gpq:", auto$res$construction)) else a0
      }
      for (m in c("auto", "ems-mls", "anova-mls", "gpq", "reml-mls")) {
        gts <- if (m %in% c("gpq") || (rs && m == "auto")) lv("gpq_two_sided") else "approx"
        for (g2 in gts) {
          opt <- sprintf("method=%s%s", m, if (length(gts) > 1) paste0(";gpq_two_sided=", g2) else "")
          add("ti_lmm", dn, s, ov, opt,
              ti_lmm(fit, newdata = nd, sides = s, over = ov, method = m,
                     control = ctl(gpq_two_sided = g2)), method = m, auto_constr = auto_c)
        }
      }
      ## reroute with thresholds that every two-sided MLS row crosses
      if (!rs) add("ti_lmm", dn, s, ov, "method=auto;reroute=TRUE",
                   ti_lmm(fit, newdata = nd, sides = s, over = ov,
                          control = ctl(reroute = TRUE, ti_reroute_R = 0, ti_reroute_dfT = 1)),
                   method = "auto", auto_constr = auto_c)
    }
  }
  ## wrong method names on the coverage verbs (C3: explicit = auto checked below)
  add("ci_lmm", dn, "two.sided", "-", "method=reml-mls",
      ci_lmm(fit, newdata = nd, method = "reml-mls"))
}

## raw-vector TI functions
mbl <- mbl_appendix_a
for (s in SIDES) {
  fx <- designs$oneway_unbal$fit
  add("ti_anova_raw", "oneway_unbal", s, "observation", "time=NULL",
      ti_anova_raw(fx@frame$y, time = NULL, lot = fx@frame$g, sides = s))
  fs <- designs$fs_single$fit
  add("ti_anova_raw", "fs_single", s, "observation", "time",
      ti_anova_raw(fs@frame$y, time = fs@frame$t, lot = fs@frame$g, t0 = 6, sides = s))
  rr <- designs$rs_corr$fit
  for (cr in c(1, 0)) for (g2 in lv("gpq_two_sided"))
    add("ti_gpq_raw", "rs_corr", s, if (cr == 1) "observation" else "group_mean",
        paste0("c_resid=", cr, ";gpq_two_sided=", g2),
        ti_gpq_raw(rr@frame$y, time = rr@frame$t, batch = rr@frame$g, t0 = 6, sides = s,
                   c_resid = cr, control = ctl(gpq_two_sided = g2)))
}
calls <- do.call(rbind, calls)

# ---- collapse-rule checks ----------------------------------------------------
## (the full text goes to stderr first: R truncates long error messages)
stop_if <- function(cond, ...) if (isTRUE(any(as.logical(cond)))) {
  message(...); stop(..1, call. = FALSE)
}
## C1: lower and upper give the same route
one <- calls[calls$sides != "two.sided", ]
c1 <- tapply(one$signature, paste(one$verb, one$scenario, one$target, one$options), function(s) length(unique(s)))
stop_if(any(c1 > 1), "C1 violated (lower and upper differ): ", paste(names(c1)[c1 > 1], collapse = "; "))
## C6: correlated and independent random-slope fits give the same routes
c6 <- function(dn) {
  x <- calls[calls$scenario == dn & calls$verb %in% c("ci_lmm", "pi_lmm", "new_group_mean_lmm", "ti_lmm"), ]
  sort(paste(x$verb, x$sides, x$target, x$options, x$signature))
}
stop_if(!identical(c6("rs_corr"), c6("rs_ind")), "C6 violated: rs_corr and rs_ind route differently")
## C2 (level): on every design, the default route of each coverage verb is
## the same at confidence 0.80, 0.90, 0.99 and 0.975 as at 0.95 (signature
## and df); the conditions that do not depend on the level class (design,
## extrapolation, fallback, singular, ...) are the same; the level message
## (reintervals_validation_message, option "level"; once per session, so the
## notices are reset before each call) is shown at the untested level only,
## whose rows are class c
lvl_run <- function(expr) {
  ns$.reset_validation_notices()
  w <- character(0); nl <- 0L
  res <- tryCatch(withCallingHandlers(expr, warning = function(cnd) {
    if (!inherits(cnd, "reintervals_validation_warning") || inherits(cnd, "reintervals_design_warning"))
      w <<- c(w, class(cnd)[1])
    invokeRestart("muffleWarning")
  }, message = function(cnd) {
    if (inherits(cnd, "reintervals_validation_message")) {
      if (identical(cnd$option, "level")) nl <<- nl + 1L
      invokeRestart("muffleMessage")
    }
  }), error = function(e) e)
  list(res = res, warn = sort(unique(w)), n_level = nl)
}
c2_bad <- character(0)
for (dn in names(designs)) for (verb in c("ci_lmm", "pi_lmm", "new_group_mean_lmm"))
  for (s in c("two.sided", "lower")) {
    fit <- designs[[dn]]$fit; nd <- designs[[dn]]$nd
    call_at <- function(lv) lvl_run(get(verb, ns)(fit, newdata = nd, level = lv, sides = s,
                                                   control = ctl()))
    b <- call_at(0.95)
    sb <- sig_of(verb, fit, s, "-", b$res)
    if (b$n_level != 0L) c2_bad <- c(c2_bad, paste(dn, verb, s, "0.95 level message"))
    for (lv in c(0.80, 0.90, 0.99, 0.975)) {
      o <- call_at(lv)
      tag <- paste(dn, verb, s, lv)
      if (!identical(sig_of(verb, fit, s, "-", o$res), sb)) c2_bad <- c(c2_bad, paste(tag, "route"))
      if (!identical(o$warn, b$warn)) c2_bad <- c(c2_bad, paste(tag, "other warnings"))
      if (inherits(b$res, "error")) {
        if (o$n_level != 0L) c2_bad <- c(c2_bad, paste(tag, "level message on a refusal"))
      } else {
        if (o$n_level != as.integer(lv == 0.975))
          c2_bad <- c(c2_bad, paste(tag, "level messages:", o$n_level))
        if (lv == 0.975 && !all(o$res$validation_class == "c"))
          c2_bad <- c(c2_bad, paste(tag, "untested level not class c"))
        if (!identical(attr(o$res, "diagnostics")$df, attr(b$res, "diagnostics")$df))
          c2_bad <- c(c2_bad, paste(tag, "df"))
      }
    }
  }
stop_if(length(c2_bad), "C2 (level) violated: ", paste(c2_bad, collapse = "; "))
cat("C2 (level): coverage-verb routes and df identical at 0.80, 0.90, 0.99, 0.975 and 0.95\n")
## C4: lmm_predict() is the verbs
fp <- designs$oneway_bal$fit
for (iv in c("confidence", "prediction", "new_group_mean", "tolerance")) {
  a <- suppressWarnings(lmm_predict(fp, interval = iv))
  b <- suppressWarnings(switch(iv, confidence = ci_lmm(fp), prediction = pi_lmm(fp),
                               new_group_mean = new_group_mean_lmm(fp), tolerance = ti_lmm(fp)))
  stop_if(!isTRUE(all.equal(a, b)), "C4 violated: lmm_predict(interval = '", iv, "') differs from its verb")
}
## C3: an explicit coverage-verb method equal to the auto route is the auto route
for (dn in c("oneway_bal", "fs_single", "rs_corr")) {
  f <- designs[[dn]]$fit; nd <- designs[[dn]]$nd
  m <- if (ns$.has_random_slope(f)) "reml" else "ems-mls"
  stop_if(!isTRUE(all.equal(suppressWarnings(ci_lmm(f, newdata = nd, method = m)),
                            suppressWarnings(ci_lmm(f, newdata = nd)))),
          "C3 violated on ", dn)
}

universe <- aggregate(scenario ~ signature, data = calls, FUN = function(s) paste(sort(unique(s)), collapse = ", "))
names(universe) <- c("route_id", "reached_on")
universe$n_calls <- as.integer(table(calls$signature)[universe$route_id])
## DESIGN ROUTES: a verb computing on a design outside the covered list (the
## design warning, reintervals_design_warning with option "design") is a
## design route "design|<verb>|<class-c design row>", whatever its method
## route. The method routes above collapse every catalogued random-intercept
## design into family "ri" (C7), so without this layer a reachable uncovered
## design (e.g. nested with a fixed slope) needed no row of its own.
dcalls <- calls[!is.na(calls$design_route), ]
stop_if(nrow(dcalls) && any(grepl("(no class-c row)", dcalls$design_route, fixed = TRUE)),
        "a design warning without a class-c design row: ",
        paste(unique(dcalls$scenario[grepl("(no class-c row)", dcalls$design_route, fixed = TRUE)]), collapse = ", "))
if (nrow(dcalls)) {
  du <- aggregate(scenario ~ design_route, data = dcalls, FUN = function(s) paste(sort(unique(s)), collapse = ", "))
  names(du) <- c("route_id", "reached_on")
  du$n_calls <- as.integer(table(dcalls$design_route)[du$route_id])
  universe <- rbind(universe, du)
}
cat(sprintf("design routes reached: %d\n", sum(startsWith(universe$route_id, "design|"))))

# ---- the register ----------------------------------------------------------
reg <- utils::read.csv(file.path("data-raw", "validation", "provenance_map.csv"),
                       stringsAsFactors = FALSE, na.strings = character(0))
need <- c("route_id", "design", "verb", "side", "target", "options", "component", "status",
          "citation", "locator", "scope_in_source", "our_scope", "extension_note",
          "justification", "verification_refs", "validation_refs", "adequate",
          "proposed_fix", "checked_against_pdf")
stop_if(!identical(names(reg), need), "provenance_map.csv columns differ from: ", paste(need, collapse = ", "))
statuses <- c("PUBLISHED-IN-SCOPE", "PUBLISHED-EXTENDED", "PACKAGE-ORIGINAL", "CONVENTION",
              "ENGINEERING", "SOURCE-NOT-CHECKED")
stop_if(any(!reg$status %in% statuses), "unknown status: ", paste(unique(setdiff(reg$status, statuses)), collapse = ", "))
stop_if(any(!reg$adequate %in% c("yes", "no")), "adequate must be yes/no")
stop_if(any(!reg$checked_against_pdf %in% c("yes", "no", "source-not-checked")), "checked_against_pdf must be yes/no/source-not-checked")
stop_if(anyDuplicated(paste(reg$route_id, reg$component)), "duplicate route x component rows")

blank <- function(x) is.na(x) | !nzchar(trimws(x))
unr <- startsWith(reg$route_id, "unreached:")
now_reached <- intersect(sub("^unreached:", "", reg$route_id[unr]), universe$route_id)
stop_if(length(now_reached), "rows marked unreached are now reached; reclassify them as routes:\n  ",
        paste(now_reached, collapse = "\n  "))
bad <- unr & (blank(reg$justification) | blank(reg$verification_refs) | blank(reg$validation_refs))
stop_if(any(bad), "unreached rows need justification, verification_refs and validation_refs")
miss <- setdiff(universe$route_id, reg$route_id)
stop_if(length(miss), "reachable routes with no register rows:\n  ", paste(miss, collapse = "\n  "))
ghost <- setdiff(reg$route_id[!unr], universe$route_id)
stop_if(length(ghost), "register rows for routes the code does not reach:\n  ", paste(unique(ghost), collapse = "\n  "))

pub <- startsWith(reg$status, "PUBLISHED")
bad <- pub & (blank(reg$citation) | blank(reg$locator) | reg$checked_against_pdf != "yes")
stop_if(any(bad), "PUBLISHED rows without citation, locator or checked_against_pdf = yes:\n  ",
        paste(reg$route_id[bad], reg$component[bad], collapse = "\n  "))
snc <- reg$status == "SOURCE-NOT-CHECKED"
stop_if(any(snc & (blank(reg$citation) | reg$checked_against_pdf != "source-not-checked")),
        "SOURCE-NOT-CHECKED rows need the full citation and checked_against_pdf = source-not-checked")
nis <- reg$status != "PUBLISHED-IN-SCOPE"
bad <- nis & (blank(reg$justification) | blank(reg$verification_refs) | blank(reg$validation_refs))
stop_if(any(bad), "rows not PUBLISHED-IN-SCOPE without justification, verification_refs or validation_refs:\n  ",
        paste(reg$route_id[bad], reg$component[bad], collapse = "\n  "))
bad <- reg$status == "PUBLISHED-EXTENDED" & blank(reg$extension_note)
stop_if(any(bad), "PUBLISHED-EXTENDED rows without extension_note:\n  ", paste(reg$route_id[bad], reg$component[bad], collapse = "\n  "))
bad <- reg$adequate == "no" & blank(reg$proposed_fix)
stop_if(any(bad), "adequate = no without proposed_fix:\n  ", paste(reg$route_id[bad], reg$component[bad], collapse = "\n  "))
## every verification ref names an existing test
tests <- do.call(rbind, lapply(list.files("tests/testthat", "^test-.*\\.R$", full.names = TRUE), function(f) {
  x <- readLines(f, warn = FALSE); st <- grep("^test_that\\(\"", x)
  if (!length(st)) return(NULL)
  data.frame(ref = paste0(basename(f), "::", sub("\",.*$", "", sub("^test_that\\(\"", "", x[st]))))
}))
refs <- unique(trimws(unlist(strsplit(reg$verification_refs[!blank(reg$verification_refs)], " ; ", fixed = TRUE))))
stop_if(length(setdiff(refs, tests$ref)), "verification refs that are not tests:\n  ",
        paste(setdiff(refs, tests$ref), collapse = "\n  "))
## no vendor names in the register (they are listed in the audit report only)
vend <- grepl("\\bSAS\\b|PROC |SPSS|Minitab|JMP|Stata", do.call(paste, reg))
stop_if(any(vend), "vendor names in provenance_map.csv rows: ", paste(which(vend), collapse = ", "))

# ---- outputs ---------------------------------------------------------------
outc <- merge(reg, universe, by = "route_id", all.x = TRUE, sort = FALSE)
outc$reached_on[startsWith(outc$route_id, "unreached:")] <- "not reached (see justification)"
outc <- outc[order(outc$verb, outc$design, outc$route_id, match(outc$component,
  c("centre", "variance", "df", "mls-bound", "limit", "df-fallback", "routing", "error"))), ]
utils::write.csv(outc, file.path(out_dir, "provenance.csv"), row.names = FALSE)

md <- c("# Provenance register", "",
        "Generated by `data-raw/validation/make_provenance.R` from `provenance_map.csv`; not part of the package.",
        "Each route is a code path reached by the enumeration (signature: verb | design | sides | target | construction;flags).",
        "", sprintf("%d routes, %d route x component rows; %d rows for guards no supported design reaches.",
                    length(unique(reg$route_id[!startsWith(reg$route_id, "unreached:")])),
                    sum(!startsWith(reg$route_id, "unreached:")), sum(startsWith(reg$route_id, "unreached:"))), "",
        "## Routes by status of their least-published component", "")
reg_r <- reg[!startsWith(reg$route_id, "unreached:"), ]
rank <- match(reg_r$status, c("PUBLISHED-IN-SCOPE", "PUBLISHED-EXTENDED", "CONVENTION", "PACKAGE-ORIGINAL", "SOURCE-NOT-CHECKED", "ENGINEERING"))
worst <- tapply(rank, reg_r$route_id, max)
vb <- tapply(reg_r$verb, reg_r$route_id, `[`, 1)
tab <- table(vb[names(worst)], c("PUBLISHED-IN-SCOPE", "PUBLISHED-EXTENDED", "CONVENTION", "PACKAGE-ORIGINAL", "SOURCE-NOT-CHECKED", "ENGINEERING")[worst])
md <- c(md, paste0("| verb | ", paste(colnames(tab), collapse = " | "), " |"),
        paste0("|", strrep("---|", ncol(tab) + 1)),
        vapply(rownames(tab), function(v) paste0("| ", v, " | ", paste(tab[v, ], collapse = " | "), " |"), ""), "")
na <- reg[reg$adequate == "no", ]
if (nrow(na)) md <- c(md, "## NOT ADEQUATE", "", unique(sprintf("- `%s` (%s): %s", na$route_id, na$component, na$proposed_fix)), "")
ur <- reg[startsWith(reg$route_id, "unreached:"), ]
if (nrow(ur)) md <- c(md, "## Guards no supported design reaches", "",
                      sprintf("- `%s` (%s, %s): %s", sub("^unreached:", "", ur$route_id), ur$component,
                              ur$status, ur$justification), "")
esc <- function(x) gsub("|", "\\|", x, fixed = TRUE)
for (v in sort(unique(outc$verb))) {
  md <- c(md, paste("##", v), "")
  for (d in sort(unique(outc$design[outc$verb == v]))) {
    x <- outc[outc$verb == v & outc$design == d, ]
    md <- c(md, paste("###", d), "", "| route | component | status | source, locator | adequate |", "|---|---|---|---|---|")
    md <- c(md, sprintf("| %s | %s | %s | %s | %s |", esc(paste(x$side, x$target, x$options)), x$component, x$status,
                        esc(ifelse(nzchar(x$citation), paste0(x$citation, ", ", x$locator), "")), x$adequate), "")
  }
}
writeLines(md, file.path(out_dir, "provenance.md"))
cat(sprintf("provenance: %d routes, %d rows (%d unreached-guard rows); %d not adequate; outputs in %s\n",
            length(unique(reg$route_id[!startsWith(reg$route_id, "unreached:")])), nrow(reg),
            sum(startsWith(reg$route_id, "unreached:")), sum(reg$adequate == "no"), out_dir))
