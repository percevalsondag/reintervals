# Validation evidence of reintervals 1.0.0, computed from the step-13, step-13b
# and step-13c decision files of the study repository (reintervals-simstudy). Every
# number that a warning, the help pages, the vignette "Validation summary" or
# NEWS quotes comes from here: the script writes R/validation-evidence.R (the
# internal table .validation_evidence, read by the warnings and the vignette)
# and data-raw/validation/out/*.csv / *.md (the class table and the NEWS
# numbers).
#
# Inputs (read-only; paths relative to the study repository):
#   step 13:  step13/PREREG.md; step13/harness/cells.csv (and the harness
#             generators step13/harness/R/{generators,truth}.R, run by the
#             off-catalog and multi-factor fixed-slope design guards);
#             step13/harness/out/study/decision/{report.md, units.csv,
#             strata.csv, selection.csv, cells_final.csv}
#   step 13b: step13b/PREREG.md; step13b/harness/cells13b.csv;
#             step13b/harness/out/study/decision/{units.csv,
#             strata.csv, cells_final.csv}; .../decision/rules/{rules.md,
#             rule_5_*.csv}
#   step 13c: step13c/PREREG.md; step13c/harness/out/stage3/classes.csv;
#             step13c/harness/out/stage3/decision/level_<0.80|0.90|0.99>/
#             <13|13b>/decision/{units.csv, strata.csv, cells_final.csv}
#             (the default arms of the coverage verbs, recomputed at confidence
#             0.80, 0.90 and 0.99 from the stored replicates of steps 13 and
#             13b, with new reruns where the decision needed them)
# The source commit of each file is recorded in the generated table
# (meta$sources).
#
# Usage (from the package root):
#   Rscript data-raw/validation/make_evidence.R [path to reintervals-simstudy]
#
# Definitions (stated in the vignette):
#   * a unit (arm x verb x target x side [x P x level]) passes when the frozen
#     decision rule (prereg section 3) says PASS;
#   * an option value is VALIDATED (class a) when every unit it was tested in
#     passes, VALIDATED WITH LIMITATIONS (class b) when at least one fails, NOT
#     VALIDATED (class c) when no unit exists or no selection rule passed;
#   * the failing strata of a failing unit are the strata that violate the
#     stratum condition (two or more rerun-confirmed cells below nominal -
#     2 MCSE) or hold a counted cell below nominal - 3 MCSE; when the unit
#     fails only through the 5% fraction, every stratum with a confirmed cell;
#   * the coverage range of a region is the lowest to the highest worst
#     (counted) coverage over its failing strata;
#   * a warning fires for a side (and, for tolerance intervals, a confidence
#     group: below 0.95 or 0.95 and above) where a failing unit has a stratum
#     whose worst coverage is below nominal (the WARN-scope deviation).

suppressPackageStartupMessages(library(utils))
source(file.path("data-raw", "validation", "sources.R"))
root <- simstudy_root(commandArgs(trailingOnly = TRUE))

D13  <- "step13/harness/out/study/decision"
D13b <- "step13b/harness/out/study/decision"
inputs <- c(
  prereg13 = "step13/PREREG.md", cells13 = "step13/harness/cells.csv",
  cells13b = "step13b/harness/cells13b.csv",
  report13 = file.path(D13, "report.md"), units13 = file.path(D13, "units.csv"),
  strata13 = file.path(D13, "strata.csv"), selection13 = file.path(D13, "selection.csv"),
  cellsfinal13 = file.path(D13, "cells_final.csv"),
  prereg13b = "step13b/PREREG.md", units13b = file.path(D13b, "units.csv"),
  strata13b = file.path(D13b, "strata.csv"), cellsfinal13b = file.path(D13b, "cells_final.csv"),
  rules13b = file.path(D13b, "rules", "rules.md"),
  widths13b = file.path(D13b, "rules", "rule_5_7_widths.csv"),
  rule51 = file.path(D13b, "rules", "rule_5_1_pi_default.csv"),
  rule52 = file.path(D13b, "rules", "rule_5_2_ci_default.csv"),
  rule53 = file.path(D13b, "rules", "rule_5_3_slope_pi_failing_strata.csv"),
  rule54 = file.path(D13b, "rules", "rule_5_4_reroute.csv"),
  rule55 = file.path(D13b, "rules", "rule_5_5_warning_summary.csv"),
  main13b = "step13b/harness/out/study/main")
## step 13c: one decision directory per (level, source study)
D13c <- "step13c/harness/out/stage3"
lv13c <- c("0.80", "0.90", "0.99")
in13c <- unlist(lapply(lv13c, function(lv) unlist(lapply(c("13", "13b"), function(st) {
  d <- file.path(D13c, "decision", paste0("level_", lv), st, "decision")
  stats::setNames(file.path(d, c("units.csv", "strata.csv", "cells_final.csv")),
                  paste0(c("units", "strata", "cellsfinal"), "13c_", st, "_", lv))
}))))
inputs <- c(inputs, prereg13c = "step13c/PREREG.md",
            classes13c = file.path(D13c, "classes.csv"), in13c)
sources <- data.frame(input = names(inputs), file = unname(inputs),
                      stamp = vapply(inputs, function(f) source_stamp(root, f), ""),
                      stringsAsFactors = FALSE, row.names = NULL)

u13  <- read_study(root, inputs[["units13"]]);  u13$study  <- "13"
s13  <- read_study(root, inputs[["strata13"]]); s13$study  <- "13"
u13b <- read_study(root, inputs[["units13b"]]); u13b$study <- "13b"
s13b <- read_study(root, inputs[["strata13b"]]); s13b$study <- "13b"
sel13 <- read_study(root, inputs[["selection13"]])
c13  <- read_study(root, inputs[["cellsfinal13"]]);  c13$study  <- "13"
c13b <- read_study(root, inputs[["cellsfinal13b"]]); c13b$study <- "13b"
grid13 <- read_study(root, inputs[["cells13"]])
w13b <- read_study(root, inputs[["widths13b"]])

units  <- rbind(u13[, intersect(names(u13), names(u13b))], u13b[, intersect(names(u13), names(u13b))])
strata <- rbind(s13[, intersect(names(s13), names(s13b))], s13b[, intersect(names(s13), names(s13b))])
cfin   <- rbind(c13[, intersect(names(c13), names(c13b))], c13b[, intersect(names(c13), names(c13b))])
## step 13c (study "13c", source_study 13 or 13b; the hypothesis and arm labels
## are those of the source study). Its units are kept apart from `units`, which
## holds the 0.95 units of steps 13 and 13b (the classes at 0.95 and the
## checks below read those); its strata and cells join `strata` and `cfin`
## (the keys carry the study and the level, so they never collide).
read13c <- function(kind) {
  x <- lapply(lv13c, function(lv) lapply(c("13", "13b"), function(st) {
    d <- read_study(root, inputs[[paste0(kind, "13c_", st, "_", lv)]])
    d$study <- "13c"; d$source_study <- st
    stopifnot(all(abs(d$level - as.numeric(lv)) < 1e-9))
    d
  }))
  x <- unlist(x, recursive = FALSE)
  nm <- Reduce(intersect, lapply(x, names))
  do.call(rbind, lapply(x, function(d) d[, nm]))
}
units13c <- read13c("units")
s13c <- read13c("strata"); c13c <- read13c("cellsfinal")
## the per-row run stamps (stamp_*) of the 13 / 13b cells are not in the 13c
## cell files (13c recomputes stored rows; its reruns carry the stamps of the
## original libraries in the study repository); they are NA here, unused below
for (k in setdiff(grep("^stamp_", names(cfin), value = TRUE), names(c13c))) c13c[[k]] <- NA
stopifnot(all(names(strata) %in% names(s13c)), all(names(cfin) %in% names(c13c)),
          all(units13c$status == "FINAL"))
strata <- rbind(strata, s13c[, names(strata)])
cfin   <- rbind(cfin, c13c[, names(cfin)])
## cells_final.csv holds the counted value of every (unit, decision cell): the
## rerun row (rerun_used = TRUE) where a pair was rerun (R1), otherwise the
## main-family row (including the R2-exempt pairs); the two never overlap
stopifnot(!anyDuplicated(with(cfin, paste(study, H, arm, target, cell_id, t0, side, P, level))))

ukey <- function(d) paste(d$study, d$H, d$arm, d$target, d$side,
                          ifelse(is.na(d$P), "", sprintf("%.2f", d$P)),
                          sprintf("%.2f", d$level), sep = "|")
units$key <- ukey(units); strata$key <- ukey(strata); cfin$key <- ukey(cfin)
units13c$key <- ukey(units13c)
strata$block <- sub("[|].*", "", strata$stratum)
cfin$block_s <- sub("[|].*", "", cfin$stratum)

## ---- design facts of each dataset-cell (observable terms) -------------------
grid13$tmax <- ifelse(grid13$block %in% c("G4", "G5"), 24,
               ifelse(grid13$block == "G5-W3", ifelse(grid13$dgp == "W3", 12, 24), NA))
grid13$n_lots <- ifelse(grid13$block == "G4" & grid13$schedule == "single_obs",
                        grid13$size + 3, grid13$size)
cfin$tmax <- grid13$tmax[match(cfin$cell_id, grid13$cell_id)]
cfin$schedule <- grid13$schedule[match(cfin$cell_id, grid13$cell_id)]
cfin$n_lots <- grid13$n_lots[match(cfin$cell_id, grid13$cell_id)]
cfin$n_per <- grid13$n[match(cfin$cell_id, grid13$cell_id)]
cfin$extrap <- !is.na(cfin$tmax) & !is.na(cfin$t0) & cfin$t0 > cfin$tmax

## ---- the units of every option value -----------------------------------------
## option, value, the study units that test it (study, H, arm; target / filter)
umap <- read.csv(text = "
option,value,study,H,arm,target
ci_df,satterthwaite,13,H1,satterthwaite,
ci_df,kenward-roger,13,H1,kenward-roger,
ci_df,kenward-roger,13b,H1:kenward-roger,kenward-roger,
ci_df,containment,13,H1,containment,
ci_df,containment,13b,H1:containment,containment,
ci_df,capped-kr,13b,H1:capped-kr,capped-kr,
slope_ci_df,hessian-satterthwaite,13,H2,hessian-satterthwaite,
slope_ci_df,kenward-roger,13,H2,kenward-roger,
slope_ci_df,k-minus-1,13,H2,k-minus-1,
pi_df,francq-satterthwaite,13,H6,francq-satterthwaite,
pi_df,francq-satterthwaite,13b,H6:francq-satterthwaite,francq-satterthwaite,
pi_df,containment,13,H6,containment,
pi_df,containment,13b,H6:containment,containment,
pi_df,capped,13b,H6:capped,capped,
pi_df,ratio-guard (pi_df_ratio 1.25),13b,H6:ratio-guard-1.25,ratio-guard-1.25,
pi_df,ratio-guard (pi_df_ratio 1.5),13b,H6:ratio-guard-1.5,ratio-guard-1.5,
pi_df,ratio-guard (pi_df_ratio 2),13b,H6:ratio-guard-2,ratio-guard-2,
ngm_method,package,13,H4,package,
ngm_method,broad-inference,13,H4,broad-inference,
ngm_method,hts,13,H4,hts,
ngm_method,classical,13,H4,classical,
slope_ngm_method,reml,13,H3,reml,
slope_ngm_method,broad-inference,13,H3,broad-inference,
slope_ngm_method,gpq,13,H3,gpq,
slope_ngm_method,fv-anova,13,H3,fv-anova,
slope_pi_method,reml,13,PI-slope,default,
slope_pi_method,reml,13b,PI-slope:reml,reml,
slope_pi_method,fv-anova,13b,PI-slope:fv-anova,fv-anova,
slope_pi_method,hybrid,13b,PI-slope:hybrid,hybrid,
gpq_two_sided,approx,13,TI-gpq,default,
gpq_two_sided,approx,13b,TI-gpq-rs:gpq-approx,gpq-approx,
gpq_two_sided,content,13b,TI-gpq-rs:gpq-content,gpq-content,
gpq_two_sided,content,13b,TI-gpq-ri:gpq-content,gpq-content,
gpq_two_sided,content,13b,TI-gpq-ri[G6-within]:gpq-content,gpq-content,
method (ti_lmm),auto: anova-mls,13,TI-anova-mls,default,
method (ti_lmm),auto: anova-mls,13b,TI-auto:anova-mls,auto,
method (ti_lmm),auto: ems-mls,13,TI-ems-mls,default,
method (ti_lmm),auto: ems-mls,13b,TI-auto:ems-mls,auto,
method (ti_lmm),auto: gpq (random slope),13,TI-gpq,default,
method (ti_lmm),auto: gpq (random slope),13b,TI-gpq-rs:gpq-approx,gpq-approx,
method (ti_lmm),forced anova-mls,13b,TI-forced:anova-mls,forced-anova-mls,
method (ti_lmm),forced ems-mls,13b,TI-forced:ems-mls,forced-ems-mls,
method (ti_lmm),gpq (random intercept),13b,TI-gpq-ri:gpq-approx,gpq-approx,
method (ti_lmm),gpq (random intercept),13b,TI-gpq-ri[G6-within]:gpq-approx,gpq-approx,
reroute,TRUE (ti_reroute_dfT 15),13b,TI-reroute[G4]:reroute-15,reroute-15,
reroute,TRUE (ti_reroute_dfT 20),13b,TI-reroute[G4]:reroute-20,reroute-20,
reroute,TRUE (ti_reroute_dfT 30),13b,TI-reroute[G4]:reroute-30,reroute-30,
", stringsAsFactors = FALSE, colClasses = "character")
umap$target[is.na(umap$target)] <- ""

units_of <- function(option, value) {
  m <- umap[umap$option == option & umap$value == value, ]
  out <- do.call(rbind, lapply(seq_len(nrow(m)), function(i)
    units[units$study == m$study[i] & units$H == m$H[i] & units$arm == m$arm[i], ]))
  ## gpq_two_sided changes the two-sided GPQ rows only: its one-sided rows are
  ## the same interval whatever the value
  if (!is.null(out) && option == "gpq_two_sided") out <- out[out$side == "two.sided", ]
  out
}

## ---- failing strata (see the header) -------------------------------------------
below3_cells <- cfin[cfin$below3_final %in% TRUE, ]
failing_strata <- function(uk) {
  st <- strata[strata$key == uk, ]
  b3 <- unique(below3_cells$stratum[below3_cells$key == uk])
  f <- st[!st$stratum_ok %in% TRUE | st$stratum %in% b3, ]
  f <- f[f$n_confirmed_below2 > 0 | f$stratum %in% b3, ]
  if (!nrow(f)) f <- st[st$n_confirmed_below2 > 0, ]
  f
}
## the counted cells of a unit in the given strata that are confirmed below
## nominal - 2 MCSE (the cells that locate the failure)
failing_cells <- function(uk, strata_names) {
  x <- cfin[cfin$key == uk & cfin$stratum %in% strata_names, ]
  x[x$confirmed_below2 %in% TRUE, ]
}

## ---- observable wording -----------------------------------------------------
block_label <- c(
  "G1" = "one-way random-intercept models without covariates",
  "G2" = "two-fold nested random-intercept models",
  "G3" = "crossed random-intercept models with interaction",
  "G4" = "fixed-slope random-intercept models (time covariate)",
  "G5" = "random-slope models",
  "G5-W3" = "random-slope models (W3 design)",
  "G6-within" = "one-way random-intercept models with a within-group factor",
  "G6-between" = "one-way random-intercept models with a between-group covariate",
  "G6-nested" = "nested random-intercept models with a within-cell factor",
  "G6-crossed" = "crossed random-intercept models with a within-cell factor")
size_word <- c("G1" = "groups", "G2" = "top-level groups", "G3" = "levels (A x B)",
               "G4" = "lots", "G5" = "lots", "G5-W3" = "lots", "G6-within" = "groups",
               "G6-between" = "groups", "G6-nested" = "top-level groups",
               "G6-crossed" = "levels (A x B)")
regime_word <- function(r) {
  w <- c(lot_dominant = "lot-dominant variance", residual_dominant = "residual-dominant variance",
         near_singular = "near-zero slope variance", fixed_slope = "zero slope variance",
         negative_corr = "negative intercept-slope correlation",
         A_dominant = "dominant top-factor variance", B_dominant = "dominant nested-factor variance",
         A_zero = "zero top-factor variance", AB_zero = "zero interaction variance",
         mixed = "mixed variance components")
  rho <- grepl("^rho=", r)
  out <- ifelse(r %in% names(w), w[r], r)
  out[rho] <- NA
  list(rho = as.numeric(sub("rho=", "", r[rho])), words = unique(stats::na.omit(out)))
}
fmt3 <- function(x) sprintf("%.3f", x)
fmt_rng <- function(lo, hi) if (fmt3(lo) == fmt3(hi)) fmt3(lo) else paste0(fmt3(lo), "-", fmt3(hi))

## one region phrase per block of the failing strata
region_phrase <- function(fs, cells) {
  parts <- lapply(split(fs, fs$block), function(b) {
    blk <- b$block[1]
    sz <- sub("^[^|]*[|][A-Za-z]+=([^|]*)[|].*$", "\\1", b$stratum)
    reg <- sub("^.*[|]", "", b$stratum)
    cb <- cells[cells$block_s == blk, ]
    nl <- sort(unique(cb$n_lots))
    sizes <- if (blk %in% c("G4", "G5", "G5-W3") && length(nl)) nl else
      sort(unique(suppressWarnings(as.numeric(sz))))
    if (!length(sizes) || anyNA(sizes)) sizes <- sort(unique(sz))
    rw <- regime_word(reg)
    if (blk == "G5-W3") {
      rw$words <- unique(ifelse(grepl("^sigma1=", reg),
                                paste0("slope SD ", sub("sigma1=", "", reg)),
                                paste0("pilot regime ", reg)))
    }
    regime <- c(if (length(rw$rho)) paste0("between-group share of the variance ",
                                            paste(fmt_num(sort(unique(rw$rho))), collapse = ", ")),
                rw$words)
    sched <- sort(unique(stats::na.omit(cb$schedule)))
    sched <- sched[sched != ""]
    t0s <- sort(unique(stats::na.omit(cb$t0)))
    ext <- if (nrow(cb) && any(!is.na(cb$tmax))) {
      if (all(cb$extrap)) "t0 beyond the observed time range"
      else if (any(cb$extrap)) "t0 within and beyond the observed time range"
      else "t0 within the observed time range"
    } else NULL
    n_per <- sort(unique(stats::na.omit(cb$n_per)))
    txt <- paste0(block_label[[blk]], ", ", paste(sizes, collapse = ", "), " ",
                  size_word[[blk]],
                  if (blk == "G1" && length(n_per)) paste0(" (n = ", paste(n_per, collapse = ", "),
                                                           " per group)"),
                  if (length(sched)) paste0(", ", paste(gsub("_", "-", sched), collapse = " / "),
                                            if (length(sched) > 1) " schedules" else " schedule"),
                  if (!is.null(ext)) paste0(", ", ext),
                  if (length(regime)) paste0(" [", paste(regime, collapse = "; "), "]"),
                  ": worst ", fmt_rng(min(b$worst), max(b$worst)))
    data.frame(block = blk, region = txt, lo = min(b$worst), hi = max(b$worst),
               sizes = paste(sizes, collapse = ","), n_lots_max = if (length(nl)) max(nl) else NA,
               extrap_only = if (nrow(cb) && any(!is.na(cb$tmax))) all(cb$extrap) else NA,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, parts)
}
fmt_num <- function(x) format(x, trim = TRUE, drop0trailing = TRUE)

## ---- the regions in observable terms, for the messages and the validation notes --
## The region phrases above also state the simulated variance settings and are
## read by the vignette's tables. The messages and notes of the package say only
## what a user can see in a design (the random part, the numbers of lots or
## groups, the sampling schedule, the evaluation time) and quote the lowest
## coverage: the table `regions`, one row per observable design of a limitation
## row. The block G5-W3 holds two of them: the cells of the W3 data-generating
## model (20 or 40 lots, months 0, 3, 6, 9 and 12) and the phase-0 cells rerun
## from the pilot (6 or 10 lots, every lot at months 0, 3, ..., 24), which have
## the design of the balanced G5 cells and are counted with them.
or_list <- function(x) {
  if (length(x) < 2L) return(as.character(x))
  paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])
}
obs_design <- c(
  "G1" = "one grouping factor, no covariate",
  "G2" = "two nested grouping factors, no covariate",
  "G3" = "two crossed grouping factors with their interaction, no covariate",
  "G4" = "random intercept with a fixed time slope",
  "G5" = "random intercept and slope",
  "W3" = "random intercept and slope",
  "G6-within" = "one grouping factor and a covariate that varies within groups",
  "G6-between" = "one grouping factor and a covariate that is constant within groups",
  "G6-nested" = "two nested grouping factors and a covariate that varies within groups",
  "G6-crossed" = paste("two crossed grouping factors with their interaction and a covariate",
                       "that varies within groups"))
schedule_word <- c(full = "all lots at every time point", balanced = "all lots at every time point",
                   staggered = "staggered entry", single_obs = "some lots with a single observation",
                   unequal_leverage = "every second lot measured only at months 0, 12 and 24")
obs_block <- function(stratum) {
  b <- sub("[|].*$", "", stratum)
  ifelse(b != "G5-W3", b, ifelse(grepl("[|]sigma1=", stratum), "W3", "G5"))
}
## the grid behind the wording above
local({
  w3 <- grid13[grid13$block == "G5-W3", ]
  stopifnot(identical(obs_block(w3$stratum) == "W3", w3$dgp == "W3"),
            all(w3$size[w3$dgp == "W3"] %in% c(20, 40)),
            all(w3$size[w3$dgp != "W3"] %in% c(6, 10)), all(w3$schedule == "balanced"))
  t0w <- cfin$t0[cfin$cell_id %in% w3$cell_id[w3$dgp == "W3"]]
  stopifnot(setequal(t0w, c(6, 12)))
})
observable_rows <- function(fs, cells) {
  cells$obs <- obs_block(cells$stratum)
  parts <- lapply(split(fs, obs_block(fs$stratum)), function(b) {
    blk <- obs_block(b$stratum[1])
    cb <- cells[cells$obs == blk, ]
    lots <- blk %in% c("G4", "G5", "W3")
    sz <- sub("^[^|]*[|][A-Za-z]+=([^|]*)[|].*$", "\\1", b$stratum)
    nl <- sort(unique(cb$n_lots))
    sizes <- if (lots && length(nl)) nl else sort(unique(suppressWarnings(as.numeric(sz))))
    if (!length(sizes) || anyNA(sizes)) sizes <- sort(unique(sz))
    noun <- if (lots) "lots" else if (blk %in% c("G3", "G6-crossed")) "levels" else
      if (blk %in% c("G2", "G6-nested")) "top-level groups" else "groups"
    short <- paste0(obs_design[[blk]], ", ", or_list(gsub("x", " x ", sizes)), " ", noun)
    n_per <- sort(unique(stats::na.omit(cb$n_per)))
    sched <- intersect(names(schedule_word), cb$schedule)
    where <- if (blk == "W3") {
      paste0(short, " measured at 0, 3, 6, 9 and 12 months, evaluated at month ",
             or_list(sort(unique(cb$t0))))
    } else {
      paste0(short,
             if (blk == "G1" && length(n_per)) paste0(", ", or_list(n_per),
                                                      " observations per group"),
             if (length(sched)) paste0(", ", or_list(unique(unname(schedule_word[sched])))),
             if (nrow(cb) && any(!is.na(cb$tmax))) paste0(", ",
               if (all(cb$extrap)) "beyond" else if (any(cb$extrap)) "inside or beyond"
               else "inside", " the observed time range"))
    }
    data.frame(design = blk, lots = paste(sizes, collapse = ","), short = short,
               where = where, lo = min(b$worst), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, parts)
  out[order(out$lo), ]
}
obs_rows <- list()

lvl_group <- function(level) ifelse(level < 0.95 - 1e-9, "lt95", "ge95")

## the limitation rows of a set of units: one row per (failing unit, block)
limit_rows <- function(id, us, merge_studies = FALSE) {
  us <- us[!us$PASS, , drop = FALSE]
  ## WARN scope: a failing unit with no stratum below nominal does not fire
  keep <- vapply(us$key, function(uk) {
    st <- strata[strata$key == uk, ]; any(st$worst < st$nominal)
  }, TRUE)
  us <- us[keep, , drop = FALSE]
  if (!nrow(us)) return(NULL)
  us$level_group <- lvl_group(us$level)
  grp <- split(us, paste(if (merge_studies) "" else us$study, us$target, us$side,
                         us$level_group))
  out <- lapply(grp, function(g) {
    fs <- do.call(rbind, lapply(g$key, failing_strata))
    if (is.null(fs) || !nrow(fs)) return(NULL)
    ## one row per stratum: its worst coverage over the units of the group
    fs <- fs[order(fs$worst), ]; fs <- fs[!duplicated(fs$stratum), ]
    cells <- do.call(rbind, lapply(g$key, function(uk) failing_cells(uk, fs$stratum)))
    rp <- region_phrase(fs, cells)
    ob <- observable_rows(fs, cells)
    P <- if (all(is.na(g$P))) NA_character_ else
      paste(fmt_num(sort(unique(g$P[sapply(g$key, function(uk) nrow(failing_strata(uk)) > 0)]))),
            collapse = ", ")
    if (merge_studies) obs_rows[[length(obs_rows) + 1L]] <<- cbind(
      data.frame(id = id, study = paste(sort(unique(g$study)), collapse = ", "),
                 target = g$target[1], side = g$side[1], level_group = g$level_group[1], P = P,
                 levels = paste(fmt_num(sort(unique(g$level))), collapse = ", "),
                 stringsAsFactors = FALSE), ob, row.names = NULL)
    cbind(data.frame(id = id, study = paste(sort(unique(g$study)), collapse = ", "),
                     target = g$target[1], side = g$side[1],
                     level_group = g$level_group[1], P = P,
                     levels = paste(fmt_num(sort(unique(g$level))), collapse = ", "),
                     units = paste(sort(unique(paste(g$H, g$arm))), collapse = "; "),
                     stringsAsFactors = FALSE), rp, row.names = NULL)
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}

## ---- classes -------------------------------------------------------------------
cls_rows <- list()
add_class <- function(option, value, class, region, evidence, default = FALSE) {
  cls_rows[[length(cls_rows) + 1L]] <<- data.frame(option = option, value = value,
    default = default, class = class, tested = region, evidence = evidence,
    stringsAsFactors = FALSE)
}
## the names of the studies in the texts (the file names keep the step numbers)
study_name <- c("13" = "validation study 1", "13b" = "validation study 2",
                "13c" = "validation study 3")
unit_summary <- function(us) {
  agg <- aggregate(PASS ~ study, us, function(p) sprintf("%d/%d units pass", sum(p), length(p)))
  paste(paste0(study_name[agg$study], ": ", agg$PASS), collapse = "; ")
}
tested_region <- function(us) {
  st <- strata[strata$key %in% us$key, ]
  b <- sort(unique(st$block))
  sides <- paste(unique(us$side), collapse = ", ")
  paste0(paste(b, collapse = ", "), " (", length(unique(st$stratum)), " strata); sides: ", sides,
         if (any(!is.na(us$P))) paste0("; (P, level): ",
           paste(unique(sprintf("(%.2f, %.2f)", us$P, us$level)), collapse = " ")) else
             paste0("; level ", paste(unique(us$level), collapse = ", ")))
}
classify <- function(option, value, default = FALSE) {
  us <- units_of(option, value)
  if (is.null(us) || !nrow(us)) {
    add_class(option, value, "c", "not simulated", "no unit", default); return(invisible())
  }
  add_class(option, value, if (all(us$PASS)) "a" else "b", tested_region(us),
            unit_summary(us), default)
}
defaults <- c(ci_df = "capped-kr", slope_ci_df = "k-minus-1", pi_df = "capped",
              ngm_method = "package", slope_ngm_method = "fv-anova",
              slope_pi_method = "reml", gpq_two_sided = "approx")
for (i in seq_len(nrow(umap))) {
  o <- umap$option[i]; v <- umap$value[i]
  if (any(vapply(cls_rows, function(r) r$option == o && r$value == v, TRUE))) next
  classify(o, v, default = identical(unname(defaults[o]), v) ||
             (o == "method (ti_lmm)" && grepl("^auto", v)))
}
cls <- do.call(rbind, cls_rows)
## class c by rule: reroute (rule 5.4: no threshold passed), pi_df_ratio outside
## the tested passing values, a non-default M, forced MLS engines one-sided
r54 <- read_study(root, inputs[["rule54"]])
cls$class[cls$option == "reroute"] <- "c"
cls$evidence[cls$option == "reroute"] <- paste0(cls$evidence[cls$option == "reroute"],
  "; no switching threshold met the criteria")
cls <- rbind(cls, data.frame(option = c("M", "method (ti_lmm)", "method (ti_lmm)",
                                        "pi_df", "pi_df"),
  value = c("below 20000 (larger M only reduces Monte Carlo error)", "forced anova-mls, one-sided",
            "forced ems-mls, one-sided", "ratio-guard, pi_df_ratio < 1.25",
            "ratio-guard, pi_df_ratio > 1.5"),
  default = FALSE, class = "c", tested = "not simulated",
  evidence = c("every GPQ unit ran at M = 20000", "validation study 2 ran the forced methods two-sided only",
               "validation study 2 ran the forced methods two-sided only",
               "tested values 1.25, 1.5 (pass) and 2 (fails)",
               "tested values 1.25, 1.5 (pass) and 2 (fails)"),
  stringsAsFactors = FALSE))
cls$class[cls$option == "pi_df" & cls$value == "ratio-guard (pi_df_ratio 2)"] <- "c"
cls$evidence[cls$option == "pi_df" & cls$value == "ratio-guard (pi_df_ratio 2)"] <-
  paste0(cls$evidence[cls$option == "pi_df" & cls$value == "ratio-guard (pi_df_ratio 2)"],
         "; outside the passing range [1.25, 1.5]")
## class c by design: the off-catalog random-intercept designs, where ci_lmm()
## and pi_lmm() run (ems-mls), class c with a design warning on every call
## (reintervals_design_warning), and
## ti_lmm() / new_group_mean_lmm() error. The labels come from the package's
## .unsimulated_design() (R/design-detect.R), which the warning also uses.
## Guard 1: the study grid's designs are the known set (stops if it gains one).
## Guard 2: every grid cell (step 13; the 13b grid is a subset of it) is
## drawn by the harness's own generator, its grouping factors are
## classified by the package's classify_design(), and no cell may map to an
## off-catalog design (0 hits per type, or the script stops).
grid_designs <- sort(unique(c(sub("\\|.*$", "", grid13$stratum),
                              sub("\\|.*$", "", strata$stratum))))
known_designs <- c("G1", "G2", "G3", "G4", "G5", "G5-W3", "G6-between",
                   "G6-crossed", "G6-nested", "G6-within")
if (!identical(grid_designs, sort(known_designs)))
  stop("study grid designs changed: ", paste(grid_designs, collapse = ", "),
       "; review the not-simulated design rows")
grid13b <- read_study(root, inputs[["cells13b"]])
if (!all(grid13b$cell_id %in% grid13$cell_id))
  stop("the step-13b grid has cells outside the step-13 grid")
design_env <- new.env()
sys.source(file.path("R", "design-detect.R"), design_env)
harness_env <- new.env()
for (f in c("generators.R", "truth.R"))
  sys.source(file.path(root, "step13", "harness", "R", f), harness_env)
offcat_types <- c("crossed-no-interaction", "unsupported-3factor", "unsupported-4factor")
offcat_labels <- vapply(offcat_types, design_env$.unsimulated_design, "")
## Guard 3 (same draws): no grid cell is a random-intercept model with more
## than one grouping factor and a fixed slope, the design ti_lmm() refuses
## (.multi_factor_fixed_slope(), R/design-detect.R); 0 hits, or the script stops.
grid_info <- local({
  old_seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old_seed)) assign(".Random.seed", old_seed, globalenv()))
  set.seed(1)
  lapply(seq_len(nrow(grid13)), function(i) {
    g <- harness_env$generate(as.list(grid13[i, ]))
    lf <- lme4::lFormula(g$f, g$d)
    fl <- lf$reTrms$flist
    rs <- any(vapply(lf$reTrms$cnms, function(x) any(x != "(Intercept)"), logical(1)))
    tl <- attr(stats::terms(lme4::nobars(g$f)), "term.labels")
    tn <- design_env$.fixed_time_column(fl, lf$fr, tl, sum(colnames(lf$X) != "(Intercept)"))
    ## the design class, as the package's warning computes it on the fit
    fit <- suppressWarnings(suppressMessages(lme4::lmer(g$f, g$d)))
    dc <- design_env$.design_class_of(fit)
    list(type = design_env$classify_design(fl, nrow(g$d))$type,
         mffs = !rs && design_env$.multi_factor_fixed_slope(fl, tn),
         fs = !rs && !is.na(tn), nf = length(fl),
         key = dc$key, random = dc$random, fixed = dc$fixed, balance = dc$balance)
  })
})
grid_types <- vapply(grid_info, `[[`, "", "type")
mffs_hits <- sum(vapply(grid_info, `[[`, TRUE, "mffs"))
cat(sprintf(paste0("multi-factor fixed-slope guard: %d grid cells checked; fixed-slope cells %d ",
                   "(all with one grouping factor: %s); refused-design hits: %d\n"),
            nrow(grid13), sum(vapply(grid_info, `[[`, TRUE, "fs")),
            all(vapply(Filter(function(x) x$fs, grid_info), `[[`, 0L, "nf") == 1L), mffs_hits))
if (mffs_hits > 0L)
  stop("a study grid cell is a nested / crossed fixed-slope design, which ti_lmm() refuses")
grid_labels <- vapply(grid_types, design_env$.unsimulated_design, "")
grid_hits <- vapply(offcat_labels, function(l) sum(grid_labels %in% l), 0L)
cat(sprintf("off-catalog design guard: %d grid cells checked (%d of them run in 13b); hits: %s\n",
            nrow(grid13), sum(grid13b$in_13b %in% TRUE),
            paste(sprintf("%s %d", offcat_types, grid_hits), collapse = ", ")))
if (any(grid_hits > 0L) || any(!is.na(grid_labels)))
  stop("a study grid cell has an off-catalog design; review the class-c design rows")
cls <- rbind(cls, data.frame(option = "design (ci_lmm, pi_lmm)",
  value = unname(offcat_labels),
  default = TRUE, class = "c", tested = "not simulated",
  evidence = paste0("no cell: the ", nrow(grid13), " grid cells classify as ",
                    paste(sort(unique(grid_types)), collapse = ", "),
                    "; class c, warns on every call (reintervals_design_warning)"),
  stringsAsFactors = FALSE))

## Nested and crossed-with-interaction random intercepts with a fixed slope:
## ci_lmm(), pi_lmm() and new_group_mean_lmm() compute on them (ti_lmm()
## refuses them); guard 3 above stops the script if a grid cell is one.
mffs_types <- c("nested", "crossed")
cls <- rbind(cls, data.frame(option = "design (ci_lmm, pi_lmm, new_group_mean_lmm)",
  value = unname(vapply(mffs_types, design_env$.mffs_design_label, "")),
  default = TRUE, class = "c", tested = "not simulated",
  evidence = paste0("no cell: the ", nrow(grid13), " grid cells have no random-intercept ",
                    "model with more than one grouping factor and a fixed slope (",
                    mffs_hits, " hits); class c, warns on every call (reintervals_design_warning)"),
  stringsAsFactors = FALSE))

## ---- the covered design classes ---------------------------------------------------
## The design class (.design_class_of(), R/design-detect.R: random part, fixed
## part, balance where the dispatch depends on it) of every grid cell, fitted
## on the same draws as the guards above. On a model whose class is not in this
## list every verb reports class c and warns on every call
## (reintervals_design_warning).
grid_block <- sub("\\|.*$", "", grid13$stratum)
gk <- data.frame(cell_id = grid13$cell_id, block = grid_block,
                 in_13b = grid13$cell_id %in% grid13b$cell_id[grid13b$in_13b %in% TRUE],
                 design = vapply(grid_info, `[[`, "", "key"),
                 random = vapply(grid_info, `[[`, "", "random"),
                 fixed = vapply(grid_info, `[[`, "", "fixed"),
                 balance = vapply(grid_info, `[[`, "", "balance"), stringsAsFactors = FALSE)
covered <- do.call(rbind, lapply(split(gk, gk$design), function(x) data.frame(
  design = x$design[1], random = x$random[1], fixed = x$fixed[1], balance = x$balance[1],
  n_cells = nrow(x), n_cells_13b = sum(x$in_13b),
  blocks = paste(unique(x$block), collapse = ", "),
  cells = paste(x$cell_id, collapse = ";"), stringsAsFactors = FALSE)))
covered <- covered[order(covered$random, covered$fixed, covered$balance), ]
rownames(covered) <- NULL
stopifnot(sum(covered$n_cells) == nrow(grid13), !anyDuplicated(covered$design))
cat(sprintf("covered design classes: %d, from %d grid cells (%d of them run in 13b)\n",
            nrow(covered), nrow(grid13), sum(gk$in_13b)))
## The five class-c design rows above are outside the covered list (their
## random part, or their fixed slope on two grouping factors, is in no cell).
stopifnot(!any(covered$random %in% offcat_labels),
          !any(covered$fixed == "fixed time slope" & grepl("nested|crossed", covered$random)))
## The designs that warn since the covered list replaced the five hard-coded
## routes: one class-c row each, with a design class that falls in it (checked
## to be outside the covered list). A crossed design has no between-group
## covariate: a covariate constant within the levels of one factor varies
## within the levels of the other, so a numeric one is a fixed slope
## (.fixed_time_column()) and falls in the crossed fixed-slope row above.
newly <- data.frame(
  value = unname(design_env$.uncovered_design_rows),
  example = c(
    "random intercept, one grouping factor | 2 fixed-effect terms (between-group, within-group), 2 coefficients | ",
    "random intercept, nested | one between-group covariate | balanced",
    "random intercept, crossed with interaction | 2 fixed-effect terms (within-group, within-group), 2 coefficients | balanced",
    "random intercept, crossed with interaction | one within-group covariate | unbalanced",
    "random slope, other structure | fixed time slope | ",
    "random intercept, one grouping factor | no intercept | "),
  stringsAsFactors = FALSE)
## each example class is uncovered and falls in its own row
ex_parts <- strsplit(newly$example, " | ", fixed = TRUE)
ex_row <- vapply(ex_parts, function(p) design_env$.uncovered_design_row(
  list(random = p[1], fixed = p[2], balance = if (length(p) > 2) p[3] else "")), "")
stopifnot(identical(ex_row, newly$value))
stopifnot(!any(newly$example %in% covered$design))
cls <- rbind(cls, data.frame(option = "design (every verb)", value = newly$value,
  default = TRUE, class = "c", tested = "not simulated",
  evidence = paste0("no cell: the ", nrow(grid13), " grid cells fall in ", nrow(covered),
                    " covered design classes (out/covered_designs.csv); class c, warns ",
                    "on every call (reintervals_design_warning)"),
  stringsAsFactors = FALSE))

## ---- the classes of the coverage-verb defaults per confidence level ----------------
## Steps 13 and 13b ran every confidence, prediction and new-group-mean unit at
## confidence 0.95; step 13c recomputed the units of the six default arms at
## 0.80, 0.90 and 0.99 (from the stored replicates, with new reruns where the
## decision needed them). The class of a default at a level and side is a
## when every unit of that side passes, b when one fails (13c PREREG section 7);
## at 0.95 it is read from the units of steps 13 and 13b, elsewhere from 13c.
## Non-default arms were not in the scope of 13c: class c away from 0.95.
def6 <- data.frame(
  verb = c("CI", "CI", "PI", "PI", "NGM", "NGM"),
  option = c("ci_df", "slope_ci_df", "pi_df", "slope_pi_method", "ngm_method", "slope_ngm_method"),
  value = c("capped-kr", "k-minus-1", "capped", "reml", "package", "fv-anova"),
  stringsAsFactors = FALSE)
stopifnot(all(def6$value == defaults[def6$option]))
units_at <- function(option, value, level) {
  if (abs(level - 0.95) < 1e-9) {
    us <- units_of(option, value)
    return(us[abs(us$level - 0.95) < 1e-9, , drop = FALSE])
  }
  m <- umap[umap$option == option & umap$value == value, ]
  do.call(rbind, lapply(seq_len(nrow(m)), function(i)
    units13c[units13c$source_study == m$study[i] & units13c$H == m$H[i] &
               units13c$arm == m$arm[i] & abs(units13c$level - level) < 1e-9, ]))
}
all_lv <- sort(unique(c(0.95, units13c$level)))
level_classes <- do.call(rbind, lapply(seq_len(nrow(def6)), function(i)
  do.call(rbind, lapply(all_lv, function(lv) {
    us <- units_at(def6$option[i], def6$value[i], lv)
    do.call(rbind, lapply(c("two.sided", "lower", "upper"), function(sd) {
      x <- if (is.null(us)) us else us[us$side == sd, , drop = FALSE]
      n <- if (is.null(x)) 0L else nrow(x)
      data.frame(verb = def6$verb[i], option = def6$option[i], value = def6$value[i],
                 level = lv, side = sd,
                 class = if (!n) "c" else if (all(x$PASS)) "a" else "b",
                 n_units = n, n_failing = if (n) sum(!x$PASS) else 0L,
                 worst = if (n) min(x$worst) else NA_real_,
                 studies = if (n) paste(sort(unique(x$study)), collapse = ", ") else "",
                 stringsAsFactors = FALSE)
    }))
  }))))
rownames(level_classes) <- NULL
## every default is decided at every level and side
stopifnot(all(level_classes$n_units > 0L))
## the 0.95 rows agree with the class table (b iff some side fails)
for (i in seq_len(nrow(def6))) {
  x <- level_classes[level_classes$option == def6$option[i] & level_classes$level == 0.95, ]
  stopifnot(identical(if (any(x$class == "b")) "b" else "a",
                      cls$class[cls$option == def6$option[i] & cls$value == def6$value[i]]))
}
## and every level agrees with the study's own class table (step 13c stage 3)
cl13c <- read_study(root, inputs[["classes13c"]])
cl13c <- cl13c[cl13c$side != "all", ]
chk <- merge(level_classes, cl13c[, c("level", "option", "value", "side", "class")],
             by = c("level", "option", "value", "side"), suffixes = c("", "_study"))
stopifnot(nrow(chk) == nrow(level_classes), identical(chk$class, chk$class_study))
cat(sprintf("level classes: %d rows (%d defaults x %d levels x 3 sides), agree with step 13c classes.csv\n",
            nrow(level_classes), nrow(def6), length(all_lv)))

## The tested confidence levels of the coverage verbs: the levels at which
## every default arm of the verb was decided (13c PREREG D5). ci_lmm(),
## pi_lmm() and new_group_mean_lmm() report class c for a requested level not
## among them, with one reintervals_validation_message per session per verb
## and level (.note_untested_level(), R/validation-policy.R); the tolerance
## intervals follow the tested (P, level) pairs below.
verb_of_unit <- c(ci_lmm = "CI", pi_lmm = "PI", new_group_mean_lmm = "NGM")
tested_levels <- lapply(verb_of_unit, function(v) {
  x <- level_classes[level_classes$verb == v, ]
  ok <- tapply(x$n_units > 0L, x$level, all)
  sort(as.numeric(names(ok)[ok]))
})
stopifnot(all(lengths(tested_levels) > 0L))
## one class-c row for the three verbs: they share their tested levels (the
## script stops if they diverge, so that the row label stays true)
stopifnot(length(unique(tested_levels)) == 1L)
lvl_txt <- paste(sprintf("%.2f", tested_levels[[1]]), collapse = ", ")
lvl13c_txt <- paste(sprintf("%.2f", setdiff(tested_levels[[1]], 0.95)), collapse = ", ")
cls <- rbind(cls, data.frame(option = "level (ci_lmm, pi_lmm, new_group_mean_lmm)",
  value = paste("confidence other than", lvl_txt),
  default = TRUE, class = "c", tested = "not simulated",
  evidence = sprintf(paste0("the defaults were decided at confidence 0.95 (validation studies 1 and 2, ",
                            "%d units) and %s (validation study 3, %d units); class c, one message per session ",
                            "(reintervals_validation_message)"),
                     sum(units$verb %in% verb_of_unit), lvl13c_txt, nrow(units13c)),
  stringsAsFactors = FALSE))
cls <- rbind(cls, data.frame(option = "level (non-default arms of ci_lmm, pi_lmm, new_group_mean_lmm)",
  value = "confidence other than 0.95",
  default = FALSE, class = "c", tested = "not simulated",
  evidence = paste0("validation study 3 decided the defaults only; the other options ran at confidence ",
                    "0.95 (validation studies 1 and 2); class c, one message per session (reintervals_validation_message)"),
  stringsAsFactors = FALSE))

## The tested pairs of content and confidence of the tolerance intervals: every
## tolerance-interval unit group of steps 13 and 13b (study, route, target and
## side) ran the same pairs (the script stops if one did not). ti_lmm(),
## ti_anova_raw() and ti_gpq_raw() report class c at any other pair, on every
## route and target, with one reintervals_validation_message per session per
## verb and pair (.note_untested_pair(), R/validation-policy.R).
ti_units <- units[!is.na(units$P), ]
pairs_of <- function(x) {
  p <- unique(x[, c("P", "level")]); p <- p[order(p$P, p$level), ]
  rownames(p) <- NULL
  p
}
tested_pairs <- pairs_of(ti_units)
stopifnot(nrow(ti_units) > 0L, nrow(tested_pairs) > 0L,
          all(vapply(split(ti_units, paste(ti_units$study, ti_units$H, ti_units$arm,
                                           ti_units$target, ti_units$side, sep = "|")),
                     function(x) isTRUE(all.equal(pairs_of(x), tested_pairs)), TRUE)))
cls <- rbind(cls, data.frame(option = "P and level (ti_lmm, ti_anova_raw, ti_gpq_raw)",
  value = paste("content/confidence pair other than",
                paste(sprintf("%.2f/%.2f", tested_pairs$P, tested_pairs$level), collapse = ", ")),
  default = TRUE, class = "c", tested = "not simulated",
  evidence = sprintf(paste0("every tolerance-interval unit ran at these pairs (validation studies 1 and 2, ",
                            "%d units); class c, one message per session (reintervals_validation_message)"),
                     nrow(ti_units)),
  stringsAsFactors = FALSE))

## ---- limitation rows of every class-b value and of the failing defaults --------
lim <- list()
warn <- list()
addl <- function(id, us) {
  r <- limit_rows(id, us); if (!is.null(r)) lim[[id]] <<- r
  w <- limit_rows(id, us, merge_studies = TRUE); if (!is.null(w)) warn[[id]] <<- w
}
for (v in c("satterthwaite", "kenward-roger", "containment"))
  addl(paste0("ci_df:", v), units_of("ci_df", v))
addl("pi_df:francq-satterthwaite", units_of("pi_df", "francq-satterthwaite"))
for (v in c("broad-inference", "hts", "package"))
  addl(paste0("ngm_method:", v), units_of("ngm_method", v))
for (v in c("reml", "broad-inference", "gpq"))
  addl(paste0("slope_ngm_method:", v), units_of("slope_ngm_method", v))
for (v in c("reml", "fv-anova", "hybrid"))
  addl(paste0("slope_pi_method:", v), units_of("slope_pi_method", v))
addl("ti_forced:anova-mls", units_of("method (ti_lmm)", "forced anova-mls"))
addl("ti_forced:ems-mls", units_of("method (ti_lmm)", "forced ems-mls"))
## random-intercept GPQ: observation target (approx two-sided) and the
## group-mean target (both constructions, every side)
gri_a <- units[units$study == "13b" & units$H == "TI-gpq-ri:gpq-approx", ]
gri_c <- units[units$study == "13b" & units$H == "TI-gpq-ri:gpq-content", ]
addl("gpq_ri:observation:approx", gri_a[gri_a$target == "observation", ])
addl("gpq_ri:observation:content", gri_c[gri_c$target == "observation", ])
addl("gpq_ri:group_mean:approx", gri_a[gri_a$target == "group_mean", ])
addl("gpq_ri:group_mean:content", gri_c[gri_c$target == "group_mean", ])
## random-slope GPQ one-sided (step 13, the default route)
grs <- units[units$study == "13" & units$H == "TI-gpq" & units$side != "two.sided", ]
addl("gpq_rs:one_sided", grs)
## the auto MLS tolerance interval (two-sided; the extrapolation warning)
addl("ti_auto:anova-mls", units[units$study == "13b" & units$H == "TI-auto:anova-mls", ])
addl("ti_auto:ems-mls", units[units$study == "13b" & units$H == "TI-auto:ems-mls", ])
limits <- do.call(rbind, lim); rownames(limits) <- NULL
warn_rows <- do.call(rbind, warn); rownames(warn_rows) <- NULL

## The limitation rows of the defaults at the 13c levels (13c PREREG D4): the
## regions come from the failing strata of that level alone, quoted against
## its nominal. One row per (default, level, side, block), with the level.
lw <- list()
for (i in seq_len(nrow(def6))) for (lv in setdiff(all_lv, 0.95)) {
  r <- limit_rows(paste0(def6$option[i], ":", def6$value[i]),
                  units_at(def6$option[i], def6$value[i], lv), merge_studies = TRUE)
  if (!is.null(r)) lw[[length(lw) + 1L]] <- cbind(level = lv, r)
}
level_warn <- do.call(rbind, lw); rownames(level_warn) <- NULL
## a side is class b at a level iff the default is class b there
lb <- level_classes[level_classes$class == "b" & level_classes$level != 0.95, ]
stopifnot(setequal(paste(lb$option, lb$value, lb$level, lb$side, sep = "|"),
                   unique(paste(sub(":.*", "", level_warn$id), sub("^[^:]*:", "", level_warn$id),
                                level_warn$level, level_warn$side, sep = "|"))))
## the observable predicates, re-derived from the failing strata of each level:
##   ngm_method "package": every failing cell is a fixed-slope model (G4) with
##     at most the largest failing lot count of its side and level (the warning
##     fires on fixed-slope models with at most that many lots);
##   slope_ci_df "k-minus-1", slope_pi_method "reml": every failing stratum is a
##     random-slope design (G5, G5-W3), where the arm applies, so the warning
##     fires on every random-slope fit. The 0.95 singular-fit predicate of
##     "reml" is not carried over (D4): at each 13c level the failing cells
##     include non-singular fits below nominal (numbers$slope_pi_levels).
for (k in seq_len(nrow(lb))) {
  us <- units_at(lb$option[k], lb$value[k], lb$level[k])
  us <- us[us$side == lb$side[k] & !us$PASS, ]
  x <- do.call(rbind, lapply(us$key, function(uk) failing_cells(uk, failing_strata(uk)$stratum)))
  w <- level_warn[level_warn$id == paste0(lb$option[k], ":", lb$value[k]) &
                    level_warn$level == lb$level[k] & level_warn$side == lb$side[k], ]
  if (lb$option[k] == "ngm_method") {
    mx <- max(as.numeric(unlist(strsplit(w$sizes, ","))))
    stopifnot(nrow(x) > 0, all(x$block_s == "G4" & x$n_lots <= mx))
  } else {
    stopifnot(lb$option[k] %in% c("slope_ci_df", "slope_pi_method"),
              all(w$block %in% c("G5", "G5-W3")))
  }
}
cat(sprintf("level limitation rows: %d (defaults x levels x sides with a failing unit: %d)\n",
            nrow(level_warn), nrow(lb)))

## ---- specific numbers ------------------------------------------------------------
num <- list()
## (3a) random-slope PI "reml" on singular fits: cov_singular over the failing
## cells of step 13 (PI-slope default), per side
ps <- cfin[cfin$study == "13" & cfin$H == "PI-slope" & cfin$confirmed_below2 %in% TRUE &
             is.finite(cfin$cov_singular), ]
num$slope_pi_singular <- do.call(rbind, lapply(split(ps, ps$side), function(x)
  data.frame(side = x$side[1], study = "13", n_cells = nrow(x),
             lo = min(x$cov_singular), hi = max(x$cov_singular),
             cov_lo = min(x$coverage), cov_hi = max(x$coverage),
             singular_rate_lo = min(x$singular_rate), singular_rate_hi = max(x$singular_rate),
             below_nominal = sum(x$cov_singular < x$nominal), stringsAsFactors = FALSE)))
u_reml <- units[units$study == "13b" & units$H == "PI-slope:reml", ]
num$slope_pi_reml_13b <- u_reml[, c("side", "worst", "PASS")]
## the random-slope PI "reml" at the 13c levels: its failing cells, and how
## many of them are below nominal on singular / non-singular fits
pl <- cfin[cfin$study == "13c" & cfin$H %in% c("PI-slope", "PI-slope:reml") &
             cfin$confirmed_below2 %in% TRUE, ]
num$slope_pi_levels <- do.call(rbind, lapply(split(pl, paste(pl$level, pl$side)), function(x)
  data.frame(level = x$level[1], side = x$side[1], n_cells = nrow(x),
             singular_below = sum(x$cov_singular < x$nominal, na.rm = TRUE),
             nonsingular_below = sum(x$cov_nonsingular < x$nominal, na.rm = TRUE),
             stringsAsFactors = FALSE)))
rownames(num$slope_pi_levels) <- NULL
stopifnot(all(tapply(num$slope_pi_levels$nonsingular_below, num$slope_pi_levels$level, sum) > 0L))
## (3b) the auto MLS TI (13b) on its failing G4 cells, per level; and the
## random-intercept GPQ "content" (observation) units
ta <- cfin[cfin$study == "13b" & cfin$H %in% c("TI-auto:anova-mls", "TI-auto:ems-mls") &
             cfin$side == "two.sided" & cfin$block_s == "G4" & cfin$confirmed_below2 %in% TRUE, ]
num$ti_auto_g4 <- do.call(rbind, lapply(split(ta, ta$level), function(x)
  data.frame(level = x$level[1], n_cells = nrow(x), lo = min(x$coverage), hi = max(x$coverage),
             n_extrap = sum(x$extrap), n_within = sum(!x$extrap),
             P = paste(sort(unique(x$P)), collapse = ","), stringsAsFactors = FALSE)))
## its lowest coverage beyond the observed range, per level: the failing cells
## evaluated beyond it only (the note on tolerance intervals beyond the range)
tx <- ta[ta$extrap, ]
num$ti_auto_extrap <- do.call(rbind, lapply(split(tx, tx$level), function(x)
  data.frame(level = x$level[1], n_cells = nrow(x), lo = min(x$coverage),
             stringsAsFactors = FALSE)))
rownames(num$ti_auto_extrap) <- NULL
stopifnot(setequal(num$ti_auto_extrap$level, num$ti_auto_g4$level))
gc_all <- units[units$study == "13b" & grepl("^TI-gpq-ri.*gpq-content$", units$H) &
                  units$target == "observation", ]
## per confidence group (below 0.95 / 0.95 and above), each against its own
## nominal: a worst coverage is never quoted across confidence levels
gc_blocks <- paste(sort(unique(strata$block[strata$key %in% gc_all$key])), collapse = ", ")
num$gpq_content_obs <- do.call(rbind, lapply(split(gc_all, lvl_group(gc_all$level)), function(x)
  data.frame(level_group = lvl_group(x$level[1]),
             levels = paste(fmt_num(sort(unique(x$level))), collapse = ", "),
             n_units = nrow(x), n_pass = sum(x$PASS), worst_lo = min(x$worst),
             blocks = gc_blocks, stringsAsFactors = FALSE)))
rownames(num$gpq_content_obs) <- NULL
## (3e) forced ems-mls on staggered / single-observation fixed-slope designs
fe <- cfin[cfin$study == "13b" & cfin$H == "TI-forced:ems-mls" & cfin$block_s == "G4" &
             cfin$schedule %in% c("staggered", "single_obs"), ]
num$forced_ems_stag <- do.call(rbind, lapply(split(fe, lvl_group(fe$level)), function(x)
  data.frame(level_group = lvl_group(x$level[1]),
             levels = paste(fmt_num(sort(unique(x$level))), collapse = ", "),
             n_cells = nrow(x), lo = min(x$coverage),
             n_confirmed = sum(x$confirmed_below2 %in% TRUE), stringsAsFactors = FALSE)))
rownames(num$forced_ems_stag) <- NULL
## (3g) failing regions of the defaults that no observable sign reaches: the
## failing cells (confirmed below nominal - 2 MCSE, in the failing strata of a
## failing unit) outside the observable predicate of the default's note. The
## package reports every row of such a route as class b in the design block,
## side, target and confidence group of these cells (.note_unflagged(),
## R/validation-policy.R), so no failing cell of a default is class a; the
## check after the table stops the script if a route or block appears that
## the package does not handle.
##   auto MLS TI (two-sided; the warning fires at an evaluation point beyond the
##     observed range of a numeric covariate): the failing cells with t0
##     within the observed range or without a numeric covariate (G6-nested);
##   random-slope GPQ TI (method = "auto"; the flags are one-sided only): the
##     failing cells of its failing two-sided units.
## The other defaults with failing strata are reached by their warnings; the
## checks below stop the script if that changes: slope_pi_method = "reml" (the
## warning fires on every random-slope fit; its failing cells are random-slope
## cells, G5 and G5-W3), ngm_method = "package" (a fixed-slope model with at
## most the largest failing lot count of the side) and the one-sided
## random-slope GPQ (flags by side, target and confidence
## group). Every other default (ci_df "capped-kr",
## slope_ci_df "k-minus-1", pi_df "capped", slope_ngm_method "fv-anova", and
## the random-slope GPQ in step 13b) has no failing unit.
fail_cells_of <- function(us) {
  do.call(rbind, lapply(us$key[!us$PASS], function(uk) failing_cells(uk, failing_strata(uk)$stratum)))
}
uf <- list()
add_unflagged <- function(route, scope, study, us, pick, cov_col) {
  us <- us[!us$PASS, , drop = FALSE]
  for (g in split(us, paste(us$side, lvl_group(us$level)))) {
    cells <- fail_cells_of(g)
    if (is.null(cells) || !nrow(cells)) next
    cells <- cells[pick(cells), , drop = FALSE]
    if (!nrow(cells)) next
    cells$cov_u <- cells[[cov_col]]
    fs <- stats::aggregate(cov_u ~ stratum, cells, min)
    names(fs)[2] <- "worst"
    fs$block <- sub("[|].*", "", fs$stratum)
    rp <- region_phrase(fs, cells)
    ob <- observable_rows(fs, cells)
    stopifnot(nrow(rp) == 1L, nrow(ob) == 1L)
    uf[[length(uf) + 1L]] <<- data.frame(
      route = route, scope = scope, study = study, target = g$target[1], side = g$side[1],
      P = if (all(is.na(cells$P))) NA_character_ else
        paste(fmt_num(sort(unique(cells$P))), collapse = ", "),
      level_group = lvl_group(g$level[1]),
      levels = paste(fmt_num(sort(unique(cells$level))), collapse = ", "),
      n_cells = nrow(cells), n_failing_cells = nrow(fail_cells_of(g)),
      rp[, c("block", "region", "lo", "hi")], where = ob$where, stringsAsFactors = FALSE)
  }
}
for (st in c("13", "13b")) for (eng in c("anova-mls", "ems-mls")) {
  us <- if (st == "13") units[units$study == st & units$H == paste0("TI-", eng) &
                                units$arm == "default", ]
        else units[units$study == st & units$H == paste0("TI-auto:", eng), ]
  stopifnot(all(us$side[!us$PASS] == "two.sided"))     # one-sided auto MLS units pass
  add_unflagged(paste0("ti_auto:", eng), "t0 within the observed range or no numeric covariate",
                st, us, function(x) !x$extrap, "coverage")
}
rp95 <- list()
for (st in c("13", "13b")) {
  us <- if (st == "13") units[units$study == st & units$H == "PI-slope" & units$arm == "default", ]
        else units[units$study == st & units$H == "PI-slope:reml", ]
  ## the warning's predicate (every random-slope fit) applied to the failing
  ## cells: the cells it misses, none while every failing cell is random-slope
  add_unflagged("slope_pi_method:reml", "fits without a random slope", st, us,
                function(x) !x$block_s %in% c("G5", "G5-W3"), "coverage")
  x <- fail_cells_of(us)
  stopifnot(nrow(x) > 0, all(x$block_s %in% c("G5", "G5-W3")))
  ## the reason the predicate is not the singular fits: non-singular fits
  ## below nominal among the failing cells (summed over the failing units)
  rp95[[st]] <- data.frame(study = st, n_cells = nrow(x),
                           nonsingular_below = sum(is.finite(x$cov_nonsingular) &
                                                     x$cov_nonsingular < x$nominal))
}
num$slope_pi_reml_95 <- do.call(rbind, rp95); rownames(num$slope_pi_reml_95) <- NULL
stopifnot(all(num$slope_pi_reml_95$nonsingular_below > 0L))
stopifnot(!any(vapply(uf, function(r) r$route[1] == "slope_pi_method:reml", TRUE)))
## the defaults whose warnings reach every failing cell
ngm_u <- units[units$study == "13" & units$H == "H4" & units$arm == "package", ]
for (k in which(!ngm_u$PASS)) {
  x <- failing_cells(ngm_u$key[k], failing_strata(ngm_u$key[k])$stratum)
  w <- warn[["ngm_method:package"]]
  mx <- max(as.numeric(unlist(strsplit(w$sizes[w$side == ngm_u$side[k]], ","))))
  stopifnot(nrow(x) > 0, all(x$block_s == "G4" & x$n_lots <= mx))
}
grs_all <- units[units$study == "13" & units$H == "TI-gpq" & units$arm == "default", ]
add_unflagged("gpq_rs:two_sided", "two-sided rows (no flag)", "13",
              grs_all[grs_all$side == "two.sided", ], function(x) rep(TRUE, nrow(x)), "coverage")
grs_u <- grs_all[!grs_all$PASS & grs_all$side != "two.sided", ]
stopifnot(all(vapply(seq_len(nrow(grs_u)), function(k) any(
            warn_rows$id == "gpq_rs:one_sided" & warn_rows$side == grs_u$side[k] &
              warn_rows$target == grs_u$target[k] &
              warn_rows$level_group == lvl_group(grs_u$level[k])), TRUE)))
stopifnot(!nrow(units[units$study == "13b" & units$H == "TI-gpq-rs:gpq-approx" & !units$PASS, ]))
num$unflagged <- do.call(rbind, uf); rownames(num$unflagged) <- NULL
## the routes and blocks .note_unflagged() handles: the MLS auto routes (by the
## fit's design blocks among the covered designs) and the random-slope GPQ
## two-sided route (design block G5)
stopifnot(all(num$unflagged$route %in% c("ti_auto:anova-mls", "ti_auto:ems-mls", "gpq_rs:two_sided")),
          all(num$unflagged$block[num$unflagged$route == "gpq_rs:two_sided"] == "G5"),
          all(num$unflagged$block %in% unlist(strsplit(covered$blocks, ", "))))
for (h in list(c("13b", "H1:capped-kr"), c("13", "H2"), c("13b", "H6:capped"), c("13", "H3")))
  stopifnot(all(units$PASS[units$study == h[1] & units$H == h[2] &
                             units$arm %in% c("capped-kr", "k-minus-1", "capped", "fv-anova")]))
## (3f) the random-intercept NGM default: failing strata of the two-sided unit
## (step 13 H4 package), lot counts
## (selection) step 13: k-minus-1 selected strata per side (H2)
h2 <- sel13[sel13$H == "H2", ]
num$h2_selection <- aggregate(selected ~ side, h2, function(s)
  sprintf("%d of %d", sum(s == "k-minus-1"), length(s)))
h3 <- sel13[sel13$H == "H3", ]
num$h3_selection <- aggregate(selected ~ side, h3, function(s)
  sprintf("%d of %d", sum(s == "fv-anova"), length(s)))
## (widths) 13b rule 5.7 and step 13 (main family, median over decision cells of
## the per-cell median-width ratio to the 0.2.0 default)
num$widths13b <- w13b[w13b$verb %in% c("CI", "PI") & w13b$arm %in% c("capped-kr", "capped"),
                      intersect(c("verb", "arm", "unit", "target", "side", "reference",
                                  "cells", "n_cells", "median", "median_ratio", "min",
                                  "min_ratio", "max", "max_ratio"), names(w13b))]
wr13 <- function(H, arm, ref) {
  m <- c13[c13$family == "main" & c13$H == H, ]
  a <- m[m$arm == arm, ]; r <- m[m$arm == ref, ]
  k <- function(d) paste(d$cell_id, d$t0, d$side)
  a$ref <- r$median_width[match(k(a), k(r))]
  a$ratio <- a$median_width / a$ref
  do.call(rbind, lapply(split(a, a$side), function(x) data.frame(
    H = H, arm = arm, reference = ref, side = x$side[1], cells = sum(is.finite(x$ratio)),
    median = stats::median(x$ratio, na.rm = TRUE), min = min(x$ratio, na.rm = TRUE),
    max = max(x$ratio, na.rm = TRUE), stringsAsFactors = FALSE)))
}
num$widths13 <- rbind(wr13("H2", "k-minus-1", "hessian-satterthwaite"),
                      wr13("H3", "fv-anova", "reml"))
## the rule outcomes (13b section 5)
num$rules13b <- data.frame(
  rule = c("5.1", "5.2", "5.3", "5.4", "5.5"),
  file = c("rule_5_1_pi_default.csv", "rule_5_2_ci_default.csv",
           "rule_5_3_slope_pi_failing_strata.csv", "rule_5_4_reroute.csv",
           "rule_5_5_warning_summary.csv"), stringsAsFactors = FALSE)
r51 <- read_study(root, inputs[["rule51"]]); r52 <- read_study(root, inputs[["rule52"]])
## Cap-binding rates under the tie rule of 1.0.0: |df_arm - df_C| <=
## 1e-8 * max(1, df_C) is a tie and does not bind. The rule files count every
## df_C < df_arm, ties included (the package under test had no tie rule); the
## rates are recounted from the per-replicate rows of the main family, on the
## rows the rule files pool (applied, not refused; two-sided; the pooled
## weights n_scored are these row counts). cap_binds_rate becomes the
## tie-rule rate; the study file's value is kept as cap_binds_rate_with_ties.
cap_tie <- local({
  cap <- list()
  for (f in list.files(file.path(root, inputs[["main13b"]]), pattern = "\\.rds$", full.names = TRUE)) {
    x <- readRDS(f)
    x <- x[x$family == "main" & x$arm_applied %in% TRUE & !x$refusal & x$side == "two.sided" &
             ((x$arm_opt == "ci_df" & x$arm == "capped-kr") | (x$arm_opt == "pi_df" & x$arm == "capped")),
           c("arm", "df_F", "df_C", "df_KR", "ci_cap_binds", "pi_cap_binds")]
    cap[[length(cap) + 1L]] <- x
  }
  cap <- do.call(rbind, cap)
  tie <- function(a, c) abs(a - c) <= 1e-8 * pmax(1, abs(c))
  one <- function(d, df_arm, flag) {
    binds <- d$df_C < df_arm & !(tie(df_arm, d$df_C) %in% TRUE)
    stopifnot(identical(d[[flag]] %in% TRUE, (d$df_C < df_arm) %in% TRUE))   # the study flag is df_C < df_arm
    data.frame(n_rows = nrow(d), cap_binds_rate_with_ties = mean(d[[flag]] %in% TRUE),
               cap_binds_rate = mean(binds %in% TRUE),
               cap_tie_rows = sum((tie(df_arm, d$df_C) & d$df_C < df_arm) %in% TRUE))
  }
  ci <- cap[cap$arm == "capped-kr", ]; pi <- cap[cap$arm == "capped", ]
  list(ci = one(ci, ci$df_KR, "ci_cap_binds"), pi = one(pi, pi$df_F, "pi_cap_binds"))
})
stopifnot(abs(cap_tie$ci$cap_binds_rate_with_ties - r52$cap_binds_rate[r52$arm == "capped-kr"]) < 1e-12,
          abs(cap_tie$pi$cap_binds_rate_with_ties - r51$cap_binds_rate[r51$arm == "capped"]) < 1e-12)
for (k in c("cap_binds_rate_with_ties", "cap_tie_rows")) { r52[[k]] <- NA; r51[[k]] <- NA }
i52 <- r52$arm == "capped-kr"; i51 <- r51$arm == "capped"
r52$cap_binds_rate_with_ties[i52] <- r52$cap_binds_rate[i52]; r52$cap_binds_rate[i52] <- cap_tie$ci$cap_binds_rate
r52$cap_tie_rows[i52] <- cap_tie$ci$cap_tie_rows
r51$cap_binds_rate_with_ties[i51] <- r51$cap_binds_rate[i51]; r51$cap_binds_rate[i51] <- cap_tie$pi$cap_binds_rate
r51$cap_tie_rows[i51] <- cap_tie$pi$cap_tie_rows
num$rule51 <- r51; num$rule52 <- r52; num$rule54 <- r54
num$rule55 <- read_study(root, inputs[["rule55"]])
## the step-13 headline (units and strata)
num$study13 <- data.frame(units = nrow(u13), pass = sum(u13$PASS), strata = nrow(s13))
num$study13b <- data.frame(units = nrow(u13b), pass = sum(u13b$PASS), strata = nrow(s13b))
## the same counts, split into the units of the package defaults (the default
## option values of `cls`; method = "auto" for the tolerance intervals) and the
## others; each unit counts once. Step 13c recomputed the defaults only.
num$study_split <- local({
  d <- unique(umap[, c("option", "value")])
  is_def <- mapply(function(o, v) any(cls$default[cls$option == o & cls$value == v]),
                   d$option, d$value)
  def <- unique(unlist(Map(function(o, v) units_of(o, v)$key, d$option[is_def], d$value[is_def])))
  arms13c <- unique(paste(sub(":.*$", "", units13c$H), units13c$arm))
  stopifnot(all(def %in% units$key), !anyDuplicated(units$key),
            setequal(arms13c, c("H1 capped-kr", "H2 k-minus-1", "H3 fv-anova", "H4 package",
                                "H6 capped", "PI-slope default", "PI-slope reml")))
  one <- function(study, pass, is_default) data.frame(study = study,
    default_units = sum(is_default), default_pass = sum(pass & is_default),
    other_units = sum(!is_default), other_pass = sum(pass & !is_default))
  out <- rbind(
    do.call(rbind, lapply(c("13", "13b"), function(s) {
      u <- units[units$study == s, ]; one(s, u$PASS, u$key %in% def)
    })),
    one("13c", units13c$PASS, rep(TRUE, nrow(units13c))))
  stopifnot(out$default_units + out$other_units == c(nrow(u13), nrow(u13b), nrow(units13c)),
            out$default_pass + out$other_pass == c(sum(u13$PASS), sum(u13b$PASS), sum(units13c$PASS)))
  out
})

## design facts and commits, read from the study files
rd <- function(f) readLines(file.path(root, f), warn = FALSE)
rep13 <- rd(inputs[["report13"]])
grab <- function(lines, pat) sub(pat, "\\1", grep(pat, lines, value = TRUE)[1])
pkg13 <- substr(grab(rep13, "^- package_commit: ([0-9a-f]+).*$"), 1, 7)
harn13 <- substr(grab(rep13, "^- harness_commit: ([0-9a-f]+).*$"), 1, 7)
pre13b <- rd(inputs[["prereg13b"]])
pkg13b <- grab(pre13b, "^.*Package under test:\\*\\* reintervals `dev` at \\*\\*([0-9a-f]{7})\\*\\*.*$")
num_of <- function(x) as.numeric(gsub(",", "", x))
R13b <- num_of(grab(pre13b, "^- \\*\\*Base R = ([0-9,]+)\\*\\* per cell.*$"))
Rr13b <- num_of(grab(pre13b, "^.*reruns at \\*\\*R = ([0-9,]+)\\*\\*.*$"))
M13b <- num_of(grab(pre13b, "^.*\\*\\*M = ([0-9,]+)\\*\\* GPQ draws.*$"))
pre13 <- rd(inputs[["prereg13"]])
R13 <- num_of(grab(pre13, "^- Base R ≥ ([0-9,]+) per cell.*$"))
margin <- num_of(grab(pre13, "^- The ([0-9.]+) threshold is fixed here.*$"))
sha13 <- substr(readLines(file.path(root, "step13/PREREG.md.sha256"), warn = FALSE)[1], 1, 8)
sha13b <- substr(readLines(file.path(root, "step13b/PREREG.md.sha256"), warn = FALSE)[1], 1, 8)
## the frozen 13c pre-registration: its recorded SHA-256 must be the file's
sha13c_full <- sub(" .*", "", readLines(file.path(root, "step13c/PREREG.md.sha256"), warn = FALSE)[1])
stopifnot(identical(sha13c_full, sub(" .*", "", system2("shasum", c("-a", "256",
  shQuote(file.path(root, "step13c/PREREG.md"))), stdout = TRUE)[1])))
sha13c <- substr(sha13c_full, 1, 8)
git_last <- function(f) system2("git", c("-C", shQuote(root), "log", "-1", "--format=%h", "--",
                                         shQuote(f)), stdout = TRUE)
grid_n <- table(grid13$block)
## the numbers of groups or lots simulated, per kind of model (the validation
## summary lists them: a class speaks for the simulated designs)
or_num <- function(x) {
  x <- sort(unique(x)); k <- length(x)
  if (k < 2L) as.character(x) else paste(paste(x[-k], collapse = ", "), "or", x[k])
}
g_ <- function(b, sub = NULL) {
  x <- grid13[grid13$block == b, ]
  if (is.null(sub)) x else x[x$sub %in% sub, ]
}
ab_ <- function(x) or_list(unique(paste(x$size, "x", x$size_b)[order(x$size, x$size_b)]))
sizes <- rbind(
  data.frame(block = "G1", model = "one grouping factor, no covariate",
             sizes = paste(or_num(g_("G1")$size), "groups"), n = nrow(g_("G1"))),
  data.frame(block = "G2", model = "two nested grouping factors, no covariate",
             sizes = sprintf("%s top-level groups with %s subgroups each", or_num(g_("G2")$size),
                             or_num(g_("G2")$b_per_a)), n = nrow(g_("G2"))),
  data.frame(block = "G3", model = "two crossed grouping factors with their interaction, no covariate",
             sizes = paste(ab_(g_("G3")), "levels"), n = nrow(g_("G3"))),
  data.frame(block = "G4", model = "random intercept with a fixed time slope",
             sizes = sprintf("%s lots; %s lots when some have a single observation",
                             or_num(g_("G4")$n_lots[g_("G4")$schedule != "single_obs"]),
                             or_num(g_("G4")$n_lots[g_("G4")$schedule == "single_obs"])),
             n = nrow(g_("G4"))),
  data.frame(block = "G5", model = "random intercept and random slope",
             sizes = paste(or_num(g_("G5")$size), "lots"), n = nrow(g_("G5"))),
  data.frame(block = "G5-W3", model = "random intercept and random slope, a second set of designs",
             sizes = paste(or_num(g_("G5-W3")$size), "lots"), n = nrow(g_("G5-W3"))),
  data.frame(block = "G6", model = c("one grouping factor and a covariate that varies between groups",
                                     "one grouping factor and a covariate that varies within groups",
                                     "two nested grouping factors and a covariate that varies within groups",
                                     "two crossed grouping factors with their interaction and a covariate that varies within groups"),
             sizes = c(paste(or_num(g_("G6", "between")$size), "groups"),
                       paste(or_num(g_("G6", "within")$size), "groups"),
                       sprintf("%s top-level groups with %s subgroups each",
                               or_num(g_("G6", "nested")$size), or_num(g_("G6", "nested")$b_per_a)),
                       paste(ab_(g_("G6", "crossed")), "levels")),
             n = vapply(c("between", "within", "nested", "crossed"),
                        function(s) nrow(g_("G6", s)), 1L)))
rownames(sizes) <- NULL
stopifnot(sum(sizes$n) == nrow(grid13), !anyNA(sizes$sizes), !grepl("NA", sizes$sizes))
design <- list(
  sizes = sizes,
  cells = stats::setNames(as.integer(grid_n), names(grid_n)),
  n_cells = nrow(grid13), R = R13, R_rerun = Rr13b, R13b = R13b, M = M13b, margin = margin)

meta <- list(
  generated_by = "data-raw/validation/make_evidence.R",
  study_repository = "reintervals-simstudy",
  study_head = system2("git", c("-C", shQuote(root), "rev-parse", "--short", "HEAD"),
                       stdout = TRUE),
  step13 = list(prereg_sha256_prefix = sha13, prereg = git_last(inputs[["prereg13"]]),
                harness = harn13, results = git_last(inputs[["units13"]]), package = pkg13),
  step13b = list(prereg_sha256_prefix = sha13b, prereg_frozen = git_last(inputs[["prereg13b"]]),
                 rules = git_last(inputs[["rules13b"]]), package = pkg13b),
  step13c = list(prereg_sha256_prefix = sha13c, prereg_frozen = git_last(inputs[["prereg13c"]]),
                 results = git_last(file.path(D13c, "decision")), levels = setdiff(all_lv, 0.95),
                 units = nrow(units13c), pass = sum(units13c$PASS)),
  design = design,
  sources = sources)
## the commits named in the task statement, checked against the files
stopifnot(identical(meta$step13$results, "c7eb56f"), identical(meta$step13$package, "33526f9"),
          identical(meta$step13b$prereg_frozen, "dd4afb4"), identical(meta$step13b$rules, "128d615"),
          identical(meta$step13b$package, "b897da2"),
          identical(meta$step13c$prereg_sha256_prefix, "87d4682e"),
          identical(meta$step13c$results, "b1e7ffe"),
          all(grepl("@ b1e7ffe$", sources$stamp[sources$input %in% c("classes13c", names(in13c))])))

regions <- do.call(rbind, obs_rows); rownames(regions) <- NULL
rkey <- function(d) unique(paste(d$id, d$target, d$side, d$level_group, d$levels, sep = "|"))
stopifnot(setequal(rkey(regions), c(rkey(warn_rows), rkey(level_warn))),
          !anyDuplicated(regions[, c("id", "target", "side", "level_group", "levels", "design")]))

ev <- list(meta = meta, classes = cls, limits = limits, warn = warn_rows, regions = regions,
           numbers = num,
           covered_designs = covered, tested_levels = tested_levels,
           tested_pairs = tested_pairs,
           level_classes = level_classes, level_warn = level_warn)

## ---- outputs -------------------------------------------------------------------------
out_dir <- file.path("data-raw", "validation", "out")
dir.create(out_dir, showWarnings = FALSE)
write.csv(cls, file.path(out_dir, "classes.csv"), row.names = FALSE)
write.csv(limits, file.path(out_dir, "limits.csv"), row.names = FALSE)
write.csv(warn_rows, file.path(out_dir, "warn_rows.csv"), row.names = FALSE)
write.csv(regions, file.path(out_dir, "regions.csv"), row.names = FALSE)
write.csv(sources, file.path(out_dir, "sources.csv"), row.names = FALSE)
write.csv(covered, file.path(out_dir, "covered_designs.csv"), row.names = FALSE)
write.csv(level_classes, file.path(out_dir, "level_classes.csv"), row.names = FALSE)
write.csv(level_warn, file.path(out_dir, "level_warn_rows.csv"), row.names = FALSE)

con <- file(file.path("R", "validation-evidence.R"), "w")
writeLines(c(
  "# Generated by data-raw/validation/make_evidence.R from the step-13, step-13b and",
  "# step-13c decision files of the study repository reintervals-simstudy (meta$sources lists",
  "# each file with its commit). Do not edit by hand: rerun the script.",
  "# nocov start",
  ".validation_evidence <-"), con)
dput(ev, con, control = c("keepNA", "keepInteger", "niceNames", "showAttributes"))
writeLines("# nocov end", con)
close(con)
cat("classes:\n"); print(cls[, c("option", "value", "class", "evidence")], row.names = FALSE)
cat("\nlimitation ids:", paste(unique(limits$id), collapse = ", "), "\n")

## ---- the numbers quoted in NEWS.md (1.0.0 section) ----------------------------------
w <- num$widths13b
wr <- function(d, arm, side) {
  x <- d[d$arm == arm & d$side == side, ]
  med <- if ("median_ratio" %in% names(x)) x$median_ratio else x$median
  lo <- if ("min_ratio" %in% names(x)) x$min_ratio else x$min
  hi <- if ("max_ratio" %in% names(x)) x$max_ratio else x$max
  sprintf("median %.3f, range %.3f-%.3f, %s", med, lo, hi, side)
}
r51 <- num$rule51[num$rule51$arm == "capped", ]; r52 <- num$rule52[num$rule52$arm == "capped-kr", ]
news <- c(
  sprintf("ci_df capped-kr vs kenward-roger (13b rule 5.7): %s; %s", wr(w, "capped-kr", "two.sided"),
          wr(w, "capped-kr", "lower")),
  sprintf("ci_df capped-kr cap-binding rate (13b rule 5.2; a tie |df_KR - df_C| <= 1e-8 max(1, df_C) does not bind): %.3f (rule file, ties counted as binding: %.3f; %d tie rows of %d)",
          r52$cap_binds_rate, r52$cap_binds_rate_with_ties, r52$cap_tie_rows, cap_tie$ci$n_rows),
  sprintf("pi_df capped vs francq-satterthwaite (13b rule 5.7): %s; %s", wr(w, "capped", "two.sided"),
          wr(w, "capped", "lower")),
  sprintf("pi_df capped cap-binding rate (13b rule 5.1; a tie |df_F - df_C| <= 1e-8 max(1, df_C) does not bind): %.3f (rule file, ties counted as binding: %.3f; %d tie rows of %d)",
          r51$cap_binds_rate, r51$cap_binds_rate_with_ties, r51$cap_tie_rows, cap_tie$pi$n_rows),
  sprintf("slope_ci_df k-minus-1 vs hessian-satterthwaite (step 13): %s",
          wr(num$widths13, "k-minus-1", "two.sided")),
  sprintf("slope_ngm_method fv-anova vs reml (step 13): %s", wr(num$widths13, "fv-anova", "two.sided")),
  sprintf("k-minus-1 selected (step 13 H2): %s",
          paste(paste(num$h2_selection$side, num$h2_selection$selected), collapse = "; ")),
  sprintf("KR failure (13b capped-kr rows): see out/kr_failure_rate.csv"))
writeLines(news, file.path(out_dir, "news_numbers.md"))
cat(news, sep = "\n")
