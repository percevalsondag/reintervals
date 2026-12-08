# Rate at which the Kenward-Roger computation (pbkrtest::vcovAdj / Lb_ddf)
# failed on the ci_df = "capped-kr" arm in the step-13b study, from the
# per-replicate result files (main and rerun families).
#
# Input: reintervals-simstudy, step13b/harness/out/study/{main,rerun}/*.rds
# (per-replicate rows written by the step-13b harness, package f4a3fd2).
# Usage: Rscript data-raw/validation/kr_failure_rate.R [path to reintervals-simstudy]
# Output: data-raw/validation/out/kr_failure_rate.csv

source(file.path("data-raw", "validation", "sources.R"))
root <- simstudy_root(commandArgs(trailingOnly = TRUE))
fam_dirs <- file.path(root, "step13b", "harness", "out", "study", c("main", "rerun"))

rows <- list()
for (d in fam_dirs) {
  for (f in list.files(d, pattern = "\\.rds$", full.names = TRUE)) {
    x <- readRDS(f)
    x <- x[x$verb == "CI" & x$arm %in% c("capped-kr", "kenward-roger"), , drop = FALSE]
    if (!nrow(x)) next
    for (a in unique(x$arm)) {
      y <- x[x$arm == a, , drop = FALSE]
      err <- !is.na(y$error_class)
      rows[[length(rows) + 1L]] <- data.frame(
        family = basename(d), cell_id = y$cell_id[1], arm = a,
        n_rows = nrow(y),
        n_fit_failed = sum(y$fit_failed %in% TRUE),
        n_error = sum(err),
        n_error_numerical = sum(grepl("reintervals_error_numerical", y$error_class)),
        n_dfKR_nonfinite = sum(!err & !is.finite(y$df_KR)),
        error_classes = paste(unique(y$error_class[err]), collapse = "; "),
        stringsAsFactors = FALSE)
    }
  }
}
tab <- do.call(rbind, rows)
dir.create(file.path("data-raw", "validation", "out"), showWarnings = FALSE)
write.csv(tab, file.path("data-raw", "validation", "out", "kr_failure_rate.csv"),
          row.names = FALSE)
agg <- aggregate(cbind(n_rows, n_fit_failed, n_error, n_error_numerical,
                       n_dfKR_nonfinite) ~ arm + family, data = tab, FUN = sum)
print(agg)
cat("source:", source_stamp(root, "step13b/harness/out/study/main"), "\n")
