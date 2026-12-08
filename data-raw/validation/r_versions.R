# =============================================================================
# data-raw/validation/r_versions.R
#
# The lowest R version the package passes on, for DESCRIPTION's
# Depends: R (>= x.y). For each R version given (an Rscript path per version,
# installed side by side, e.g. with rig), it installs the package's Imports
# and Suggests into a private library for that version, runs R CMD INSTALL of a
# source tarball built without vignettes, then the test suite against the
# installed package, and writes data-raw/validation/out/r_versions.md: the
# versions tried, the dependency versions installed, the install and test
# results, and the line "Lowest passing R version: x.y" that make_claims.R
# compares with DESCRIPTION
# (gate rversions:). The default R only builds the tarball (R CMD build); it
# does not check or test.
#
# Two sources of dependencies (environment variable R_VERSIONS_DEPS):
#   source  (default) the current CRAN sources, compiled under that R;
#   binary  that R's frozen CRAN macOS binary repository
#           (bin/macosx/big-sur-arm64/contrib/<x.y>), i.e. the dependency
#           versions a user of that R installs.
# Every minimum version declared in DESCRIPTION's Imports and Suggests must be
# met by what is installed, or the version fails. Depends: R (>= x.y) means
# that the package's own code passes its full test suite on R x.y with the
# dependency versions available for that R (the binary rows); the source rows
# record separately what the current CRAN sources need.
#
# Run from the package root, versions in increasing order:
#   [R_VERSIONS_DEPS=binary] Rscript data-raw/validation/r_versions.R <work dir> <Rscript> [<Rscript> ...]
# The tests run with NOT_CRAN=true (the full suite, as devtools::test()).
# R_MAKEVARS_USER, if set, is passed to the source builds (e.g. the Fortran
# compiler's path). Rows of earlier runs are kept (one row per R version and
# dependency source); the Notes section is written by hand and kept.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: r_versions.R <work dir> <Rscript> [<Rscript> ...]")
if (!file.exists("DESCRIPTION")) stop("run from the package root")
work <- normalizePath(args[[1]], mustWork = FALSE)
dir.create(work, showWarnings = FALSE, recursive = TRUE)
rscripts <- args[-1]
mode <- Sys.getenv("R_VERSIONS_DEPS", "source")
if (!mode %in% c("source", "binary")) stop("R_VERSIONS_DEPS must be source or binary")
out <- "data-raw/validation/out/r_versions.md"
cran <- "https://cloud.r-project.org"

desc <- read.dcf("DESCRIPTION")
dep_spec <- function(field) {
  if (!field %in% colnames(desc)) return(character(0))
  x <- trimws(strsplit(gsub("\n", " ", desc[, field]), ",")[[1]])
  x[nzchar(x)]
}
specs <- c(dep_spec("Imports"), dep_spec("Suggests"))
base_pk <- c("R", "stats", "utils", "methods", "graphics", "grDevices", "tools", "grid", "splines", "parallel")
deps <- setdiff(unique(sub("[[:space:]]*\\(.*$", "", specs)), base_pk)
mins <- specs[grepl("\\(>=", specs)]
mins <- setNames(sub("^.*\\(>= *([^)]+)\\).*$", "\\1", mins), sub("[[:space:]]*\\(.*$", "", mins))
report <- unique(c("lme4", "pbkrtest", "doBy", "Deriv", "Matrix", "nloptr", "numDeriv", "lmerTest",
                   "testthat", "withr", "knitr", "rmarkdown", deps))
pkg <- desc[, "Package"]; ver <- desc[, "Version"]
label <- c(source = "current CRAN sources", binary = "frozen CRAN binaries")

## the tarball, built once by the default R without vignettes
old <- setwd(work)
bld <- system2(file.path(R.home("bin"), "R"),
               c("CMD", "build", "--no-build-vignettes", "--no-manual", shQuote(old)),
               stdout = TRUE, stderr = TRUE)
setwd(old)
tarball <- file.path(work, sprintf("%s_%s.tar.gz", pkg, ver))
if (!file.exists(tarball)) stop("R CMD build failed:\n", paste(bld, collapse = "\n"))

run_version <- function(rs) {
  rv <- system2(rs, c("-e", shQuote("cat(paste(R.version$major, R.version$minor, sep = '.'), R.version$arch)")),
                stdout = TRUE, stderr = TRUE)
  rv <- strsplit(trimws(tail(rv, 1)), " ")[[1]]
  full <- rv[1]; mm <- sub("^([0-9]+\\.[0-9]+).*$", "\\1", full)
  lib <- file.path(work, paste0("lib-", full, "-", mode)); dir.create(lib, showWarnings = FALSE)
  env <- c(paste0("R_LIBS=", lib), "R_LIBS_USER=NULL",
           if (mode == "source" && nzchar(Sys.getenv("R_MAKEVARS_USER")))
             paste0("R_MAKEVARS_USER=", Sys.getenv("R_MAKEVARS_USER")))
  log <- character(0); why <- character(0)
  ## 1. the dependencies
  inst <- sprintf(paste0(
    "options(repos = c(CRAN = '%s'), Ncpus = 4L);",
    "ty <- '%s'; ap <- available.packages(type = ty);",
    "cat('REPO', contrib.url(getOption('repos'), ty), nrow(ap), '\\n');",
    "p <- c(%s); if (nrow(ap)) install.packages(p, lib = '%s', type = ty);",
    "ip <- installed.packages(lib.loc = c('%s', .Library))[, 'Version'];",
    "r <- c(%s); cat('DEPS', paste(r, ifelse(r %%in%% names(ip), ip[r], 'NOT INSTALLED'), sep = ' ', collapse = '; '), '\\n')"),
    cran, mode, paste0("'", deps, "'", collapse = ", "), lib, lib, paste0("'", report, "'", collapse = ", "))
  il <- system2(rs, c("-e", shQuote(inst)), stdout = TRUE, stderr = TRUE, env = env)
  log <- c(log, "==== dependencies", il)
  repo <- strsplit(sub("^REPO ", "", grep("^REPO ", il, value = TRUE)), " ")[[1]]
  if (length(repo) == 2L && repo[2] == "0") why <- c(why, paste("no package repository at", repo[1]))
  dl <- sub("[[:space:]]+$", "", sub("^DEPS ", "", grep("^DEPS ", il, value = TRUE)))
  got <- if (length(dl)) { kv <- strsplit(strsplit(dl, "; ")[[1]], " ")
    setNames(vapply(kv, function(z) paste(z[-1], collapse = " "), ""), vapply(kv, `[`, "", 1)) } else character(0)
  miss <- deps[!deps %in% names(got) | got[deps] == "NOT INSTALLED"]
  if (length(miss)) why <- c(why, paste("not installed:", paste(miss, collapse = ", ")))
  for (m in names(mins)) if (m %in% names(got) && got[[m]] != "NOT INSTALLED" &&
                             package_version(got[[m]]) < package_version(mins[[m]]))
    why <- c(why, sprintf("%s %s is below the declared minimum %s", m, got[[m]], mins[[m]]))
  deps_ok <- !length(why)
  rbin <- file.path(dirname(rs), "R")
  ## 2. R CMD INSTALL of the tarball
  pl <- system2(rbin, c("CMD", "INSTALL", paste0("--library=", shQuote(lib)), shQuote(tarball)),
                stdout = TRUE, stderr = TRUE, env = env)
  log <- c(log, "==== R CMD INSTALL", pl)
  inst_ok <- any(grepl("^\\* DONE \\(", pl))
  ## 3. the test suite against the installed package
  tst <- "NOT RUN"; tests_ok <- FALSE
  if (inst_ok) {
    tl <- system2(rs, c("-e", shQuote(paste0(
      "r <- as.data.frame(testthat::test_dir('tests/testthat', package = '", pkg, "', ",
      "load_package = 'installed', reporter = testthat::SummaryReporter$new(max_reports = Inf), ",
      "stop_on_failure = FALSE));",
      "cat('\\nTOTALS blocks', nrow(r), 'failed', sum(r$failed), 'errors', sum(r$error), ",
      "'skipped', sum(r$skipped), 'warnings', sum(r$warning), 'passed', sum(r$passed), '\\n')"))),
      stdout = TRUE, stderr = TRUE, env = c(env, "NOT_CRAN=true"))   # the full suite, as devtools::test()
    log <- c(log, "==== tests", tl)
    tt <- grep("^TOTALS ", tl, value = TRUE)
    if (length(tt)) {
      tst <- sub("^TOTALS ", "", tail(tt, 1))
      n <- as.numeric(regmatches(tst, gregexpr("[0-9]+", tst))[[1]])
      tests_ok <- n[2] == 0 && n[3] == 0
    } else tst <- "the test run did not complete"
  }
  writeLines(log, file.path(work, paste0("log-", full, "-", mode, ".txt")))
  list(full = full, mm = mm, from = label[[mode]],
       deps = if (length(got)) paste(names(got), got, collapse = "; ") else "install failed",
       install = if (inst_ok) "OK" else "FAILED", tests = tst,
       pass = deps_ok && inst_ok && tests_ok, why = why)
}
res <- lapply(rscripts, run_version)

## the R requirement of the current CRAN sources: the highest R (>= x) among
## the Imports and their hard dependencies, recursively
src_floor <- local({
  a <- available.packages(repos = cran, type = "source")
  imp <- setdiff(sub("[[:space:]]*\\(.*$", "", dep_spec("Imports")), base_pk)
  d <- unique(c(imp, unlist(tools::package_dependencies(imp, db = a, recursive = TRUE,
                                                        which = c("Depends", "Imports", "LinkingTo")))))
  d <- intersect(d, rownames(a))
  rq <- regmatches(a[d, "Depends"], regexpr("R \\(>= ?[0-9.]+\\)", a[d, "Depends"]))
  names(rq) <- d[grepl("R \\(>= ?[0-9.]+\\)", a[d, "Depends"])]
  v <- gsub("[^0-9.]", "", rq)
  top <- names(v)[v == as.character(max(numeric_version(v)))]
  via <- function(t) {
    ## a path from an Import to t through hard dependencies
    for (i in imp) {
      path <- c(i); frontier <- list(c(i)); seen <- i
      while (length(frontier)) {
        cur <- frontier[[1]]; frontier <- frontier[-1]
        nx <- tools::package_dependencies(tail(cur, 1), db = a, which = c("Depends", "Imports", "LinkingTo"))[[1]]
        if (t %in% nx) return(paste(c(cur, t), collapse = " -> "))
        for (n in setdiff(intersect(nx, rownames(a)), seen)) { seen <- c(seen, n); frontier <- c(frontier, list(c(cur, n))) }
      }
    }
    t
  }
  sprintf("%s %s (R >= %s; %s)", top, a[top, "Version"], v[top], vapply(top, via, ""))
})

## rows: one per R version and dependency source; earlier rows are kept
row_re <- "^\\| ([0-9]+\\.[0-9]+\\.[0-9]+) \\|"
prev <- if (file.exists(out)) grep(row_re, readLines(out, warn = FALSE), value = TRUE) else character(0)
cells <- function(r) trimws(strsplit(sub("^\\|", "", sub("\\|$", "", r)), "|", fixed = TRUE)[[1]])
prev <- vapply(prev, function(r) {          # rows of the five-column table: current sources
  x <- cells(r); if (length(x) == 5L) x <- c(x[1], label[["source"]], x[-1])
  paste0("| ", paste(x, collapse = " | "), " |")
}, "", USE.NAMES = FALSE)
key <- function(r) { x <- cells(r); paste(x[1], x[2]) }
new_rows <- vapply(res, function(r) sprintf("| %s | %s | %s | %s | %s | %s |", r$full, r$from, r$deps,
                                            r$install, r$tests, if (r$pass) "yes" else "no"), "")
prev <- prev[!vapply(prev, key, "") %in% vapply(new_rows, key, "")]
rows <- c(prev, new_rows)
rows <- rows[order(numeric_version(vapply(rows, function(r) cells(r)[1], "")),
                   vapply(rows, function(r) cells(r)[2], ""))]
## Depends is set by the binary rows (the dependency versions available for that R)
bin_pass <- vapply(Filter(function(r) { x <- cells(r); x[2] == label[["binary"]] && x[6] == "yes" }, rows),
                   function(r) cells(r)[1], "")
lowest <- if (length(bin_pass)) min(numeric_version(bin_pass)) else NULL
notes <- if (file.exists(out)) {
  l <- readLines(out, warn = FALSE); k <- grep("^## Notes", l)
  if (length(k) && k < length(l)) l[(k + 1L):length(l)] else character(0)
} else character(0)
## a rerun replaces the script's own note for that R version and source
for (r in res) {
  tag <- sprintf("- %s (%s, recorded by the script):", r$full, r$from)
  notes <- notes[!startsWith(notes, tag)]
}
for (r in res) if (length(r$why))
  notes <- c(notes, sprintf("- %s (%s, recorded by the script): %s.", r$full, r$from, paste(r$why, collapse = "; ")))
lines <- c(
  "# R versions tested",
  "",
  "`Depends: R (>= x.y)` means that the package's own code passes its full test",
  "suite on R x.y with the dependency versions available for that R (its frozen",
  "CRAN binary repository).",
  "",
  paste0("Current CRAN sources of the dependency chain need a newer R: ",
         paste(src_floor, collapse = "; "), "."),
  "",
  "Written by `data-raw/validation/r_versions.R`. Each row: the dependencies",
  "(Imports and Suggests, with their own dependencies) installed into a temporary",
  "library outside the repository, either from the current CRAN sources compiled",
  "under that R or from that R's frozen CRAN binary repository; then",
  sprintf("`R CMD INSTALL` of `%s_%s.tar.gz` (built without vignettes by the default", pkg, ver),
  "R); then the full test suite (`tests/testthat`, with `NOT_CRAN=true`) against",
  "the installed package. A row",
  "passes when every dependency installs at or above the minimum DESCRIPTION",
  "declares, the package installs, and the tests have no failure and no error. Not",
  "shipped (`data-raw/` is in `.Rbuildignore`).",
  "",
  "| R | dependencies from | versions installed | R CMD INSTALL | test suite | passes |",
  "|---|---|---|---|---|---|",
  rows,
  "",
  if (!is.null(lowest)) paste0("Lowest passing R version: ", sub("^([0-9]+\\.[0-9]+).*$", "\\1", format(lowest))) else
    "Lowest passing R version: none",
  "",
  "## Notes",
  notes)
writeLines(lines, out)
cat(lines, sep = "\n")
