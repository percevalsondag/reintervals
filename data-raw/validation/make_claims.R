# Claims register of reintervals 1.0.0, and the claims gate.
#
# Every factual statement the package makes to a user (vignettes, README,
# DESCRIPTION, NEWS 1.0.0 section, the Rd of the exported functions (anchored
# in their roxygen source in R/), condition messages, cran-comments.md) is a
# row of the hand-curated register data-raw/validation/claims_map.csv:
#
#   claim_id   unique id, [a-z0-9-]
#   file       the file that makes the claim, relative to the package root
#   anchor     an exact quote of the claim (at most 25 words) that occurs once
#              in `file` (matched after collapsing white space and, in R
#              files, the roxygen "#'" and comment "#" prefixes)
#   type       number | behaviour | scope | provenance | process
#   claim      the claim in short
#   gates      one or more gates separated by " || ":
#                test:<test file> :: <test_that name>   (tests/testthat)
#                gen:<token>        a generated value: the inline r
#                                   expression of the anchor contains <token>;
#                                   its generator is a gate script
#                script:<path>      a gate script of this repository
#                                   (make_evidence.R, make_traceability.R,
#                                   make_provenance.R, precheck.sh, this file)
#                study:<path>@<commit>   a file of the study repository at a
#                                   commit
#                check:<file> :: <token>  a build-time assertion: <file> (a
#                                   vignette) contains a stopifnot() call whose
#                                   text contains <token>, so building the
#                                   vignette (R CMD check) stops when the
#                                   claim's condition is false
#   fails_how  how the gate fails when the claim becomes false
#                rversions:<file>  the R versions tested (data-raw/validation/
#                                   out/r_versions.md, written by
#                                   data-raw/validation/r_versions.R): its line
#                                   "Lowest passing R version: x.y" must equal
#                                   the R (>= x.y) of DESCRIPTION's Depends
#   action     gated | gate-added | reworded | removed | discrepancy |
#              maintained
#   note       free text
#
# MAINTAINED STATEMENTS. A claim that no check in the repository can verify
# (a statement about other software, a citation, an install instruction, a
# one-off submission statement) has action "maintained" and a row in
# data-raw/validation/claims_exclusions.csv (claim_id, category, review,
# dated, comparative): category "maintained statements (author)", review
# "review before each release", dated the ISO date of the last review. A
# comparative statement (comparative = TRUE) carries its date in the text:
# its anchor contains "as of <Month> <year>" of that date.
#
# THE GATE. The script stops (exit status 1) when
#   * a column is missing, an id is duplicated or malformed, or a type or
#     action is unknown;
#   * an anchor is longer than 25 words, or does not occur exactly once in its
#     file (for action = "removed": occurs at all; the file may be gone);
#   * a row anchored in README.Rmd has no copy in README.md (outside inline r
#     code), i.e. README.md is stale;
#   * a row other than removed / discrepancy / maintained has no gate, or has
#     an empty fails_how;
#   * the maintained rows and data-raw/validation/claims_exclusions.csv differ,
#     or an exclusion row has the wrong category, review rule or date, or a
#     comparative statement's anchor lacks its "as of" date;
#   * a test gate names a test file or a test_that() name that does not exist;
#   * a gen gate's token is not in its anchor, or the anchor has no inline r
#     code (`r ...`);
#   * a script gate names a file that does not exist;
#   * a study gate names a path that is not in the study repository at that
#     commit;
#   * a check gate's file has no stopifnot() call containing its token;
#   * a note carries a PROPOSE-GEN / PROPOSE-TEST / PROPOSE-REWORD proposal
#     without its outcome: "Outcome: done <date>: ...", "Outcome: accepted
#     <date>: <reason>" or "Outcome: open: <what would close it>";
#   * a number of out/news_numbers.md (make_evidence.R) or the capped-kr row
#     total and zero failure counts of out/kr_failure_rate.csv is not stated
#     in NEWS.md (the typed copies of the 1.0.0 "Default changes" section).
# It writes data-raw/validation/out/claims.csv (the register with the
# resolved gate status) and out/claims.md (counts by file, type and action).
#
# Run from the package root:
#   Rscript data-raw/validation/make_claims.R [path/to/reintervals-simstudy]

args <- commandArgs(trailingOnly = TRUE)
map_path <- Sys.getenv("REINTERVALS_CLAIMS_MAP", "data-raw/validation/claims_map.csv")
if (!file.exists("DESCRIPTION")) stop("run from the package root")
study <- if (length(args)) args[[1]] else
  Sys.getenv("REINTERVALS_SIMSTUDY", file.path("..", "reintervals-simstudy"))

map <- utils::read.csv(map_path, stringsAsFactors = FALSE, colClasses = "character",
                       na.strings = character(0))
cols <- c("claim_id", "file", "anchor", "type", "claim", "gates", "fails_how",
          "action", "note")
problems <- character(0)
fail <- function(...) problems <<- c(problems, paste0(...))

if (!identical(names(map), cols))
  stop("claims_map.csv columns must be: ", paste(cols, collapse = ", "))
dup <- unique(map$claim_id[duplicated(map$claim_id)])
if (length(dup)) fail("duplicated claim_id: ", paste(dup, collapse = ", "))
bad_id <- map$claim_id[!grepl("^[a-z0-9][a-z0-9-]*$", map$claim_id)]
if (length(bad_id)) fail("malformed claim_id: ", paste(bad_id, collapse = ", "))
types <- c("number", "behaviour", "scope", "provenance", "process")
actions <- c("gated", "gate-added", "reworded", "removed", "discrepancy", "maintained")
for (i in which(!map$type %in% types)) fail(map$claim_id[i], ": unknown type '", map$type[i], "'")
for (i in which(!map$action %in% actions)) fail(map$claim_id[i], ": unknown action '", map$action[i], "'")
## every audit proposal in a note has its outcome (done, accepted or open)
prop <- grepl("PROPOSE-(GEN|TEST|REWORD)", map$note)
outc <- grepl("Outcome: (done [0-9]{4}-[0-9]{2}-[0-9]{2}: |accepted [0-9]{4}-[0-9]{2}-[0-9]{2}: |open: )\\S",
              map$note)
for (i in which(prop & !outc)) fail(map$claim_id[i], ": a PROPOSE-* note without an outcome (done, accepted or open)")

## ---- text normalisation ----------------------------------------------------
norm <- function(x) {
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}
file_text <- local({
  cache <- list()
  function(f) {
    if (!is.null(cache[[f]])) return(cache[[f]])
    if (!file.exists(f)) return(NA_character_)
    l <- readLines(f, warn = FALSE, encoding = "UTF-8")
    if (grepl("\\.R$", f)) l <- sub("^\\s*#+'?\\s?", "", l)
    s <- norm(paste(l, collapse = " "))
    cache[[f]] <<- s
    s
  }
})
count_fixed <- function(hay, needle) {
  if (!nzchar(needle)) return(0L)
  m <- gregexpr(needle, hay, fixed = TRUE)[[1]]
  if (m[1] == -1L) 0L else length(m)
}
n_words <- function(x) length(strsplit(norm(x), " ", fixed = TRUE)[[1]])

## ---- test names ----------------------------------------------------------------
test_names <- local({
  out <- list()
  for (f in list.files("tests/testthat", "^test-.*\\.R$", full.names = TRUE)) {
    ex <- tryCatch(parse(f, keep.source = FALSE), error = function(e) NULL)
    nm <- character(0)
    for (e in ex) if (is.call(e) && identical(e[[1]], as.name("test_that")) &&
                      is.character(e[[2]])) nm <- c(nm, e[[2]])
    out[[basename(f)]] <- nm
  }
  out
})

study_ok <- function(path, commit) {
  if (!dir.exists(study)) return(NA)
  r <- suppressWarnings(system2("git", c("-C", shQuote(study), "cat-file", "-e",
                                         shQuote(paste0(commit, ":", path))),
                                stdout = FALSE, stderr = FALSE))
  identical(as.integer(r), 0L)
}

## ---- row checks --------------------------------------------------------------------
gate_status <- character(nrow(map))
for (i in seq_len(nrow(map))) {
  r <- map[i, ]
  id <- r$claim_id
  txt <- file_text(r$file)
  a <- norm(r$anchor)
  ## a removed claim may belong to a file that was itself removed
  if (is.na(txt) && r$action == "removed") next
  if (is.na(txt)) { fail(id, ": file not found: ", r$file); next }
  if (n_words(a) > 25) fail(id, ": anchor has ", n_words(a), " words (max 25)")
  k <- count_fixed(txt, a)
  if (r$action == "removed") {
    if (k > 0) fail(id, ": removed claim still present in ", r$file)
  } else if (k != 1) {
    fail(id, ": anchor found ", k, " times in ", r$file, ": \"", a, "\"")
  }
  if (r$file == "README.Rmd" && r$action != "removed" && !grepl("`r ", a, fixed = TRUE)) {
    md <- file_text("README.md")
    a_md <- gsub("`", "", a, fixed = TRUE)
    if (count_fixed(gsub("`", "", md, fixed = TRUE), a_md) < 1)
      fail(id, ": README.md has no copy of the README.Rmd anchor (stale README.md?)")
  }
  gates <- trimws(strsplit(r$gates, " || ", fixed = TRUE)[[1]])
  gates <- gates[nzchar(gates)]
  if (!length(gates) && !r$action %in% c("removed", "discrepancy", "maintained"))
    fail(id, ": no gate (action '", r$action, "')")
  if (length(gates) && !nzchar(trimws(r$fails_how)))
    fail(id, ": fails_how is empty")
  st <- character(0)
  for (g in gates) {
    kind <- sub(":.*$", "", g); val <- sub("^[^:]*:", "", g)
    if (kind == "test") {
      parts <- strsplit(val, " :: ", fixed = TRUE)[[1]]
      tf <- trimws(parts[1]); tn <- paste(parts[-1], collapse = " :: ")
      if (is.null(test_names[[tf]])) fail(id, ": test file not found: ", tf)
      else if (!tn %in% test_names[[tf]]) fail(id, ": test not found: ", tf, " :: ", tn)
      st <- c(st, "test")
    } else if (kind == "gen") {
      if (!grepl("`r ", a, fixed = TRUE)) fail(id, ": gen gate but the anchor has no inline r code")
      if (!grepl(val, a, fixed = TRUE)) fail(id, ": gen token '", val, "' not in the anchor")
      st <- c(st, "generated")
    } else if (kind == "script") {
      if (!file.exists(val)) fail(id, ": gate script not found: ", val)
      st <- c(st, "script")
    } else if (kind == "study") {
      p <- sub("@[^@]*$", "", val); cm <- sub("^.*@", "", val)
      ok <- study_ok(p, cm)
      if (is.na(ok)) fail(id, ": study repository not found at ", study)
      else if (!ok) fail(id, ": study file not at that commit: ", val)
      st <- c(st, "study")
    } else if (kind == "check") {
      parts <- strsplit(val, " :: ", fixed = TRUE)[[1]]
      cf <- trimws(parts[1]); tok <- paste(parts[-1], collapse = " :: ")
      src <- if (file.exists(cf)) paste(readLines(cf, warn = FALSE), collapse = "\n") else NA
      if (is.na(src)) fail(id, ": check file not found: ", cf)
      else {
        calls <- regmatches(src, gregexpr("stopifnot\\((?:[^()]|\\((?:[^()]|\\([^()]*\\))*\\))*\\)", src, perl = TRUE))[[1]]
        if (!any(grepl(tok, calls, fixed = TRUE)))
          fail(id, ": no stopifnot() in ", cf, " contains '", tok, "'")
      }
      st <- c(st, "check")
    } else if (kind == "rversions") {
      if (!file.exists(val)) fail(id, ": R versions file not found: ", val)
      else {
        lo <- sub("^Lowest passing R version: *", "",
                  grep("^Lowest passing R version:", readLines(val, warn = FALSE), value = TRUE))
        dep <- sub("^.*R \\(>= *([0-9.]+)\\).*$", "\\1",
                   grep("^Depends:", readLines("DESCRIPTION", warn = FALSE), value = TRUE))
        if (length(lo) != 1L) fail(id, ": ", val, " has no single 'Lowest passing R version:' line")
        else if (!identical(trimws(lo), dep))
          fail(id, ": DESCRIPTION Depends R (>= ", dep, ") but ", val, " says ", lo)
      }
      st <- c(st, "rversions")
    } else fail(id, ": unknown gate kind '", kind, "'")
  }
  gate_status[i] <- paste(unique(st), collapse = "+")
}

## ---- maintained statements --------------------------------------------------
local({
  ex_path <- "data-raw/validation/claims_exclusions.csv"
  mt <- map$claim_id[map$action == "maintained"]
  if (!file.exists(ex_path)) {
    if (length(mt)) fail("maintained statements: ", ex_path, " not found")
    return()
  }
  ex <- utils::read.csv(ex_path, stringsAsFactors = FALSE, colClasses = "character")
  if (!identical(names(ex), c("claim_id", "category", "review", "dated", "comparative")))
    { fail(ex_path, ": columns must be claim_id, category, review, dated, comparative"); return() }
  for (id in setdiff(mt, ex$claim_id)) fail(id, ": maintained but not in ", ex_path)
  for (id in setdiff(ex$claim_id, mt)) fail(id, ": in ", ex_path, " but its action is not maintained")
  for (k in seq_len(nrow(ex))) {
    id <- ex$claim_id[k]
    if (ex$category[k] != "maintained statements (author)") fail(id, ": exclusion category '", ex$category[k], "'")
    if (ex$review[k] != "review before each release") fail(id, ": exclusion review rule '", ex$review[k], "'")
    d <- tryCatch(as.Date(ex$dated[k], format = "%Y-%m-%d"), error = function(e) NA)
    if (is.na(d)) { fail(id, ": exclusion date '", ex$dated[k], "' is not an ISO date"); next }
    if (!ex$comparative[k] %in% c("TRUE", "FALSE")) fail(id, ": comparative must be TRUE or FALSE")
    if (identical(ex$comparative[k], "TRUE")) {
      asof <- paste("as of", month.name[as.integer(format(d, "%m"))], format(d, "%Y"))
      a <- norm(map$anchor[map$claim_id == id])
      if (length(a) == 1L && !grepl(asof, a, ignore.case = TRUE))
        fail(id, ": comparative statement without '", asof, "' in its anchor")
    }
  }
})

## ---- NEWS numbers against the generated evidence ---------------------------
## The numbers of the NEWS 1.0.0 "Default changes" section are typed copies of
## out/news_numbers.md (written by make_evidence.R) and of
## out/kr_failure_rate.csv. Every median, range, rate and selection count there
## must occur in NEWS.md, and the Kenward-Roger failure counts must be zero
## with the row total NEWS states.
local({
  nn <- "data-raw/validation/out/news_numbers.md"
  kr <- "data-raw/validation/out/kr_failure_rate.csv"
  news <- file_text("NEWS.md")
  if (!file.exists(nn)) { fail("news numbers: ", nn, " not found"); return() }
  l <- readLines(nn, warn = FALSE)
  toks <- unlist(regmatches(l, gregexpr("median [0-9.]+, range [0-9.]+-[0-9.]+|[0-9]+ of [0-9]+", l)))
  toks <- sub("^median ", "", toks)   # NEWS: "median width ratio to ... 1.011, range 1.000-2.051"
  for (t in unique(toks)) if (count_fixed(news, t) < 1)
    fail("news numbers: NEWS.md lacks '", t, "' (", nn, ")")
  ## the rate after the label (ties not binding); the rule file's tie-inclusive
  ## rate follows in parentheses and is not quoted in NEWS.md
  rates <- as.numeric(sub("^.*?\\): ([0-9.]+)( \\(rule file.*)?$", "\\1",
                          grep("cap-binding rate", l, value = TRUE), perl = TRUE))
  if (anyNA(rates)) fail("news numbers: cannot read a cap-binding rate in ", nn)
  for (r in rates) {
    pct <- sprintf("%.1f%%", 100 * r)
    if (count_fixed(news, pct) < 1) fail("news numbers: NEWS.md lacks the cap-binding rate ", pct)
  }
  if (!file.exists(kr)) { fail("news numbers: ", kr, " not found"); return() }
  k <- utils::read.csv(kr)
  k <- k[k$arm == "capped-kr", ]
  if (any(k$n_error > 0 | k$n_error_numerical > 0 | k$n_dfKR_nonfinite > 0))
    fail("news numbers: a capped-kr row failed in ", kr, " but NEWS.md says none did")
  tot <- formatC(sum(k$n_rows), format = "d", big.mark = ",")
  if (count_fixed(news, paste0("any of the ", tot, " `capped-kr` rows")) != 1)
    fail("news numbers: NEWS.md does not state the ", tot, " capped-kr rows of ", kr)
})

if (length(problems)) {
  cat("claims gate FAILED (", length(problems), " problem(s)):\n", sep = "")
  cat(paste0("  ", problems), sep = "\n")
  quit(status = 1)
}

## ---- outputs ------------------------------------------------------------------------
out <- cbind(map, gate_kinds = gate_status)
dir.create("data-raw/validation/out", showWarnings = FALSE)
utils::write.csv(out, "data-raw/validation/out/claims.csv", row.names = FALSE)
tab <- function(x) paste0("| ", names(x), " | ", as.integer(x), " |", collapse = "\n")
md <- c("# Claims register: summary",
        "",
        "Generated by `data-raw/validation/make_claims.R` from `claims_map.csv`. Do not edit.",
        "",
        sprintf("%d claims; every one passed the claims gate.", nrow(map)),
        "", "## By file", "", "| file | claims |", "|---|---|", tab(table(map$file)),
        "", "## By type", "", "| type | claims |", "|---|---|", tab(table(map$type)),
        "", "## By action", "", "| action | claims |", "|---|---|", tab(table(map$action)),
        "", "## By gate kind", "", "| gate kinds | claims |", "|---|---|",
        tab(table(ifelse(nzchar(gate_status), gate_status, "(none)"))))
writeLines(md, "data-raw/validation/out/claims.md")
cat(sprintf("claims gate passed: %d claims (%s)\n", nrow(map),
            paste(names(table(map$action)), table(map$action), sep = " ", collapse = ", ")))
