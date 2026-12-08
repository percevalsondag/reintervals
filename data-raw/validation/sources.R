# Shared helpers of the data-raw/validation scripts: locate the study
# repository (reintervals-simstudy) and stamp every input file with the commit
# that last touched it, or "untracked" plus its SHA-256 when it is not under
# version control.

simstudy_root <- function(args = character(0)) {
  root <- if (length(args)) args[[1]] else
    Sys.getenv("REINTERVALS_SIMSTUDY", file.path("..", "reintervals-simstudy"))
  root <- normalizePath(root, mustWork = TRUE)
  if (!dir.exists(file.path(root, "step13")))
    stop("not a reintervals-simstudy checkout: ", root)
  root
}

## "<path> @ <commit>" for a tracked file, "<path> @ untracked (HEAD <commit>),
## sha256 <hash>" otherwise. Paths are relative to the study repository.
source_stamp <- function(root, rel) {
  git <- function(...) suppressWarnings(system2("git", c("-C", shQuote(root), ...),
                                                stdout = TRUE, stderr = FALSE))
  head <- git("rev-parse", "--short", "HEAD")
  tracked <- length(git("ls-files", "--error-unmatch", shQuote(rel))) > 0L
  if (tracked) {
    return(sprintf("%s @ %s", rel, git("log", "-1", "--format=%h", "--", shQuote(rel))))
  }
  p <- file.path(root, rel)
  sha <- NA_character_
  if (file.exists(p) && !dir.exists(p)) {
    s <- suppressWarnings(system2("shasum", c("-a", "256", shQuote(p)), stdout = TRUE))
    sha <- sub(" .*", "", s[1])
  }
  sprintf("%s @ untracked (study HEAD %s)%s", rel, head,
          if (is.na(sha)) "" else paste0(", sha256 ", sha))
}

read_study <- function(root, rel) {
  utils::read.csv(file.path(root, rel), stringsAsFactors = FALSE)
}
