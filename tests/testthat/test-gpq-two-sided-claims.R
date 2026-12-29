# Gate: what the random-slope GPQ documentation and validation note say about
# the two-sided rows comes from the evidence table (numbers$unflagged, route
# "gpq_rs:two_sided"). While a two-sided unit fails there, neither ?ti_lmm nor
# the limitation note may say that two-sided rows pass, and both must quote
# the failing unit's P, confidence and worst coverage.

uf_rs2 <- function() {
  u <- .validation_evidence$numbers$unflagged
  u[u$route == "gpq_rs:two_sided", , drop = FALSE]
}
## the claim as 1.0.0 shipped it: "Two-sided rows pass" (help page) and
## "Two-sided GPQ intervals of the random-slope route pass" (the warning of
## 1.0.0 previews; now the note)
pass_claim <- "Two-sided (rows|GPQ intervals of the random-slope route) (pass|met the validation)"
squash <- function(x) gsub("[[:space:]]+", " ", paste(x, collapse = " "))

test_that("the two-sided sentence is generated from the evidence and quotes the failing unit", {
  u <- uf_rs2()
  txt <- .gpq_rs_two_sided_text()
  if (nrow(u)) {
    expect_false(grepl(pass_claim, txt))
    expect_match(txt, "not every two-sided setting met the validation criteria", fixed = TRUE)
    for (i in seq_len(nrow(u))) {
      expect_match(txt, sprintf("P %s, confidence %s had lowest coverage", u$P[i], u$levels[i]), fixed = TRUE)
      expect_match(txt, sprintf("%.3f at nominal %s", u$lo[i], u$levels[i]), fixed = TRUE)
    }
  } else {
    expect_match(txt, "Two-sided rows met the validation criteria", fixed = TRUE)
  }
})

test_that("the one-sided random-slope GPQ note quotes its own regions and says nothing on two-sided rows", {
  fm <- suppressMessages(lme4::lmer(Reaction ~ Days + (1 + Days | Subject), lme4::sleepstudy))
  expect_no_warning(x <- ti_lmm(fm, data.frame(Days = 5), sides = "upper",
                                control = lmm_interval_control(seed = 1)))
  expect_identical(x$validation_class, "b")
  msg <- attr(x, "validation_notes")
  expect_length(msg, 1L)
  ## about the one-sided limits only: nothing on the two-sided rows
  expect_false(grepl("[Tt]wo-sided", msg))
  for (q in quoted_regions("gpq_rs:one_sided", "upper", "ge95", "observation"))
    expect_match(msg, q, fixed = TRUE)
  if (nrow(uf_rs2())) expect_false(grepl(pass_claim, msg))
})

test_that("?ti_lmm (source Rd) carries the evidence sentence; no pass claim in man/ or vignettes/", {
  root <- testthat::test_path("..", "..")
  skip_if_not(dir.exists(file.path(root, "man")) && dir.exists(file.path(root, "R")),
              "package sources not available")
  rd <- squash(readLines(file.path(root, "man", "ti_lmm.Rd"), warn = FALSE))
  rd <- gsub("\\\\(code|link)\\{([^}]*)\\}", "\\2", rd)
  expect_true(grepl(squash(.gpq_rs_two_sided_text(end = "")), rd, fixed = TRUE))
  if (nrow(uf_rs2())) {
    files <- c(list.files(file.path(root, "man"), full.names = TRUE),
               list.files(file.path(root, "vignettes"), "[.]Rmd$", full.names = TRUE))
    hits <- Filter(function(f) grepl(pass_claim, squash(readLines(f, warn = FALSE))), files)
    expect_identical(basename(unlist(hits)), character(0))
  }
})
