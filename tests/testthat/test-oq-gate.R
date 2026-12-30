## The gate of the validated-environment (OQ) tier, helper-tolerance.R:
## oq_validated_environment() is TRUE only when every compared field of
## oq-environment.dcf equals the current environment.

oq_env_fixture <- function() {
  c(R = "4.6.2", lme4 = "2.1.0", pbkrtest = "0.5.5", Matrix = "1.7.4",
    nloptr = "2.2.1", numDeriv = "2016.8.1.1", OS.family = "Darwin",
    arch = "aarch64", BLAS = "reference", OS.version = "macOS 27.0",
    BLAS.path = "/opt/R/lib/libRblas.0.dylib", LAPACK = "/opt/R/lib/libRlapack.dylib (3.12.1)")
}
oq_write_dcf <- function(rec) {
  f <- withr::local_tempfile(fileext = ".dcf", .local_envir = parent.frame())
  write.dcf(as.data.frame(as.list(rec), check.names = FALSE), f)
  f
}

test_that("the OQ gate is TRUE when every compared field matches", {
  rec <- oq_env_fixture()
  f <- oq_write_dcf(rec)
  expect_true(oq_validated_environment(current = rec, file = f))
})

test_that("the OQ gate is FALSE when only the OS family, only the arch or only the BLAS differs", {
  rec <- oq_env_fixture()
  f <- oq_write_dcf(rec)
  for (d in list(c(OS.family = "Linux"), c(OS.family = "Windows"),
                 c(arch = "x86_64"),
                 c(BLAS = "Accelerate"), c(BLAS = "OpenBLAS"), c(BLAS = "MKL"))) {
    cur <- rec
    cur[names(d)] <- d
    expect_false(oq_validated_environment(current = cur, file = f),
                 info = paste(names(d), d))
  }
})

test_that("the OQ gate is FALSE when only the R or a package version differs", {
  rec <- oq_env_fixture()
  f <- oq_write_dcf(rec)
  for (k in c("R", "lme4", "pbkrtest", "Matrix", "nloptr", "numDeriv")) {
    cur <- rec
    cur[[k]] <- "0.0.1"
    expect_false(oq_validated_environment(current = cur, file = f), info = k)
  }
})

test_that("the OQ gate ignores the OS version, the BLAS path and the LAPACK", {
  rec <- oq_env_fixture()
  f <- oq_write_dcf(rec)
  cur <- rec
  cur[c("OS.version", "BLAS.path", "LAPACK")] <-
    c("macOS 28.1", "/elsewhere/libRblas.dylib", "/elsewhere/libRlapack.dylib (3.12.0)")
  expect_true(oq_validated_environment(current = cur, file = f))
})

test_that("the OQ gate is FALSE when a compared field is not recorded", {
  rec <- oq_env_fixture()
  for (k in c("OS.family", "arch", "BLAS")) {
    f <- oq_write_dcf(rec[names(rec) != k])
    expect_false(oq_validated_environment(current = rec, file = f), info = k)
  }
  expect_false(oq_validated_environment(current = rec, file = tempfile(fileext = ".dcf")))
})

test_that("the OQ skip reason names the recorded environment and the fields that differ", {
  rec <- oq_env_fixture()
  f <- oq_write_dcf(rec)
  cur <- rec
  cur[c("R", "Matrix")] <- c("4.5.3", "1.7.5")
  expect_identical(oq_skip_reason(current = cur, file = f),
    paste0("not the validated environment; recorded: R 4.6.2, lme4 2.1.0, pbkrtest 0.5.5, Matrix 1.7.4, ",
           "nloptr 2.2.1, numDeriv 2016.8.1.1, OS.family Darwin, arch aarch64, BLAS reference; ",
           "here: R 4.5.3, Matrix 1.7.5"))
})

test_that("the BLAS identity is the implementation, not the path", {
  expect_identical(oq_blas_identity(""), "reference")
  expect_identical(oq_blas_identity("/Library/Frameworks/R.framework/Versions/4.6-arm64/Resources/lib/libRblas.0.dylib"), "reference")
  expect_identical(oq_blas_identity("/Library/Frameworks/R.framework/Versions/4.6-arm64/Resources/lib/libRblas.vecLib.dylib"), "Accelerate")
  expect_identical(oq_blas_identity("/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib"), "Accelerate")
  expect_identical(oq_blas_identity("/usr/lib/R/lib/libR.so"), "reference")
  expect_identical(oq_blas_identity("/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0"), "reference")
  expect_identical(oq_blas_identity("/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"), "OpenBLAS")
  expect_identical(oq_blas_identity("/opt/intel/oneapi/mkl/latest/lib/libmkl_rt.so.2"), "MKL")
  expect_identical(oq_blas_identity("C:/PROGRA~1/R/R-46~1.2/bin/x64/Rblas.dll"), "reference")
  expect_identical(oq_blas_identity("/usr/lib/x86_64-linux-gnu/atlas/libblas.so.3"), "ATLAS")
  expect_identical(oq_blas_identity("/usr/lib/x86_64-linux-gnu/blis-openmp/libblas.so.3"), "BLIS")
  ## a vendor name elsewhere in the path is not the implementation
  expect_identical(oq_blas_identity("/home/publisher/atlas/R/lib/libRblas.so"), "reference")
})

test_that("the dcf records every compared field and lists them in its Compared field", {
  rec <- read.dcf(oq_environment_file())[1, ]
  expect_true(all(OQ_COMPARED %in% names(rec)))
  expect_identical(trimws(strsplit(rec[["Compared"]], ",")[[1]]), OQ_COMPARED)
  expect_true(rec[["OS.family"]] %in% c("Darwin", "Linux", "Windows"))
  expect_true(all(c("OS.version", "BLAS.path", "LAPACK") %in% names(rec)))
})
