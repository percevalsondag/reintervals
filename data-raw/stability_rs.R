## Build data/stability_rs.rda: a simulated stability data set for the examples.
##
## 6 lots, each measured at months 0, 3, 6, 9, 12, 18 and 24 (balanced).
##   assay = 100 + b0 + (-0.3 + b1) * month + e
##   b0 ~ N(0, 1.5), b1 ~ N(0, 0.01) (variances), corr(b0, b1) = 0.6, e ~ N(0, 1)
## rounded to one decimal. The design and every parameter value are those of one
## design of the first validation study (random intercept and slope, 6 lots, all
## lots at every time point, most of the variance between lots).
##
## The seed is a date, fixed before the data were looked at. The test
## test-stability-rs.R repeats this generator and compares it with the shipped data.
##
## Run from the package root:  Rscript data-raw/stability_rs.R
make_stability_rs <- function() {
  set.seed(20261228, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  n_lots <- 6
  months <- c(0, 3, 6, 9, 12, 18, 24)
  v0 <- 1.5; v1 <- 0.01; rho <- 0.6; ve <- 1
  cv <- rho * sqrt(v0 * v1)
  b <- matrix(stats::rnorm(2 * n_lots), n_lots) %*% chol(matrix(c(v0, cv, cv, v1), 2))
  d <- expand.grid(month = months, lot = factor(paste0("L", seq_len(n_lots))))
  k <- as.integer(d$lot)
  y <- 100 + b[k, 1] + (-0.3 + b[k, 2]) * d$month + stats::rnorm(nrow(d), 0, sqrt(ve))
  data.frame(lot = d$lot, month = d$month, assay = round(y, 1))
}
if (sys.nframe() == 0L) {
  stability_rs <- make_stability_rs()
  save(stability_rs, file = "data/stability_rs.rda", version = 2)
}
