# =============================================================================
# Modified large-sample (MLS) upper confidence bound on a linear combination of
# expected mean squares,  theta = sum_j k_j E[MS_j],  MS_j independent with
# MS_j * df_j / E[MS_j] ~ chi^2(df_j). Method-pure (base R).
#
# * All k_j >= 0 -> Graybill & Wang (1980), as given in Burdick & Graybill
#   (1992, Section 3.2.4, eq. 3.2.5, p. 32):
#     U = theta_hat + sqrt( sum_j H_j^2 k_j^2 MS_j^2 ),  H_j = df_j / chi2_{a}(df_j) - 1.
# * Exactly one k_r < 0 -> Ting, Burdick, Graybill, Jeyaratnam & Lu (1990),
#   J Stat Comput Simul 35(3-4):135-143, doi:10.1080/00949659008811240, as given
#   in Burdick & Graybill (1992, Section 3.3.2, eq. 3.3.4, pp. 40-41), in the
#   book's notation (F_{d:a,b} has area d to the RIGHT). With q over the
#   positive coefficients and d_r = -k_r:
#     U = theta_hat + sqrt( sum_q H_q^2 k_q^2 MS_q^2 + G_r^2 d_r^2 MS_r^2
#                           + sum_q H_qr k_q d_r MS_q MS_r ),
#     G_r  = 1 - df_r / chi2_{1-a}(df_r)          (= 1 - 1/F_{a:df_r,inf})
#     F_qr = F_{1-a:df_q,df_r}  (= qf(a, df_q, df_r))
#     H_qr = ((1 - F_qr)^2 - H_q^2 F_qr^2 - G_r^2) / F_qr,
#   the sqrt argument floored at 0 (a package guard, not in the book). With one
#   positive term this is exactly the reference implementation
#   (reintervals-simstudy pilot/methods.R, mls_upper()), which is the oracle for
#   this branch. Burdick & Graybill (1992) Chapter 3 treats balanced designs:
#   applied to the expected mean squares of the unbalanced synthesis
#   (design-synthesis.R) the bound is used beyond that stated scope.
# * Two or more k_j < 0 -> error (reintervals_error_unsupported): the bound
#   for more than one negative coefficient is not implemented or validated.
#
# "Negative" means k_j < -tol * max|k| (tol = 1e-12). The unbalanced EMS
# synthesis returns k_AB = -2.8e-16 for 2 x 2 crossed tables whose exact k_AB is
# 0; a bare k < 0 test would switch those to the TBG bound on round-off.
# =============================================================================

## Returns list(U, excess, bound): U = estimate + excess, excess = the sqrt term
## (kept separate so the Graybill-Wang arithmetic of ti_francq() is unchanged
## bit for bit), bound = "graybill-wang" or "ting-burdick-graybill".
.mls_upper <- function(ms, k, df, conf, tol = 1e-12) {
  a <- 1 - conf
  est <- sum(k * ms)
  neg <- k < -tol * max(abs(k))
  if (!any(neg)) {
    h <- df / stats::qchisq(a, df = df) - 1
    excess <- sqrt(sum(h^2 * k^2 * ms^2))
    return(list(U = est + excess, excess = excess, bound = "graybill-wang"))
  }
  if (sum(neg) > 1L) {
    .abort(sprintf(paste0("The tolerance interval is not available for this design: %d mean ",
                          "squares (%s) enter the variance estimate with a negative sign, and ",
                          "the upper bound on the variance allows at most one."),
                   sum(neg), paste(names(k)[neg], collapse = ", ")),
           class = "reintervals_error_unsupported")
  }
  ## Reachability (provenance audit, 1.0.0): no supported design reaches this
  ## branch. The balanced closed forms have k_j >= 0 (crossed: k_AB = (1 - 1/A
  ## - 1/B) / n >= 0 for A, B >= 2; one-way and nested: non-negative); the
  ## unbalanced synthesis gave no k_j < -tol on 3000 random crossed and 3000
  ## random nested cell-count tables (seeded search; crossed minimum k/max|k|
  ## -7.4e-16, the round-off the tolerance absorbs); and none of the 188
  ## random-intercept cells of the step-13 grid (the 13b grid is a subset) has
  ## one (minimum k/max|k| 0.107). Kept, tested directly (test-mls.R), for a
  ## design whose coefficients could be negative.
  pos <- !neg
  Hq <- df[pos] / stats::qchisq(a, df = df[pos]) - 1
  cq <- k[pos]; Sq <- ms[pos]
  Gr <- 1 - df[neg] / stats::qchisq(1 - a, df = df[neg])
  dr <- -k[neg]; Sr <- ms[neg]
  Fqr <- stats::qf(a, df[pos], df[neg])
  Hqr <- ((1 - Fqr)^2 - Hq^2 * Fqr^2 - Gr^2) / Fqr
  VU <- sum((Hq * cq * Sq)^2) + (Gr * dr * Sr)^2 + sum(Hqr * cq * dr * Sq * Sr)
  excess <- sqrt(max(VU, 0))
  list(U = est + excess, excess = excess, bound = "ting-burdick-graybill")
}
