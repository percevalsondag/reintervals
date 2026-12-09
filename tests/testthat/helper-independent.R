# Independent implementations for the verification tests (test-verify-*.R).
#
# Every function here is written from the published formulas or the
# documented definition of the option, and uses only lme4, pbkrtest, lmerTest,
# stats and base outputs (the model frame, VarCorr(), fixef(), vcov(), the
# model matrices, getME()). None calls a reintervals function, exported or
# internal; the verbs under test are called only in the test files, and their
# output is compared with the values computed here. All names start with
# `ind_` so they cannot mask a package function.

## The package's warnings are expected in these tests (non-default arms,
## extrapolated t0, singular fits); muffle every reintervals warning, and only
## those, so the test-time warning count is unchanged.
ind_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(w)
    if (inherits(w, c("reintervals_warning", "reintervals_validation_warning")))
      invokeRestart("muffleWarning"))
}
ind_fit <- function(f, d, ...) suppressMessages(lme4::lmer(f, data = d, ...))
## lme4 fit at tight convergence (nloptwrap tolerances 1e-14): used where an
## estimate must be a stationary point of the REML criterion to compare
## Satterthwaite df across parametrizations
ind_tight <- lme4::lmerControl(optimizer = "nloptwrap",
                               optCtrl = list(xtol_abs = 1e-14, ftol_abs = 1e-14,
                                              xtol_rel = 1e-14, ftol_rel = 1e-14,
                                              maxeval = 1e5))
ind_dg <- function(x) attr(x, "diagnostics")

## ---- numerical rank and the containment df -------------------------------------
## Rank from the singular values (tolerance max(dim) * eps * d_max), not QR.
ind_rank <- function(M) {
  d <- svd(M, nu = 0, nv = 0)$d
  sum(d > max(dim(M)) * .Machine$double.eps * max(d))
}
## Containment df, from its documented definition: order the random-intercept
## terms coarsest first (fewest levels); the stratum df of term k is
## rank[X Z_1 .. Z_k] - rank[X Z_1 .. Z_{k-1}]; the containment df is
## max(1, min over the random terms). Z_k is the indicator matrix of grouping
## factor k, built here from lme4's factor list with model.matrix().
ind_containment_df <- function(m) {
  X <- as.matrix(lme4::getME(m, "X"))
  fl <- lme4::getME(m, "flist")
  Zs <- lapply(fl, function(f) stats::model.matrix(~ 0 + f, data.frame(f = factor(f))))
  Zs <- Zs[order(vapply(fl, nlevels, numeric(1)))]
  M <- X; r_prev <- ind_rank(M); r <- numeric(length(Zs))
  for (k in seq_along(Zs)) {
    M <- cbind(M, Zs[[k]]); rk <- ind_rank(M)
    r[k] <- rk - r_prev; r_prev <- rk
  }
  max(1, min(r))
}

## ---- REML observed information, analytically ------------------------------------
## For V = sum_i phi_i V_i (V linear in the variance parameters phi) the REML
## log-likelihood l = -1/2 [log|V| + log|X'V^-1 X| + y'Py] (Harville 1977,
## JASA 72:320-338, p. 325, L1), P = V^-1 - V^-1 X (X'V^-1 X)^-1 X'V^-1, has
## second derivatives (Harville 1977, p. 326, Section 5, with d2V = 0 because V
## is linear in phi, eq. 2.3, p. 322, and V^-1 (y - X alpha-hat) = Py for the
## GLS alpha-hat, the identity Harville prints premultiplied by Z', p. 322)
##   d2 l / dphi_i dphi_j = 1/2 tr(P V_i P V_j) - y'P V_i P V_j P y,
## so the observed information is I_ij = -1/2 tr(P V_i P V_j) + y'P V_i P V_j P y,
## exact (no numerical derivative). Returns the information, C = (X'V^-1 X)^-1
## and V^-1 at phi.
ind_reml_info <- function(y, X, Vl, phi) {
  V <- Reduce(`+`, Map(`*`, Vl, phi))
  Vi <- solve(V); ViX <- Vi %*% X
  C <- solve(crossprod(X, ViX))
  P <- Vi - ViX %*% C %*% t(ViX)
  Py <- P %*% y
  PV <- lapply(Vl, function(A) P %*% A)
  k <- length(Vl); I <- matrix(0, k, k, dimnames = list(names(Vl), names(Vl)))
  for (i in seq_len(k)) for (j in i:k) {
    I[i, j] <- I[j, i] <- -0.5 * sum(PV[[i]] * t(PV[[j]])) +
      as.numeric(crossprod(Py, Vl[[i]] %*% PV[[j]] %*% Py))
  }
  list(info = I, C = C, Vi = Vi)
}
## Gradient of x0' (X'V^-1 X)^-1 x0 in phi: x0' C X'V^-1 V_i V^-1 X C x0.
ind_vf_grad <- function(x0, X, Vl, ri) {
  a <- ri$Vi %*% X %*% ri$C %*% x0
  vapply(Vl, function(A) as.numeric(crossprod(a, A %*% a)), numeric(1))
}
## Satterthwaite df 2 v^2 / (g' A g).
ind_satt <- function(v, g, A) 2 * v^2 / as.numeric(t(g) %*% A %*% g)

## ---- random-intercept models -------------------------------------------------------
## V_i = Z_i Z_i' per grouping factor (indicators from lme4's factor list) and
## the identity for the residual; phi from VarCorr(), in the same order.
ind_ri_parts <- function(m) {
  fl <- lme4::getME(m, "flist")
  n <- length(lme4::getME(m, "y"))
  Vl <- lapply(fl, function(f) outer(as.integer(f), as.integer(f), "==") * 1)
  Vl$Residual <- diag(n)
  vc <- as.data.frame(lme4::VarCorr(m))
  phi <- vc$vcov[match(names(Vl), vc$grp)]
  stopifnot(!anyNA(phi))
  list(Vl = Vl, phi = stats::setNames(phi, names(Vl)),
       y = as.numeric(lme4::getME(m, "y")), X = as.matrix(lme4::getME(m, "X")))
}
## The Francq, Lin & Hoyer (2019, Eqs. 21-24) prediction-interval pieces at a
## fixed-effect row x0: V_F = x0' vcov x0, sigma2_T = sum of the variance
## components, df_F = 2 sigma2_T^2 / (1' A 1), A the inverse observed
## information of the variance components.
ind_francq_pi <- function(m, x0) {
  p <- ind_ri_parts(m)
  ri <- ind_reml_info(p$y, p$X, p$Vl, p$phi)
  A <- solve(ri$info)
  s2T <- sum(p$phi)
  list(VF = as.numeric(t(x0) %*% as.matrix(stats::vcov(m)) %*% x0), s2T = s2T,
       df_F = 2 * s2T^2 / sum(A), A = A, phi = p$phi)
}

## ---- random-slope models (one grouping factor, y ~ 1 + t) ---------------------------
## V = Z (I_B kron Sigma) Z' + s2e I with z = (1, t): within a lot,
## V_ij = s2_0 + s01 (t_i + t_j) + s2_1 t_i t_j (+ s2e on the diagonal).
## type "corr": phi = (s2_0, s01, s2_1, s2e); "indep": (s2_0, s2_1, s2e).
ind_slope_parts <- function(m, time, lot) {
  mf <- stats::model.frame(m)
  tt <- as.numeric(mf[[time]]); g <- as.integer(factor(mf[[lot]]))
  n <- length(tt); G <- outer(g, g, "==") * 1
  vc <- as.data.frame(lme4::VarCorr(m))
  s2_0 <- vc$vcov[vc$var1 %in% "(Intercept)" & is.na(vc$var2)]
  s2_1 <- vc$vcov[vc$var1 %in% time & is.na(vc$var2)]
  s01 <- vc$vcov[!is.na(vc$var2)]
  s2e <- vc$vcov[vc$grp == "Residual"]
  corr <- length(s01) == 1L
  Vl <- list(s2_0 = G)
  if (corr) Vl$s01 <- G * outer(tt, tt, "+")
  Vl$s2_1 <- G * outer(tt, tt); Vl$s2e <- diag(n)
  phi <- if (corr) c(s2_0 = s2_0, s01 = s01, s2_1 = s2_1, s2e = s2e) else
    c(s2_0 = s2_0, s2_1 = s2_1, s2e = s2e)
  list(Vl = Vl, phi = phi, corr = corr, tt = tt, B = length(unique(g)), n = n,
       y = as.numeric(lme4::getME(m, "y")), X = cbind(1, tt))
}
## The random-slope "reml" prediction interval (Francq et al. 2019, eqs.
## 21/23, with the REML variance function), from its documented definition:
##   mu(t0) +/- t(nu_T) sqrt(V_F + V_G(t0) + s2e),
## V_F = x0' vcov x0, V_G(t0) = z0' Sigma z0 (floored at 0), nu_T the
## Satterthwaite df of V_T = V_G + s2e from the inverse observed information;
## on a singular fit (lme4::isSingular() TRUE) there is no covariance and nu_T
## is the containment df: B - 2 when V_G / V_T >= 0.5, else n - 2 - 2B; the
## same containment df when the Satterthwaite df is below 1.
## Also returns the CI pieces (nu_F, the Satterthwaite df of V_F).
ind_slope_pi <- function(m, t0, time, lot, level = 0.95, sides = "two.sided") {
  p <- ind_slope_parts(m, time, lot)
  x0 <- c(1, t0)
  b <- unname(lme4::fixef(m))
  mu <- sum(x0 * b)
  VF <- as.numeric(t(x0) %*% as.matrix(stats::vcov(m)) %*% x0)
  ph <- p$phi
  VG <- max(0, ph[["s2_0"]] + (if (p$corr) 2 * t0 * ph[["s01"]] else 0) + t0^2 * ph[["s2_1"]])
  VT <- VG + ph[["s2e"]]
  cont <- if (VG / VT >= 0.5) max(1, p$B - 2) else max(1, p$n - 2 - 2 * p$B)
  singular <- lme4::isSingular(m)
  nuT <- nuF <- NA_real_
  if (!singular) {
    ri <- ind_reml_info(p$y, p$X, p$Vl, ph)
    A <- solve(ri$info)
    gT <- c(s2_0 = 1, s01 = 2 * t0, s2_1 = t0^2, s2e = 1)[names(ph)]
    nuT <- ind_satt(VT, gT, A)
    nuF <- ind_satt(VF, ind_vf_grad(x0, p$X, p$Vl, ri), A)
  }
  df <- if (is.finite(nuT) && nuT >= 1) nuT else cont
  q <- if (sides == "two.sided") stats::qt(1 - (1 - level) / 2, df) else stats::qt(level, df)
  hw <- q * sqrt(VF + VT)
  list(estimate = mu, lower = if (sides == "upper") -Inf else mu - hw,
       upper = if (sides == "lower") Inf else mu + hw, df = df, nuT = nuT, nuF = nuF,
       VF = VF, VG = VG, VT = VT, singular = singular, containment = cont)
}

## ---- Francq EMS/MLS tolerance interval (ems-mls) -----------------------------------
## Francq, Lin & Hoyer (2019, Eq. 26) on the one-way EMS decomposition (their
## Section 5.3: n0 = (N - sum n_i^2 / N) / (A - 1) for unbalanced groups):
##   EMS = (s2e + n0 s2a, s2e), k = (1 / n0, 1 - 1 / n0), df = the stratum df,
##   sigma2_T = sum k EMS, Graybill-Wang excess = sqrt(sum H_j^2 k_j^2 EMS_j^2),
##   H_j = df_j / qchisq(1 - gamma, df_j) - 1;
## two-sided: x0'b +/- z_{(1+P)/2} sqrt(V_F + sigma2_T) sqrt(1 + excess / sigma2_T);
## one-sided (the package's documented extension of Hoffman 2010):
##   x0'b -/+ (z_P sqrt(sigma2_T + excess) + z_gamma sqrt(V_F)).
## The stratum df come from ind_stratum_df() (fixed-effect adjusted ranks).
ind_stratum_df_oneway <- function(m) {
  X <- as.matrix(lme4::getME(m, "X")); f <- lme4::getME(m, "flist")[[1]]
  Z <- stats::model.matrix(~ 0 + f, data.frame(f = factor(f)))
  r0 <- ind_rank(X); r1 <- ind_rank(cbind(X, Z))
  c(top = r1 - r0, res = nrow(X) - r1)
}
ind_ems_ti <- function(m, x0, P, conf, sides = "two.sided") {
  f <- lme4::getME(m, "flist")[[1]]
  ni <- as.numeric(table(f)); N <- sum(ni); A <- length(ni)
  n0 <- (N - sum(ni^2) / N) / (A - 1)
  vc <- as.data.frame(lme4::VarCorr(m))
  s2a <- vc$vcov[vc$grp != "Residual"]; s2e <- vc$vcov[vc$grp == "Residual"]
  ms <- c(s2e + n0 * s2a, s2e); k <- c(1 / n0, 1 - 1 / n0)
  dfj <- unname(ind_stratum_df_oneway(m))
  s2T <- sum(k * ms)
  H <- dfj / stats::qchisq(1 - conf, dfj) - 1
  ex <- sqrt(sum(H^2 * k^2 * ms^2))
  mu <- sum(x0 * lme4::fixef(m))
  VF <- as.numeric(t(x0) %*% as.matrix(stats::vcov(m)) %*% x0)
  hw <- if (sides == "two.sided") {
    stats::qnorm((1 + P) / 2) * sqrt(VF + s2T) * sqrt(1 + ex / s2T)
  } else stats::qnorm(P) * sqrt(s2T + ex) + stats::qnorm(conf) * sqrt(VF)
  c(lower = if (sides == "upper") -Inf else mu - hw,
    upper = if (sides == "lower") Inf else mu + hw)
}

## ---- Montes et al. (2019, Appendix A) ANOVA/MLS tolerance interval (anova-mls) ------
## The unweighted lot-mean estimator for y = mu + beta t + a_i + e (Hoffman &
## Kringle 2005 with the fixed slope; Montes, Burdick & Leblond 2019):
##   beta = pooled within-lot slope S_ty / S_tt, I lots, N observations,
##   S2_L = sum_i (ybar_i - ybar* + beta (tbar* - tbar_i))^2 / (I - 1),
##   S2_E = (S_yy - S_ty^2 / S_tt) / (N - I - 1), J_H = I / sum(1 / J_i),
##   Vhat_Y = S2_L + (1 - 1 / J_H) S2_E,
##   U = Vhat_Y + sqrt(C1^2 S2_L^2 + C2^2 (1 - 1/J_H)^2 S2_E^2),
##   C1 = s / qchisq(1 - gamma, s) - 1 (s = I - 1), C2 likewise (r = N - I - 1),
##   Yhat = ybar* + beta (t0 - tbar*), V(Yhat) = S2_L / I + S2_E (t0 - tbar*)^2 / S_tt,
##   n_E = Vhat_Y / V(Yhat);
## two-sided: Yhat +/- z_{(1+P)/2} sqrt(1 + 1/n_E) sqrt(U);
## one-sided (Hoffman 2010; Montes et al. 2019, Eqs. 2-3, 6-7):
##   Yhat -/+ (z_P sqrt(U) + z_gamma sqrt(V(Yhat))).
ind_montes_ti <- function(y, time, lot, t0, P, conf, sides = "two.sided") {
  lot <- factor(lot); I <- nlevels(lot); N <- length(y); Ji <- as.numeric(table(lot))
  yb <- as.numeric(tapply(y, lot, mean)); tb <- as.numeric(tapply(time, lot, mean))
  yc <- y - yb[as.integer(lot)]; tc <- time - tb[as.integer(lot)]
  Stt <- sum(tc^2); Sty <- sum(tc * yc); beta <- Sty / Stt
  ys <- mean(yb); ts <- mean(tb)
  S2L <- sum((yb - ys + beta * (ts - tb))^2) / (I - 1)
  r <- N - I - 1; s <- I - 1
  S2E <- (sum(yc^2) - Sty^2 / Stt) / r
  JH <- I / sum(1 / Ji)
  VY <- S2L + (1 - 1 / JH) * S2E
  C1 <- s / stats::qchisq(1 - conf, s) - 1; C2 <- r / stats::qchisq(1 - conf, r) - 1
  U <- VY + sqrt(C1^2 * S2L^2 + C2^2 * (1 - 1 / JH)^2 * S2E^2)
  Yh <- ys + beta * (t0 - ts)
  VYh <- S2L / I + S2E * (t0 - ts)^2 / Stt
  nE <- VY / VYh
  hw <- if (sides == "two.sided") stats::qnorm((1 + P) / 2) * sqrt(1 + 1 / nE) * sqrt(U) else
    stats::qnorm(P) * sqrt(U) + stats::qnorm(conf) * sqrt(VYh)
  c(lower = if (sides == "upper") -Inf else Yh - hw,
    upper = if (sides == "lower") Inf else Yh + hw, nE = nE, U = U)
}

## ---- GPQ generalized prediction interval for a new lot's mean ----------------------
## Oliva-Aviles & Hauser (2025, Technometrics 67(2), Eqs. 3-5, Steps 1-3) pivots
## for y_kj = (eta1 + a_k1) + (eta2 + a_k2) t_kj + e_kj, with the generalized
## prediction step of Lin & Liao (2006), as given in Krishnamoorthy & Mathew
## (2009, Section 12.2.2, eq. 12.2.11; Section 12.2.4, eq. 12.2.15), with an
## independent N(0, 1) draw Z_new:
##   per lot k: OLS line on (1, t), its fitted value NY_k at t0 and leverage
##   a_k = z0' (Z_k'Z_k)^-1 z0; SSE = the pooled within-lot residual SS on
##   n - 2K df; R_s2e = SSE / U, U ~ chi2(n - 2K);
##   R_tau2 solves NY' L (tau2 I + R_s2e L' D_a L)^-1 L' NY = Q, Q ~ chi2(K - 1)
##   (L an orthonormal basis of the complement of 1_K), clamped at
##   -min(a_k) R_s2e when no root exceeds it;
##   G = diag(R_tau2 + R_s2e a_k): R_mu = 1'G^-1 NY / 1'G^-1 1 - Z / sqrt(1'G^-1 1);
##   R_new = R_mu + Z_new sqrt(max(0, R_tau2)), Z, Z_new ~ N(0, 1);
## the limits are quantiles of R_new (type 7). The pivot draws are passed in
## (`U`, `Q`, `Z`, `Znew`), so the caller decides the stream. The root is
## found by stats::uniroot() per draw (the package uses a vectorized
## bisection on an eigen-decomposition).
ind_gpq_ngm <- function(y, time, lot, t0, U, Q, Z, Znew, level = 0.95,
                        sides = "two.sided") {
  lot <- factor(lot); K <- nlevels(lot); n <- length(y)
  z0 <- c(1, t0); NY <- a <- numeric(K); sse <- 0
  for (k in seq_len(K)) {
    i <- lot == levels(lot)[k]
    Zk <- cbind(1, time[i]); fk <- stats::lm.fit(Zk, y[i])
    sse <- sse + sum(fk$residuals^2)
    NY[k] <- sum(z0 * fk$coefficients)
    a[k] <- as.numeric(t(z0) %*% solve(crossprod(Zk)) %*% z0)
  }
  L <- qr.Q(qr(cbind(1, diag(K)[, -K])))[, -1, drop = FALSE]   # complement of 1_K
  ## Q(tau2) = sum_i w_i^2 / (tau2 + lambda_i s2e), lambda the eigenvalues of
  ## L' diag(a) L and w the coordinates of L'NY in its eigenvectors (Eq. 5)
  eB <- eigen(crossprod(L, a * L), symmetric = TRUE)
  lam <- pmax(eB$values, 0); w2 <- as.numeric(crossprod(eB$vectors, crossprod(L, NY)))^2
  Rs2e <- sse / U
  qfun <- function(tau2, s2e) sum(w2 / (tau2 + lam * s2e))
  lo_b <- -min(a) * Rs2e
  Rtau2 <- vapply(seq_along(U), function(j) {
    lo <- lo_b[j] + 1e-9 * max(Rs2e[j], 1)
    if (qfun(lo, Rs2e[j]) <= Q[j]) return(lo_b[j])          # no root: clamp
    hi <- lo + 1
    while (qfun(hi, Rs2e[j]) > Q[j]) hi <- lo + 2 * (hi - lo)
    stats::uniroot(function(x) qfun(x, Rs2e[j]) - Q[j], c(lo, hi), tol = 1e-13)$root
  }, numeric(1))
  g <- outer(Rtau2, rep(1, K)) + outer(Rs2e, a)
  den <- rowSums(1 / g); num <- as.numeric((1 / g) %*% NY)
  Rmu <- num / den - Z / sqrt(den)
  Rnew <- Rmu + Znew * sqrt(pmax(0, Rtau2))
  al <- 1 - level
  q <- function(p) stats::quantile(Rnew, p, names = FALSE, type = 7)
  lim <- switch(sides, two.sided = c(q(al / 2), q(1 - al / 2)),
                lower = c(q(al), Inf), upper = c(-Inf, q(1 - al)))
  list(lower = lim[1], upper = lim[2], Rnew = Rnew, estimate = stats::median(Rmu))
}

## ---- GPQ tolerance interval (random slope; random intercept, q >= 0) ----------------
## Design pieces of Oliva-Aviles & Hauser (2025) at one evaluation point: the
## K-vector NY = S (W'W)^-1 W'y, the K x K matrix C = S (W'W)^-1 S', the
## residual SS and its df.
##   random slope (their Sec. 3): per-lot OLS lines on (1, t); NY_k the fitted
##     value at t0, C = diag(a_k), a_k = z0'(Z_k'Z_k)^-1 z0; df n - 2K;
##   random intercept (their Secs. 4.1, 4.3), X0 the fixed-effect columns other
##     than the intercept (q of them), centred within lots (X0c, yc):
##     eta = (X0c'X0c)^-1 X0c'yc, NY_k = ybar_k + (x0 - xbar_k)'eta,
##     C = diag(1 / n_k) + D (X0c'X0c)^-1 D', D_k = (x0 - xbar_k)'; df n - q - K.
ind_gpq_design_rs <- function(y, time, lot, t0) {
  lot <- factor(lot); K <- nlevels(lot); z0 <- c(1, t0)
  NY <- a <- numeric(K); sse <- 0
  for (k in seq_len(K)) {
    i <- lot == levels(lot)[k]; Zk <- cbind(1, time[i]); fk <- stats::lm.fit(Zk, y[i])
    sse <- sse + sum(fk$residuals^2); NY[k] <- sum(z0 * fk$coefficients)
    a[k] <- as.numeric(t(z0) %*% solve(crossprod(Zk)) %*% z0)
  }
  list(NY = NY, C = diag(a, K), sse = sse, df = length(y) - 2 * K, K = K)
}
ind_gpq_design_ri <- function(y, X0, lot, x0) {
  lot <- factor(lot); K <- nlevels(lot); X0 <- as.matrix(X0); q <- ncol(X0)
  nk <- as.numeric(table(lot)); yb <- as.numeric(tapply(y, lot, mean))
  yc <- y - yb[as.integer(lot)]
  if (q == 0) return(list(NY = yb, C = diag(1 / nk, K), sse = sum(yc^2),
                          df = length(y) - K, K = K))
  xb <- apply(X0, 2, function(v) as.numeric(tapply(v, lot, mean)))
  xb <- matrix(xb, K, q)
  Xc <- X0 - xb[as.integer(lot), , drop = FALSE]
  f <- stats::lm.fit(Xc, yc)
  D <- matrix(x0, K, q, byrow = TRUE) - xb
  list(NY = yb + as.numeric(D %*% f$coefficients),
       C = diag(1 / nk, K) + D %*% solve(crossprod(Xc)) %*% t(D),
       sse = sum(f$residuals^2), df = length(y) - q - K, K = K)
}
## The GPQ draws on design pieces `ds` and pivot draws U ~ chi2(df), Q ~ chi2(K - 1),
## Z ~ N(0, 1) (their Steps 1-3): R_s2e = SSE / U; R_tau2 solves
## sum_i w_i^2 / (tau2 + lambda_i R_s2e) = Q (lambda, w from L'CL and L'NY; the
## root by uniroot() per draw; clamped at -phi_min R_s2e, phi_min the smallest
## eigenvalue of C, when no root exceeds it); with G = tau2 I + R_s2e C,
## R_theta = 1'G^-1 NY / 1'G^-1 1 - Z / sqrt(1'G^-1 1) (at the clamp the
## right-hand limit: the centre v_1 / u_1 of the vanishing eigen-direction,
## variance 0).
ind_gpq_draws <- function(ds, U, Q, Z) {
  K <- ds$K
  L <- qr.Q(qr(cbind(1, diag(K)[, -K])))[, -1, drop = FALSE]
  eB <- eigen(crossprod(L, ds$C %*% L), symmetric = TRUE)
  lam <- pmax(eB$values, 0); w2 <- as.numeric(crossprod(eB$vectors, crossprod(L, ds$NY)))^2
  eC <- eigen(ds$C, symmetric = TRUE); phi <- pmax(eC$values, 0)
  u <- as.numeric(crossprod(eC$vectors, rep(1, K))); v <- as.numeric(crossprod(eC$vectors, ds$NY))
  Rs2e <- ds$sse / U
  qfun <- function(t2, s2e) sum(w2 / (t2 + lam * s2e))
  out <- t(vapply(seq_along(U), function(j) {
    lo_b <- -min(phi) * Rs2e[j]
    lo <- lo_b + 1e-9 * max(Rs2e[j], 1)
    if (qfun(lo, Rs2e[j]) <= Q[j]) {
      jm <- which.min(phi)
      return(c(lo_b, v[jm] / u[jm], 0))
    }
    hi <- lo + 1
    while (qfun(hi, Rs2e[j]) > Q[j]) hi <- lo + 2 * (hi - lo)
    t2 <- stats::uniroot(function(x) qfun(x, Rs2e[j]) - Q[j], c(lo, hi), tol = 1e-13)$root
    g <- t2 + Rs2e[j] * phi
    den <- sum(u^2 / g)
    c(t2, sum(u * v / g) / den, 1 / den)
  }, numeric(3)))
  list(Rtau2 = out[, 1], Rtheta = out[, 2] - Z * sqrt(out[, 3]), Rs2_theta = out[, 3],
       Rs2e = Rs2e)
}
## The tolerance limits from the draws (Liao, Lin & Iyer 2005; Oliva-Aviles &
## Hauser 2025): content variance v = max(0, R_tau2 + c R_s2e);
##   "approx" two-sided: T +/- z_{(1+P)/2} q_gamma(sqrt(v + R_s2_theta)), T = median(R_theta);
##   "content" two-sided: T +/- q_gamma(h), h solving
##     Phi((T + h - R_theta) / sqrt(v)) - Phi((T - h - R_theta) / sqrt(v)) = P
##     per draw (uniroot; h = |T - R_theta| when v = 0);
##   one-sided: q_{1-gamma}(R_theta - z_P sqrt(v)) (lower), q_gamma(R_theta + z_P sqrt(v)) (upper).
ind_gpq_limits <- function(dr, P, gamma, c_resid, sides = "two.sided", two_sided = "approx") {
  q <- function(x, p) stats::quantile(x, p, names = FALSE, type = 7)
  v <- pmax(0, dr$Rtau2 + c_resid * dr$Rs2e)
  if (sides == "lower") return(c(q(dr$Rtheta - stats::qnorm(P) * sqrt(v), 1 - gamma), Inf))
  if (sides == "upper") return(c(-Inf, q(dr$Rtheta + stats::qnorm(P) * sqrt(v), gamma)))
  T <- stats::median(dr$Rtheta)
  if (two_sided == "approx") {
    h <- stats::qnorm((1 + P) / 2) * q(sqrt(v + dr$Rs2_theta), gamma)
  } else {
    hk <- vapply(seq_along(v), function(j) {
      d <- abs(T - dr$Rtheta[j])
      if (v[j] <= 0) return(d)
      s <- sqrt(v[j]); z <- stats::qnorm((1 + P) / 2)
      if (d == 0) return(z * s)
      f <- function(h) stats::pnorm((T + h - dr$Rtheta[j]) / s) -
        stats::pnorm((T - h - dr$Rtheta[j]) / s) - P
      stats::uniroot(f, c(z * s, d + z * s), tol = 1e-13)$root
    }, numeric(1))
    h <- q(hk, gamma)
  }
  c(T - h, T + h)
}
