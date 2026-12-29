# =============================================================================
# Slope-engine extraction layer: the path that builds a populated
# vfun_components from a fitted random-slope (or fixed-slope) lmer model.
#
# This is the SLOPE-side counterpart to vc-extract.R: an extraction layer, so it
# may touch lme4 / Matrix / numDeriv (not a method-pure constructor). It is a
# SEPARATE path -- it does not call, modify, or route through vc_extract(), and
# the EMS random-slope stop() there is left untouched.
#
# Ported from the Montes/GPQ source (parse / vccov / df / intervals),
# adapted to populate vfun_components. The slope engine keeps its OWN
# singular/boundary handling and its OWN Satterthwaite->containment df fallback;
# these are NOT unified with the EMS-side guards in vc-extract.R.
#
# Safeguards preserved verbatim in behavior:
#   (1) the reml_nll non-PD-Sigma / failed-Cholesky sentinel (returns 1e10 so
#       the numerical Hessian stays well-defined);
#   (2) isSingular + near-boundary detection;
#   (3) the Satterthwaite -> containment df fallback on degenerate df.
# =============================================================================

## ---- V_G(t0) value and gradient w.r.t. phi (port of .value_VG / .grad_VG) ----
.vfun_value_VG <- function(type, phi, t0) {
  switch(type,
    M1  = phi[["s2_0"]],
    M2c = phi[["s2_0"]] + 2 * t0 * phi[["s01"]] + t0^2 * phi[["s2_1"]],
    M2i = phi[["s2_0"]] + t0^2 * phi[["s2_1"]])
}
.vfun_grad_VG <- function(type, t0) {
  switch(type,
    M1  = c(s2_0 = 1, s2e = 0),
    M2c = c(s2_0 = 1, s01 = 2 * t0, s2_1 = t0^2, s2e = 0),
    M2i = c(s2_0 = 1, s2_1 = t0^2, s2e = 0))
}
.vfun_grad_VT <- function(type, t0) {
  g <- .vfun_grad_VG(type, t0); g[["s2e"]] <- 1; g
}

## ---- df helpers (port of df.R) ----------------------------------------------
## generalized Satterthwaite df for a scalar variance v = f(phi)
.vfun_df_satterthwaite <- function(value, grad_vec, vc_cov) {
  if (is.null(vc_cov)) return(NA_real_)
  varv <- as.numeric(t(grad_vec) %*% vc_cov %*% grad_vec)
  if (!is.finite(varv) || varv <= 0) return(NA_real_)
  nu <- 2 * value^2 / varv
  if (!is.finite(nu) || nu <= 0) return(NA_real_)
  nu
}
.vfun_df_between  <- function(parsed) max(1, parsed$B - parsed$k_re)
.vfun_df_residual <- function(parsed) max(1, parsed$n - parsed$p - parsed$B * parsed$k_re)
.vfun_df_containment <- function(parsed, w_between) {
  if (w_between >= 0.5) .vfun_df_between(parsed) else .vfun_df_residual(parsed)
}

## Near-boundary predicate: a random-effect VARIANCE (s2_0, s2_1) is
## small-but-positive relative to the total variance, every term on the scale
## of the response. The slope variance s2_1 (y^2 per squared time unit) enters
## as its contribution s2_1 * time_var to the response variance over the
## design, time_var = the (population) variance of the observed time values
## (time^2): the comparison is then unit-free, unchanged by y -> a y (every
## term scales by a^2) and by t -> c t (s2_1 by 1 / c^2, time_var by c^2).
## Before 1.0.0 s2_1 was compared raw, so the flag depended on the time units.
## Variances only, never the signed s01. Pure function of (phi, boundary_tol,
## time_var) so it is testable without a fit; time_var is unused on M1 (no s2_1).
.vfun_is_boundary <- function(phi, boundary_tol, time_var) {
  v <- phi[grep("^s2", names(phi))]
  if ("s2_1" %in% names(v)) v[["s2_1"]] <- v[["s2_1"]] * time_var
  total <- sum(v)
  any(v[setdiff(names(v), "s2e")] < boundary_tol * total)
}

## ---- model parse: classify + Sigma/V/REML-NLL closures  --
.vfun_parse <- function(model) {
  if (!inherits(model, "merMod"))
    .abort("`model` must be a linear mixed model fitted with lme4::lmer().",
           class = "reintervals_error_input")

  cnms <- lme4::getME(model, "cnms")
  gnames <- names(cnms)
  if (length(unique(gnames)) != 1L)
    .abort("Intervals for a random-slope model need a single grouping factor. This model has ",
           "several: ", paste(unique(gnames), collapse = ", "), ". No interval is returned.",
           class = "reintervals_error_unsupported")
  group_name <- unique(gnames)

  re_terms <- unlist(cnms, use.names = FALSE)
  has_slope <- length(re_terms) >= 2L
  n_terms   <- length(cnms)

  slope_name <- setdiff(re_terms, "(Intercept)")
  if (has_slope && length(slope_name) != 1L)
    .abort("Intervals for a random-slope model accept one random slope. This model has ",
           "several: ", paste(slope_name, collapse = ", "), ". No interval is returned.",
           class = "reintervals_error_unsupported")

  if (!has_slope) {
    type <- "M1"; time_name <- NA_character_
  } else if (n_terms == 1L) {
    type <- "M2c"; time_name <- slope_name
  } else {
    type <- "M2i"; time_name <- slope_name
  }

  fe <- lme4::fixef(model)
  fe_names <- names(fe)
  if (!("(Intercept)" %in% fe_names))
    .abort("Intervals for a random-slope model need a fixed intercept. Refit the model with ",
           "an intercept.",
           class = "reintervals_error_unsupported")
  if (has_slope && !(time_name %in% fe_names))
    .abort("The random-slope variable '", time_name, "' must also be a fixed effect. Refit ",
           "with '", time_name, "' in the fixed part of the model.",
           class = "reintervals_error_unsupported")
  fe_time <- setdiff(fe_names, "(Intercept)")
  if (length(fe_time) != 1L)
    .abort("Intervals for a random-slope model need a fixed part with an intercept and one ",
           "time covariate (~ 1 + time). This model has: ", paste(fe_names, collapse = ", "), ".",
           class = "reintervals_error_unsupported")
  if (is.na(time_name)) time_name <- fe_time

  mf <- stats::model.frame(model)
  g  <- factor(mf[[group_name]])
  tt <- as.numeric(mf[[time_name]])
  y  <- as.numeric(lme4::getME(model, "y"))
  X  <- lme4::getME(model, "X")
  X  <- X[, c("(Intercept)", fe_time), drop = FALSE]
  n  <- length(y); p <- ncol(X)
  B  <- nlevels(g); lev <- as.integer(g)
  k_re <- if (has_slope) 2L else 1L

  ## rebuild Z with ordering [lvl1:(int,slope), lvl2:(int,slope), ...]
  if (!has_slope) {
    Z <- Matrix::sparseMatrix(i = seq_len(n), j = lev, x = 1, dims = c(n, B))
  } else {
    Zi <- Matrix::sparseMatrix(i = seq_len(n), j = 2L * lev - 1L, x = 1,  dims = c(n, 2L * B))
    Zs <- Matrix::sparseMatrix(i = seq_len(n), j = 2L * lev,      x = tt, dims = c(n, 2L * B))
    Z  <- Zi + Zs
  }

  ## fitted variance components from theta + sigma
  theta <- unname(lme4::getME(model, "theta"))
  s2e   <- unname(stats::sigma(model)^2)
  if (type == "M1") {
    s2_0 <- s2e * theta[1]^2
    phi  <- c(s2_0 = s2_0, s2e = s2e)
  } else if (type == "M2c") {
    th <- theta[1:3]
    L  <- matrix(c(th[1], th[2], 0, th[3]), 2, 2)
    Sig <- s2e * (L %*% t(L))
    phi  <- c(s2_0 = Sig[1, 1], s01 = Sig[1, 2], s2_1 = Sig[2, 2], s2e = s2e)
  } else { # M2i
    th <- theta[1:2]
    phi  <- c(s2_0 = s2e * th[1]^2, s2_1 = s2e * th[2]^2, s2e = s2e)
  }

  make_Sigma <- function(phi) {
    switch(type,
      M1  = matrix(phi[["s2_0"]], 1, 1),
      M2c = matrix(c(phi[["s2_0"]], phi[["s01"]], phi[["s01"]], phi[["s2_1"]]), 2, 2),
      M2i = matrix(c(phi[["s2_0"]], 0, 0, phi[["s2_1"]]), 2, 2))
  }

  In <- diag(n)
  IB <- Matrix::Diagonal(B)
  make_V <- function(phi) {
    Sig <- make_Sigma(phi)
    s2e <- phi[["s2e"]]
    if (type == "M1") {
      Vr <- phi[["s2_0"]] * (Z %*% Matrix::t(Z))
    } else {
      Gfull <- Matrix::kronecker(IB, Matrix::Matrix(Sig))
      Vr <- Z %*% Gfull %*% Matrix::t(Z)
    }
    as.matrix(Vr) + s2e * In
  }

  ## REML negative log-likelihood as a function of phi.
  ## SAFEGUARD (1): returns the 1e10 sentinel on non-positive s2e, non-PD Sigma,
  ## or any failed Cholesky, so numDeriv::hessian() stays well-defined.
  reml_nll <- function(phi) {
    Sig <- make_Sigma(phi)
    if (phi[["s2e"]] <= 0) return(1e10)
    if (length(Sig) > 1 && min(eigen(Sig, symmetric = TRUE, only.values = TRUE)$values) <= 0)
      return(1e10)
    V <- tryCatch(make_V(phi), error = function(e) NULL)
    if (is.null(V)) return(1e10)
    Vc <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(Vc)) return(1e10)
    Vinv     <- chol2inv(Vc)
    XtVinvX  <- t(X) %*% Vinv %*% X
    Xc       <- tryCatch(chol(XtVinvX), error = function(e) NULL)
    if (is.null(Xc)) return(1e10)
    beta <- solve(XtVinvX, t(X) %*% (Vinv %*% y))
    r    <- y - X %*% beta
    quad <- as.numeric(t(r) %*% Vinv %*% r)
    logdetV <- 2 * sum(log(diag(Vc)))
    logdetP <- 2 * sum(log(diag(Xc)))
    0.5 * ((n - p) * log(2 * pi) + logdetV + logdetP + quad)
  }

  ## value-of-V_F as a function of phi (for the mean-line Satterthwaite df)
  vF_fun <- function(phi, x0) {
    V <- make_V(phi); Vc <- chol(V); Vinv <- chol2inv(Vc)
    Vbeta <- solve(t(X) %*% Vinv %*% X)
    as.numeric(t(x0) %*% Vbeta %*% x0)
  }

  list(
    model = model, type = type,
    group_name = group_name, time_name = time_name, fe_time = fe_time,
    y = y, X = X, Z = Z, n = n, p = p, B = B, k_re = k_re, has_slope = has_slope,
    fixef = fe, vcov_beta = as.matrix(stats::vcov(model)),
    ## variance of the observed times (time^2), the scale of the slope
    ## variance in the near-boundary flag (.vfun_is_boundary)
    time_var = mean((tt - mean(tt))^2),
    phi = phi, s2e = s2e,
    make_Sigma = make_Sigma, make_V = make_V, reml_nll = reml_nll, vF_fun = vF_fun
  )
}

## ---- Cov(phi) via inverse observed information  ---------
## SAFEGUARD (2): cov is NULL on a singular fit (no Hessian is computed; see
## SINGULAR FITS below), and when the Hessian fails, cannot be inverted, or its
## inverse is not a valid covariance (.is_pd_cov: symmetric positive definite,
## every eigenvalue > 1e-8 * the largest |eigenvalue|). An indefinite inverse
## Hessian makes the Satterthwaite df arbitrarily large (anti-conservative), so
## a NULL cov sends every df to the containment fallback and the random-slope
## TI to GPQ. `boundary` flags a small-but-positive component.
##
## RETRY (sentinel contamination). numDeriv::hessian()'s default first
## Richardson step is 10% of each parameter (d = 0.1). On a correlated (M2c)
## fit with |rho| above about 0.86-0.91 that step on s01 (or on s2_0 / s2_1)
## leaves the PD cone of Sigma, reml_nll returns its 1e10 sentinel, and the
## finite differences are corrupted (paired Hessian eigenvalues of +/-1e11 to
## 1e16), so cov was NULL on interior, non-singular fits. Only when the default
## Hessian gives no valid cov, the Hessian is recomputed with d = 1e-3, and the
## retry is accepted only if NO evaluation hit the sentinel, every entry is
## finite, solve() succeeds and the inverse passes .is_pd_cov(). The default
## computation is unchanged (a global smaller step moves the sleepstudy pins).
## Both Hessians are taken in the standardized parameters phi / s (.nd_deriv),
## so the steps (10% and 0.1%) are relative to the unit-free psi. On a fit with
## some |psi_j| < 1.78e-5 the accepted covariance must also pass the half-step
## stability guard at the t0 values `guard_t0` (.nd_unstable_psi): otherwise
## the route is "unavailable" with reason "unstable numerical Hessian".
## vc_cov_route: "default", "retry-d1e-3" or "unavailable" (cov NULL).
## reason (vc_cov_reason): NA when a covariance was obtained, else "singular
## fit", "singularity check failed; treated as singular", "sentinel" (the
## default Hessian gave no valid covariance and the d = 1e-3 retry also left the
## valid region), "unstable numerical Hessian" (the half-step guard rejected
## the covariance, or, on a fit with some |psi_j| < 1.78e-5, the Hessian gave
## no valid covariance), or "Hessian not PD or not invertible" (also a Hessian
## that could not be evaluated; fits with every |psi_j| >= 1.78e-5).
##
## SINGULAR FITS (the same rule as .theta_cov on the random-intercept path): when
## lme4::isSingular() is TRUE, or the check failed (.singular_status: NA, read as
## singular), no Hessian is computed and cov is NULL. On a singular fit the REML
## optimum is on the boundary of the parameter space (a variance at, or within
## lme4's tolerance of, 0), so the inverse observed information is not a
## covariance of the estimates: their sampling distribution is not the local
## quadratic approximation, and whether numDeriv returns a PD matrix there
## depends only on whether its steps happen to stay inside the valid region.
.vfun_vc_cov <- function(parsed, boundary_tol = 1e-4, guard_t0 = NULL) {
  phi <- parsed$phi
  boundary <- .vfun_is_boundary(phi, boundary_tol, parsed$time_var)  # unit-free (see helper)
  singular <- .is_singular(parsed$model)            # NA when the check failed
  if (!isFALSE(singular)) {
    return(list(cov = NULL, phi = phi, boundary = boundary, ok = FALSE,
                vc_cov_route = "unavailable",
                reason = if (is.na(singular))
                  "lme4::isSingular() failed, so the fit is treated as singular"
                else "singular fit: a variance component is estimated as zero"))
  }

  cov_from <- function(H) {
    if (is.null(H) || !all(is.finite(H))) return(NULL)
    cv <- tryCatch(solve(H), error = function(e) NULL)
    if (.is_pd_cov(cv)) cv else NULL
  }
  s <- .nd_scale(phi)    # residual variance: derivatives in phi / s (.nd_deriv)
  ## Hessian at step d; `hit` records any evaluation that returned the sentinel
  hess <- function(d) {
    hit <- FALSE
    f <- function(p) {
      v <- parsed$reml_nll(p)
      if (!is.finite(v) || v >= 1e10) hit <<- TRUE
      v
    }
    H <- tryCatch(.nd_deriv("hessian", f, phi, s, method.args = list(d = d)),
                  error = function(e) NULL)
    list(H = H, hit = hit)
  }
  d <- 0.1                                   # numDeriv's default first step
  cov <- cov_from(hess(d)$H)
  route <- "default"
  reason <- NA_character_
  if (is.null(cov)) {
    d <- 1e-3
    h2 <- hess(d)
    cov <- if (h2$hit) NULL else cov_from(h2$H)
    route <- if (is.null(cov)) "unavailable" else "retry-d1e-3"
    ## a not-PD (or non-invertible, or failed) Hessian on a near-boundary fit
    ## is reported as "unstable numerical Hessian": there, which of the two
    ## failures occurs depends on round-off-level differences in the optimum
    ## (the same rule as .theta_cov)
    if (is.null(cov))
      reason <- if (h2$hit) "the likelihood could not be evaluated near the estimates"
                else if (.nd_unstable_psi(phi, s))
                  "the uncertainty of the variance components could not be computed reliably"
                else "the uncertainty of the variance components could not be computed"
  }
  ## half-step stability guard (.nd_unstable_psi): the Satterthwaite F, T, G
  ## dfs at every guard_t0 from the step-d and step-d/2 Hessians must agree to
  ## 1e-3 relative (the d/2 Hessian under the same acceptance rule as its route:
  ## no sentinel hit on the retry)
  if (!is.null(cov) && .nd_unstable_psi(phi, s)) {
    h3 <- hess(d / 2)
    cov2 <- if (route == "retry-d1e-3" && h3$hit) NULL else cov_from(h3$H)
    t0s <- if (is.null(guard_t0)) numeric(0) else guard_t0
    dfs_of <- function(cv) unlist(lapply(t0s, function(t0) .vfun_sat_dfs(parsed, cv, t0)))
    if (is.null(cov2) || !.df_stable(dfs_of(cov), dfs_of(cov2))) {
      cov <- NULL; route <- "unavailable"
      reason <- "the uncertainty of the variance components could not be computed reliably"
    }
  }

  list(cov = cov, phi = phi, boundary = boundary, ok = !is.null(cov),
       vc_cov_route = route, reason = reason)
}

## The Satterthwaite F, T, G dfs at t0 for covariance `cov` (before any
## containment fallback; NA where not formed), as vfun_extract() builds them.
## Used by the half-step stability guard.
.vfun_sat_dfs <- function(parsed, cov, t0) {
  phi <- parsed$phi; type <- parsed$type
  x0 <- stats::setNames(c(1, t0), c("(Intercept)", parsed$fe_time))
  V_F <- as.numeric(t(x0) %*% parsed$vcov_beta %*% x0)
  V_G <- max(0, .vfun_value_VG(type, phi, t0))
  gF <- tryCatch(.nd_deriv("grad", function(p) parsed$vF_fun(p, x0), phi,
                           .nd_scale(phi)), error = function(e) NULL)
  c(F = if (is.null(gF)) NA_real_ else .vfun_df_satterthwaite(V_F, gF, cov),
    T = .vfun_df_satterthwaite(V_G + parsed$s2e, .vfun_grad_VT(type, t0)[names(phi)], cov),
    G = .vfun_df_satterthwaite(V_G, .vfun_grad_VG(type, t0)[names(phi)], cov))
}

#' Build a `vfun_components` from a fitted slope (or fixed-slope) lmer model
#'
#' The slope-engine extraction path: it parses a fitted `merMod` stability model
#' (random intercept + fixed slope, correlated random slope, or independent
#' random slope; see [reintervals-models]), reconstructs `Cov(phi)` from the
#' observed information (the numerical Hessian of the REML negative
#' log-likelihood on the variance-component scale, with beta at its GLS value),
#' evaluates the time-quadratic between-batch variance
#' `V_G(t0) = z0' Sigma z0` and the Satterthwaite/containment degrees of freedom
#' at a single time point `t0`, and returns a populated, validated
#' `vfun_components`.
#'
#' This is a separate path from `vc_extract()` (the EMS engine): it does not
#' route through it and does not relax its random-slope `stop()`. The slope
#' engine keeps its own Satterthwaite -> containment df fallback. Its singular
#' rule is the EMS path's: on a singular fit (or a failed singularity check) no
#' Hessian is computed, `cov` is `NULL` and every Satterthwaite df falls back to
#' containment; `boundary` stays an advisory flag.
#'
#' @param model A fitted `lme4::lmer` stability model with one grouping factor
#'   and fixed part `~ 1 + time`: `y ~ time + (1 | g)` (random intercept + fixed
#'   slope), `y ~ time + (1 + time | g)` (correlated random slope), or
#'   `y ~ time + (1 | g) + (0 + time | g)` (independent random slope).
#' @param t0 A single time point at which to evaluate the payload.
#' @param df_method `"satterthwaite"` (default; generalized Satterthwaite with a
#'   containment fallback when that df is non-finite or below 1) or
#'   `"containment"` (integer df).
#' @param boundary_tol A component is flagged near-boundary if below this
#'   fraction of the total variance, each term on the response scale (the slope
#'   variance times the variance of the observed times). Default `1e-4`.
#' @param guard_t0 The time points of the calling verb, at which the half-step
#'   stability guard of `Cov(phi)` compares the F, T and G dfs (default `t0`).
#'
#' @return A `vfun_components` object at `t0`, with `attr(., "df_fallback")`, a
#'   logical vector over `F`, `T`, `G` that is `TRUE` where the Satterthwaite df
#'   was unavailable and the containment df was used (`NA` when
#'   `df_method = "containment"`), and `attr(., "vc_cov_route")` /
#'   `attr(., "vc_cov_reason")` (how `Cov(phi)` was obtained, and why it is
#'   unavailable: `NA` when it was obtained). It carries what the random-slope CI / PI /
#'   new-group-mean intervals need (the slope tolerance interval is GPQ, which
#'   works from the raw data, not from this container).
#' @seealso `vfun_components()`, `vc_extract()` (the EMS path).
#' @examples
#' fm <- lme4::lmer(Reaction ~ Days + (1 + Days | Subject),
#'                  data = lme4::sleepstudy)
#' vfun_extract(fm, t0 = 5)
#' @noRd
vfun_extract <- function(model, t0,
                         df_method = c("satterthwaite", "containment"),
                         boundary_tol = 1e-4, guard_t0 = t0) {
  df_method <- match.arg(df_method)
  if (!is.numeric(t0) || length(t0) != 1L || !is.finite(t0))
    .abort("`t0` must be a single finite number.",
           class = "reintervals_error_input")

  parsed <- .vfun_parse(model)
  sing   <- .is_singular(model)    # NA when the check failed (not "non-singular")
  ## singular (or failed check): no Hessian, cov NULL (.vfun_vc_cov)
  vc     <- .vfun_vc_cov(parsed, boundary_tol = boundary_tol, guard_t0 = guard_t0)

  phi   <- parsed$phi; type <- parsed$type; s2e <- parsed$s2e
  beta  <- parsed$fixef; Vbeta <- parsed$vcov_beta; fe_time <- parsed$fe_time
  cov   <- vc$cov

  ## fixed-effect design row in (Intercept, time) order
  x0 <- stats::setNames(numeric(length(beta)), names(beta))
  x0[["(Intercept)"]] <- 1; x0[[fe_time]] <- t0
  x0 <- x0[c("(Intercept)", fe_time)]

  mu  <- as.numeric(crossprod(x0, beta))
  V_F <- as.numeric(t(x0) %*% Vbeta %*% x0)
  ## V_G(t0) = z0' Sigma z0 is a quadratic form; for a PD Sigma it is >= 0 at
  ## every t0, so this normally returns the raw value untouched. The floor +
  ## flag is the defensive case: a model-implied
  ## NEGATIVE V_G at this t0 (the signed-s01 quadratic dipping below 0 -- NOT
  ## singularity, which is a fit-stage condition handled upstream). Flooring to
  ## 0 returns a finite (degenerate, possibly anti-conservative) interval where
  ## carrying it raw would give NaN; the flag/warning make that t0 auditable.
  vg <- .floor_vg(.vfun_value_VG(type, phi, t0), t0)
  V_G <- vg$value
  V_T <- V_G + s2e

  ## df pieces, aligned to phi ordering, with the Satterthwaite->containment
  ## fallback (SAFEGUARD 3).
  gVG <- .vfun_grad_VG(type, t0)[names(phi)]
  gVT <- .vfun_grad_VT(type, t0)[names(phi)]
  ## NULL when the numerical gradient fails (e.g. a failed Cholesky of V at a
  ## step point): the F df then falls back to containment, reason "numerical
  ## derivative failed"
  grad_vF <- tryCatch(.nd_deriv("grad", function(p) parsed$vF_fun(p, x0), phi,
                                .nd_scale(phi)), error = function(e) NULL)

  ## Each returns c(df, fell_back, why): fell_back = 1 when the Satterthwaite df
  ## was unavailable (non-finite) or below 1 and the containment df was used (NA
  ## when containment is forced); why = 1 non-finite, 2 below 1, 3 numerical
  ## derivative failed (grad_vec NULL) (NA otherwise).
  ## Same rule as the random-intercept CI df (.ci_ddf): non-finite or < 1 ->
  ## containment.
  resolve_df <- function(value, grad_vec, w_between) {
    if (df_method == "containment")
      return(c(.vfun_df_containment(parsed, w_between), NA, NA))
    if (is.null(grad_vec)) return(c(.vfun_df_containment(parsed, w_between), 1, 3))
    d <- .vfun_df_satterthwaite(value, grad_vec, cov)
    if (is.finite(d) && d >= 1) return(c(d, 0, NA))
    c(.vfun_df_containment(parsed, w_between), 1, if (is.finite(d)) 2 else 1)
  }
  rF <- resolve_df(V_F, grad_vF, w_between = 1)
  rT <- resolve_df(V_T, gVT, w_between = if (V_T > 0) V_G / V_T else 0)
  rG <- resolve_df(V_G, gVG, w_between = 1)
  nu_F <- rF[1]; nu_T <- rT[1]; nu_G <- rG[1]

  out <- vfun_components(
    type = type, phi = phi, cov = cov,
    mean = mu, var_mean = V_F,
    V_G = V_G, V_T = V_T,
    dfs = c(F = nu_F, T = nu_T, G = nu_G),
    t0 = t0, singular = sing, boundary = isTRUE(vc$boundary)
  )
  attr(out, "vg_floored") <- vg$floored
  attr(out, "vc_cov_route") <- vc$vc_cov_route   # how Cov(phi) was obtained
  attr(out, "vc_cov_reason") <- vc$reason         # why it is unavailable (NA if obtained)
  attr(out, "df_fallback") <- c(F = rF[2] == 1, T = rT[2] == 1, G = rG[2] == 1)
  ## why each fallen-back df fell back (NA where it did not)
  why <- c("the computed value is not a finite number", "the computed value is below 1",
           "a numerical derivative failed")
  attr(out, "df_fallback_why") <- c(F = why[rF[3]], T = why[rT[3]], G = why[rG[3]])
  ## design sizes for .vfun_df_containment(), so a container whose df is later
  ## found non-finite can reuse the same containment rule (.vfun_interval)
  attr(out, "containment") <- parsed[c("B", "k_re", "n", "p")]
  out
}

## V_G floor-and-flag. raw >= -tol: pass through
## (max(0, .) absorbs round-off without flagging). raw < -tol: floor to 0 and
## flag `floored = TRUE` so the caller can warn (naming t0) and surface it on the
## result. Pure -> unit-testable without a fit. tol guards against flagging
## numerical round-off (~ -1e-15) as a genuine negative group variance.
## Reachability (provenance audit, 1.0.0): no supported fit reaches the floor.
## V_G(t0) = z0' Sigma z0 with Sigma the lme4 random-effects covariance, which
## is positive semi-definite by construction (relative Cholesky factor), and a
## sum of non-negative variances for an independent (||) fit; no step-13 or
## step-13b row (145,150,000 rows over 927 output files) carries the truncation
## warning. Kept, tested directly (test-intervals-api.R), as a guard against a
## covariance that is not positive semi-definite.
.floor_vg <- function(raw_vg, t0, tol = 1e-8) {
  if (is.finite(raw_vg) && raw_vg < -tol) {
    .warn(sprintf(paste0("The between-lot variance estimated at time %g is negative (%.3g) and was ",
                         "set to zero. The interval at this time may be too narrow."), t0, raw_vg),
          class = "reintervals_warning_truncation")
    return(list(value = 0, floored = TRUE))
  }
  list(value = max(0, raw_vg), floored = FALSE)
}
