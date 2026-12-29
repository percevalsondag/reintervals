# =============================================================================
# Extraction layer: the ONLY place reintervals touches lme4 / Matrix / numDeriv.
# Constructors (ci-mean.R, pi-newobs.R, ti-francq.R) and design adapters
# (design-*.R) stay method-pure. The wrappers (intervals_lmm / ti_lmm) reach
# lme4 ONLY through vc_extract() and the internal .fixed() helper here.
#
# .theta_cov() computes the covariance of the variance-component estimates,
# following the Francq, Lin & Hoyer (2019) observed-information construction. Do not rewrite the Hessian
# construction: it must reproduce df_PI to full precision (12.486 on the
# Section 5.2 balanced fixture).
# =============================================================================

## ---- scope guard: random intercepts only -----------------------------------
.assert_random_intercepts <- function(model) {
  vc <- as.data.frame(lme4::VarCorr(model))
  if (!all(is.na(vc$var2))) {
    .abort("Only random-intercept models are supported (no random slopes or ",
           "correlated random effects).", class = "reintervals_error_unsupported")
  }
  vc
}

.level_counts <- function(flist) vapply(flist, nlevels, numeric(1))

## Cheap variance components from VarCorr (no Hessian) -- same naming/order as
## .theta_cov. Used by the wrappers when the prediction-interval df is not
## needed (CI-only intervals_lmm; the normal-based ti_lmm).
.var_components <- function(model) {
  vc <- as.data.frame(lme4::VarCorr(model))
  zl <- lme4::getME(model, "Ztlist")
  gn <- sub("\\.\\(Intercept\\)$", "", names(zl))
  stats::setNames(vc$vcov[match(c(gn, "Residual"), vc$grp)], c(gn, "Residual"))
}

.design_of <- function(model) {
  classify_design(lme4::getME(model, "flist"), length(lme4::getME(model, "y")))
}

## Cell-count table for the unbalanced EMS synthesis (plain data for the pure
## adapters). Crossed: an A-by-B integer matrix n_ij with rows = the grp_A factor
## and cols = grp_B (orientation is load-bearing -- the synthesis is asymmetric).
## Nested: a list whose i-th element is the replicate counts of the fine levels
## within coarse level i.
.cell_counts <- function(model, desc) {
  fl <- lme4::getME(model, "flist")
  if (desc$type == "crossed") {
    tab <- table(fl[[desc$grp_A]], fl[[desc$grp_B]])
    matrix(as.integer(tab), nrow = nrow(tab))
  } else {
    tab <- table(fl[[desc$grp_alpha]], fl[[desc$grp_beta]])
    lapply(seq_len(nrow(tab)), function(i) {
      r <- as.integer(tab[i, ])
      r[r > 0]
    })
  }
}

## counts needed only for unbalanced nested/crossed (synthesis); NULL otherwise
.counts_if_unbalanced <- function(model, desc) {
  if (desc$type %in% c("nested", "crossed") && !isTRUE(desc$balanced)) {
    .cell_counts(model, desc)
  } else {
    NULL
  }
}

## lme4::isSingular() with its failure kept: list(singular, check). `singular` is
## TRUE / FALSE, or NA when isSingular() errors (then `check` is "failed:
## <message>", else NA). A failed check is never read as "not singular": every
## route that branches on singularity takes the singular branch for NA
## (!isFALSE(singular)), and .unify_intervals() reports singular = NA with
## diagnostics$singular_check.
.singular_status <- function(model) {
  tryCatch(list(singular = isTRUE(lme4::isSingular(model)), check = NA_character_),
           error = function(e) list(singular = NA,
                                    check = paste0("lme4::isSingular() failed: ", conditionMessage(e))))
}
## TRUE / FALSE, or NA when the check failed (see .singular_status)
.is_singular <- function(model) .singular_status(model)$singular

## ---- numerical derivatives on a scale-free parameterization ----------------
## The ONE entry point to numDeriv in the package. numDeriv's step for x_i is
## d * |x_i|, except below zero.tol (default sqrt(eps / 7e-7) ~ 1.78e-5) where
## it is an absolute eps = 1e-4. On variance-scale parameters that absolute
## step made the derivatives (and every df built on them) depend on the
## measurement units once a component fell below ~1.8e-5 (the random-intercept
## PI / CI dfs fell back to containment and the random-slope verbs could stop
## with a chol() error on data in small units). Every derivative is therefore
## taken in the standardized parameters psi = phi / s, with s a positive scalar
## that scales like the variances (s -> c^2 s under y -> c y), so psi is
## unit-free, and back-transformed exactly:
##   f'(phi) = d/dpsi f(s psi) / s,   f''(phi) = d2/dpsi2 f(s psi) / s^2
## (the covariance from an inverse Hessian is thereby scaled by s^2).
##
## s is the residual variance of the fit (.nd_scale): present in every model
## the package accepts, strictly positive on every fit lme4 returns (singular
## fits included: there a random variance is 0, never the residual), and the
## denominator of lme4's own relative parameterization (psi_g = theta_g^2 for a
## random intercept). A non-positive or non-finite s is an error, which every
## caller catches (-> its df fallback).
##
## zero.tol = 1e-12 in psi (unless the caller sets it): only a psi_j that is
## (numerically) zero -- a singular component -- gets numDeriv's absolute step
## 1e-4 (in psi, i.e. 1e-4 * s); every other parameter gets the relative step
## d * |psi_j|. With numDeriv's default zero.tol a small-but-positive component
## (psi_j < 1.78e-5, e.g. a slope variance near the boundary) got a step many
## times its own size, which left the PD cone of Sigma and lost the
## covariance; a relative step is also equivariant under a rescaling of time
## (s2_1 -> s2_1 / c^2), which an absolute one is not. Parameters with
## |psi_j| >= 1.78e-5 get the same relative steps as before the change, so
## results there move only at floating-point level. Covariances built on a
## Hessian where some |psi_j| < 1.78e-5 are checked by the half-step stability
## guard (.nd_unstable_psi, .df_stable; used by .theta_cov and .vfun_vc_cov).
## `...` (e.g. method.args = list(d = 1e-3)) is passed to numDeriv and applies
## in psi.
.nd_deriv <- function(type = c("grad", "hessian"), f, x, s, ...) {
  type <- match.arg(type)
  if (!(length(s) == 1L && is.finite(s) && s > 0)) {
    .abort_internal("the residual variance used to scale the derivatives must be positive and finite")
  }
  dots <- list(...)
  ma <- if (is.null(dots$method.args)) list() else dots$method.args
  if (is.null(ma$zero.tol)) ma$zero.tol <- .nd_zero_tol
  dots$method.args <- ma
  fs <- function(psi) f(s * psi)
  psi <- x / s
  switch(type,
         grad    = do.call(numDeriv::grad, c(list(fs, psi), dots)) / s,
         hessian = do.call(numDeriv::hessian, c(list(fs, psi), dots)) / s^2)
}
.nd_zero_tol <- 1e-12

## The scale s of .nd_deriv(): the residual variance (last component of the EMS
## theta, "s2e" of the slope-engine phi).
.nd_scale <- function(x) {
  unname(if (!is.null(names(x)) && "s2e" %in% names(x)) x[["s2e"]] else x[[length(x)]])
}

## Half-step stability guard, trigger: TRUE when some |psi_j| = |x_j / s| is
## below numDeriv's DEFAULT zero.tol (sqrt(eps / 7e-7) ~ 1.78e-5), i.e. a
## parameter whose step changed from numDeriv's absolute 1e-4 to a relative one
## (or a singular component, still on the absolute step). On such a fit a
## covariance from the Hessian at step d is accepted only if the Hessian at d / 2
## also gives a PD covariance and every Satterthwaite df built on the two
## agrees to 1e-3 relative (.df_stable); otherwise the covariance is
## unavailable (reason "unstable numerical Hessian"). Fits with every
## |psi_j| >= 1.78e-5 skip the guard. On a non-singular fit that triggers the
## guard, a Hessian that gives no valid covariance at all is also reported as
## "unstable numerical Hessian" (.vfun_vc_cov; .theta_cov): which of the two
## failures occurs there depends on round-off-level differences in the optimum.
.nd_unstable_psi <- function(x, s = .nd_scale(x)) {
  any(abs(x / s) < sqrt(.Machine$double.eps / 7e-7))
}

## Do two df vectors agree? Both non-finite counts as agreement (the df is
## unavailable either way); one finite and one not, or a relative difference
## above tol, does not.
.df_stable <- function(a, b, tol = 1e-3) {
  fa <- is.finite(a); fb <- is.finite(b)
  if (any(fa != fb)) return(FALSE)
  all(abs(a[fa] - b[fb]) <= tol * abs(b[fb]))
}

## ---- total variance, its variance, df_PI (observed Fisher information) -------
## Cov(theta_hat) from the observed information: a numerical Hessian of the
## REML log-likelihood on the variance scale (theta = the variance components),
## with beta at its GLS value for each theta.
## `L` (optional): the fixed-effect rows of the call (.fixed()$L), at which the
## half-step stability guard also compares the Satterthwaite CI df (the PI df is
## always compared).
.theta_cov <- function(model, L = NULL) {
  vc <- .assert_random_intercepts(model)
  Zl <- lme4::getME(model, "Ztlist")
  gn <- sub("\\.\\(Intercept\\)$", "", names(Zl))          # grouping name per block
  Al <- lapply(Zl, function(zt) Matrix::tcrossprod(Matrix::t(zt)))  # A_g = Z_g Z_g'
  th <- vc$vcov[match(c(gn, "Residual"), vc$grp)]          # block order; residual last
  k <- length(th)
  y <- lme4::getME(model, "y")
  X <- lme4::getME(model, "X")
  N <- length(y)
  ll <- function(t) {
    V <- as.matrix(Reduce(`+`, Map(function(a, s) s * a, Al, t[-k])) +
                     Matrix::Diagonal(N, t[k]))
    lc <- chol(V)
    vi <- chol2inv(lc)
    xtvi <- crossprod(X, vi)
    xtvix <- xtvi %*% X
    b <- solve(xtvix, xtvi %*% y)
    r <- y - X %*% b
    -0.5 * (2 * sum(log(diag(lc))) +
              as.numeric(determinant(xtvix, logarithm = TRUE)$modulus) +
              as.numeric(crossprod(r, vi %*% r)))
  }
  sigmaT2 <- sum(th)
  singular <- .is_singular(model)              # NA (check failed) -> singular branch
  s <- .nd_scale(th)    # residual variance: derivatives in th / s (.nd_deriv)
  hess_cov <- function(d) {
    h <- tryCatch(.nd_deriv("hessian", ll, th, s, method.args = list(d = d)),
                  error = function(e) NULL)
    cv <- if (is.null(h)) NULL else tryCatch(solve(-h), error = function(e) NULL)
    list(h = h, cov = if (.is_pd_cov(cv)) cv else NULL)  # not a covariance -> NULL
  }
  hc <- if (!isFALSE(singular)) list(h = NULL, cov = NULL) else hess_cov(0.1)
  hmat <- hc$h; cov_theta <- hc$cov
  ## half-step stability guard (.nd_unstable_psi): the PI df and the CI df at
  ## each row of L, from the d = 0.1 and d = 0.05 Hessians, must agree to 1e-3
  unstable <- FALSE
  if (!is.null(cov_theta) && .nd_unstable_psi(th, s)) {
    cov2 <- hess_cov(0.05)$cov
    dfs_of <- function(cv) {
      ci <- if (is.null(L)) numeric(0) else vapply(seq_len(nrow(L)), function(i)
        .ci_ddf_satterthwaite(model, L[i, ], list(cov_theta = cv, parts = parts)),
        numeric(1))
      c(.pi_df_hessian(sum(th), sum(cv)), ci)
    }
    parts <- list(Al = Al, th = th, X = X, N = N, k = k)
    unstable <- is.null(cov2) || !.df_stable(dfs_of(cov_theta), dfs_of(cov2))
    if (unstable) cov_theta <- NULL
  }
  vS <- if (is.null(cov_theta)) NA_real_ else sum(cov_theta)
  use_hessian <- isTRUE(is.finite(vS) && vS > 0) && isFALSE(singular)
  ## PI df: observed-information Satterthwaite when the Hessian route is usable;
  ## otherwise (singular fit, non-PD covariance, non-positive vS) the stratum
  ## containment df (.ddf_containment), the df of the coarsest random stratum.
  ## The former bounded-Satterthwaite fallback on REML-implied mean squares
  ## gave df of 8-70 on singular fits whose stratum df is 1-4, and the PI then
  ## under-covered; the containment df restores coverage (validation W5).
  ## A Hessian df below 1 falls back too (the default-rule alignment: non-finite
  ## or < 1 -> containment, as .ci_ddf); the covariance is still used elsewhere.
  df_hess <- if (use_hessian) .pi_df_hessian(sigmaT2, vS) else NA_real_
  pi_ok <- isTRUE(is.finite(df_hess) && df_hess >= 1)
  df_pi <- if (pi_ok) df_hess else .ddf_containment(model)
  ## why the Hessian route is unusable (read by the df-fallback warning)
  fallback_reason <- if (pi_ok) NA_character_
    else if (use_hessian && is.finite(df_hess)) "the computed value is below 1"
    else if (is.na(singular)) "lme4::isSingular() failed, so the fit is treated as singular"
    else if (singular) "singular fit: a variance component is estimated as zero"
    else if (is.null(hmat)) "the second derivatives of the likelihood could not be computed"
    else if (unstable) "the uncertainty of the variance components could not be computed reliably"
    ## a non-PD covariance on a near-boundary fit: the same label as the guard
    ## (the same rule as .vfun_vc_cov)
    else if (is.null(cov_theta) && .nd_unstable_psi(th, s))
      "the uncertainty of the variance components could not be computed reliably"
    else if (is.null(cov_theta)) "the uncertainty of the variance components could not be computed"
    else "the computed value is not a finite number"
  list(sigmaT2 = sigmaT2,
       df_pi = df_pi,
       pi_df_fallback = !pi_ok,
       fallback_reason = fallback_reason,
       singular = singular,
       components = stats::setNames(th, c(gn, "Residual")),
       cov_theta = if (use_hessian) cov_theta else NULL,
       parts = list(Al = Al, th = th, X = X, N = N, k = k))
}

## Is M a usable covariance matrix of variance-component estimates? Positive
## diagonal, and its correlation form R = D^-1/2 M D^-1/2 (D = diag(M))
## symmetric (to 1e-8) and positive definite with every eigenvalue
## > tol * max|eigenvalue|, tol = 1e-8. Judged on R, the check is invariant to
## rescaling any parameter (y -> c y scales every variance by c^2; t -> c t
## scales the slope variance by c^-2 and the covariance by c^-1): on M itself
## the eigenvalue ratio is not, and a slope variance in fine time units made a
## well-conditioned covariance look numerically singular. An indefinite or
## numerically singular inverse Hessian is not a covariance: the quadratic
## forms g' M g behind every Satterthwaite df can then be ~0 or negative,
## giving arbitrarily large (anti-conservative) df. Used by .theta_cov() (EMS
## path: PI df and CI Satterthwaite) and .vfun_vc_cov() (random-slope path); a
## FALSE result makes the caller drop the matrix (NULL) and use its df fallback.
.is_pd_cov <- function(M, tol = 1e-8) {
  if (is.null(M) || !is.matrix(M) || nrow(M) != ncol(M) || any(!is.finite(M))) {
    return(FALSE)
  }
  dg <- diag(M)
  if (!all(dg > 0)) return(FALSE)
  R <- M / sqrt(outer(dg, dg))
  if (max(abs(R - t(R))) > tol) return(FALSE)
  ev <- eigen((R + t(R)) / 2, symmetric = TRUE, only.values = TRUE)$values
  all(ev > tol * max(abs(ev)))
}

## ---- fixed-effect prediction l'beta and Var(l'beta) = l C11 l' --------------
## Port of `.lmm_fixed`.
## Validate user-supplied `newdata` before it reaches model.matrix(), which
## otherwise fails with an opaque "object '<var>' not found". Guards MALFORMED
## input only; valid `newdata` (and NULL) pass through unchanged, so no
## valid-input interval is affected.
.check_newdata <- function(model, newdata) {
  if (is.null(newdata)) return(invisible(NULL))
  if (!is.data.frame(newdata) && !is.list(newdata)) {
    .abort("`newdata` must be a data frame with one column per predictor, not an object of ",
           "class ", class(newdata)[1L], ". Example: data.frame(",
           paste(all.vars(stats::delete.response(
             stats::terms(model, fixed.only = TRUE))), "= 0", collapse = ", "), ").",
           class = "reintervals_error_input")
  }
  need <- all.vars(stats::delete.response(stats::terms(model, fixed.only = TRUE)))
  miss <- setdiff(need, names(newdata))
  if (length(miss)) {
    .abort("`newdata` has no column for: ", paste(miss, collapse = ", "),
           ". Every predictor of the model needs a column (here: ",
           paste(need, collapse = ", "), ").",
           class = "reintervals_error_input")
  }
  invisible(NULL)
}

.fixed <- function(model, newdata = NULL) {
  .check_newdata(model, newdata)
  if (is.null(newdata)) newdata <- stats::model.frame(model)[1, , drop = FALSE]
  terms <- stats::delete.response(stats::terms(model, fixed.only = TRUE))
  l <- stats::model.matrix(terms, newdata)
  c11 <- as.matrix(stats::vcov(model))
  list(newdata = newdata, L = l,
       fit = as.vector(l %*% lme4::fixef(model)),
       var_fix = diag(l %*% c11 %*% t(l)))
}

## Francq et al. (2019) generalized-Satterthwaite PI df, 2 sigma2_T^2 / vS, with
## vS the summed observed-information covariance of the variance components.
.pi_df_hessian <- function(sigmaT2, vS) 2 * sigmaT2^2 / vS

## ---- CI denominator df ------------------------------------------------------
## "satterthwaite": Satterthwaite on the contrast variance l C11 l', with
## theta's observed-information covariance COMPUTED (.theta_cov); when that df
## is NA, non-finite, or < 1 (typically a singular fit, where the Hessian is
## not used) it falls back to the containment df. Kenward-Roger (the
## "kenward-roger" arm, and the default "capped-kr", which caps its df at the
## containment df) errors if pbkrtest is not installed or the KR df cannot be
## computed -- it never falls back silently.
## Returns list(df, method, var_mean) with method "satterthwaite",
## "containment", "kenward-roger" (or "user" for the internal numeric override).
## var_mean is the contrast variance to pair with that df: NULL (= keep the
## unadjusted l C11 l' from .fixed()) except for Kenward-Roger, where it is
## l Phi_A l' from the KR-adjusted covariance -- the KR df and the KR-adjusted
## variance belong together (Kenward & Roger 1997). Pass `kr` (from .kr_parts()) to reuse one vcovAdj() across rows.
.ci_ddf <- function(model, Lrow, theta = NULL, ci_df = NULL,
                    df_method = c("satterthwaite", "kenward-roger", "containment"),
                    kr = NULL) {
  if (!is.null(ci_df)) return(list(df = as.numeric(ci_df), method = "user",
                                   var_mean = NULL))
  df_method <- match.arg(df_method)
  if (df_method == "kenward-roger") {
    if (is.null(kr)) kr <- .kr_parts(model)
    l <- matrix(as.numeric(Lrow), nrow = 1L)
    ## == pbkrtest::get_Lb_ddf(model, l), which is Lb_ddf(l, vcov(model),
    ## vcovAdj(model)); called with the precomputed adjusted covariance.
    ddf <- tryCatch(pbkrtest::Lb_ddf(l, kr$V0, kr$Vadj), error = function(e) NA_real_)
    if (!isTRUE(is.finite(ddf) && ddf > 0)) {
      .abort(.kr_failed_text("ci_df"),
             class = "reintervals_error_numerical")
    }
    var_kr <- as.numeric(l %*% kr$Vadj_mat %*% t(l))
    return(list(df = ddf, method = "kenward-roger", var_mean = var_kr))
  }
  ## ci_df = "containment": the containment df with the unadjusted l C11 l'
  if (df_method == "containment") {
    return(list(df = .ddf_containment(model), method = "containment", var_mean = NULL))
  }
  if (is.null(theta)) theta <- .theta_cov(model, L = matrix(as.numeric(Lrow), nrow = 1L))
  d <- .ci_ddf_satterthwaite(model, Lrow, theta)
  if (isTRUE(is.finite(d) && d >= 1)) {
    return(list(df = d, method = "satterthwaite", var_mean = NULL))
  }
  list(df = .ddf_containment(model), method = "containment", var_mean = NULL,
       reason = if (isTRUE(is.finite(d))) "the computed value is below 1"
                else "the computed value is not a finite number")
}

## Kenward-Roger pieces, computed ONCE per call: the unadjusted REML covariance
## V0 = vcov(model) and the KR-adjusted covariance Vadj = pbkrtest::vcovAdj()
## (kept with its "P"/"W" attributes, which Lb_ddf() needs), plus Vadj as a
## plain matrix for the contrast variance. Errors (never falls back) when
## pbkrtest is missing or vcovAdj() fails.
.kr_alternatives <- function(option) {
  if (option == "slope_ci_df")
    return("the default, slope_ci_df = \"k-minus-1\" (number of lots minus 1)")
  ## the classes of the two alternatives, from the evidence
  cw <- c(.class_word("ci_df", "satterthwaite"), .class_word("ci_df", "containment"))
  paste0("lmm_interval_control(ci_df = \"satterthwaite\") or ",
         "lmm_interval_control(ci_df = \"containment\") (",
         if (identical(cw[1], cw[2])) paste("both", cw[1])
         else paste(paste(cw, collapse = " and "), "respectively"), ")")
}
.kr_failed_text <- function(option) {
  paste0("The Kenward-Roger degrees of freedom could not be computed for this model, so ",
         "no confidence interval is returned. Use ", .kr_alternatives(option), ".")
}
.kr_parts <- function(model, option = "ci_df") {
  if (!requireNamespace("pbkrtest", quietly = TRUE)) {
    .abort(sprintf(paste0("%s = \"kenward-roger\"%s uses the Kenward-Roger method, which needs ",
                          "the package 'pbkrtest'. It is not installed. Run ",
                          "install.packages(\"pbkrtest\"), or use %s."),
                   option, if (option == "ci_df") " (and the default, \"capped-kr\")" else "",
                   .kr_alternatives(option)),
           class = "reintervals_error_dependency")
  }
  vadj <- tryCatch(pbkrtest::vcovAdj(model), error = function(e) NULL)
  if (is.null(vadj)) {
    .abort(.kr_failed_text(option),
           class = "reintervals_error_numerical")
  }
  list(V0 = stats::vcov(model), Vadj = vadj, Vadj_mat = as.matrix(vadj))
}

## Binding for testthat::local_mocked_bindings(): lets the tests mask
## requireNamespace("pbkrtest") to prove the CI df does not depend on which
## packages are installed. A NULL binding is skipped by R's function lookup, so
## every requireNamespace() call still reaches base::requireNamespace.
requireNamespace <- NULL

## Satterthwaite df for the contrast variance l C11 l', reusing the observed-
## information covariance from .theta_cov(). NA when that covariance is
## unavailable (e.g. singular fit) or the delta-method variance is degenerate;
## .ci_ddf() then falls back to containment.
.ci_ddf_satterthwaite <- function(model, Lrow, theta) {
  if (is.null(theta) || is.null(theta$cov_theta)) return(NA_real_)
  cg <- .contrast_var_grad(Lrow, theta$parts)
  if (is.null(cg)) return(NA_real_)
  g <- cg$grad
  var_c <- as.numeric(t(g) %*% theta$cov_theta %*% g)
  if (!is.finite(var_c) || var_c <= 0) return(NA_real_)
  2 * cg$value^2 / var_c
}

## The contrast variance l C11(theta) l' as a function of the variance
## components theta (variance scale, residual last: .theta_cov()$parts), its
## value at the REML estimate and its numerical gradient there (numDeriv).
## Shared by the Satterthwaite CI df (.ci_ddf_satterthwaite) and the
## broad-inference new-group-mean df (.ngm_broad), so the two use one
## derivative. NULL when the gradient cannot be computed.
.contrast_var_grad <- function(Lrow, parts) {
  l <- as.numeric(Lrow)
  Al <- parts$Al; th <- parts$th
  X <- parts$X; N <- parts$N; k <- parts$k
  cvar <- function(t) {
    V <- as.matrix(Reduce(`+`, Map(function(a, s) s * a, Al, t[-k])) +
                     Matrix::Diagonal(N, t[k]))
    c11 <- solve(crossprod(X, solve(V, X)))
    as.numeric(t(l) %*% c11 %*% l)
  }
  g <- tryCatch(.nd_deriv("grad", cvar, th, .nd_scale(th)), error = function(e) NULL)
  if (is.null(g)) return(NULL)
  list(value = cvar(th), grad = g)
}

## Stratum df adjusted for the fixed effects (the rank rule). With the
## random-intercept terms ordered coarsest first (fewest levels, i.e. main
## effects before the nested / interaction terms that contain them; lme4's own term order puts the finest term first
## and would give a rank contribution of 0 to the coarse term),
##   r_k = rank[X Z_1..Z_k] - rank[X Z_1..Z_{k-1}],   residual = N - rank[X Z].
## With an intercept-only X these are the classical ANOVA df (one-way A - 1,
## N - A; nested A - 1, A(B - 1), N - AB; crossed A - 1, B - 1, (A - 1)(B - 1),
## N - AB). Each fixed column beyond the intercept costs one df in the COARSEST
## stratum within whose levels it is constant (it is absorbed by that factor's
## indicator span), or in the residual stratum if it varies within the finest
## level -- e.g. a between-group covariate turns the one-way top df into A - 2,
## a within-group factor turns the residual df into N - A - 1 (Francq et al.
## 2019, Sec. 5.1: residual df (23 - 1)(4 - 1) = 66 after the fixed effects).
## Ranks are numerical (QR). Returns a vector named by grouping factor (as in
## lme4's Ztlist), coarsest first, then "Residual". Shared by the containment CI
## df and every EMS stratum df, so the two cannot diverge.
.stratum_df <- function(model) {
  X <- as.matrix(lme4::getME(model, "X"))
  Zl <- lapply(lme4::getME(model, "Ztlist"), function(zt) as.matrix(Matrix::t(zt)))
  names(Zl) <- sub("\\.\\(Intercept\\)$", "", names(Zl))
  Zl <- Zl[order(vapply(Zl, ncol, numeric(1)))]           # coarsest term first
  rk <- function(M) qr(M)$rank
  M <- X; r_prev <- rk(M); r <- numeric(length(Zl))
  for (k in seq_along(Zl)) {
    M <- cbind(M, Zl[[k]]); r_k <- rk(M)
    r[k] <- r_k - r_prev; r_prev <- r_k
  }
  c(stats::setNames(r, names(Zl)), Residual = nrow(X) - r_prev)
}

## Containment df (the containment rule on the ranks above): every random-intercept
## term contains the intercept, so df = max(1, min over random terms of the
## stratum df above). One-way and nested: A - 1 (minus any between-group fixed
## columns); crossed A x B: min(A, B) - 1.
.ddf_containment <- function(model) {
  s <- .stratum_df(model)
  max(1, min(s[names(s) != "Residual"]))
}

## The EMS decomposition of a fitted model with its stratum df replaced by the
## fixed-effect-adjusted .stratum_df(). .design_components() (pure) returns the
## classical df; the EMS terms are ordered top factor first, residual last
## (balanced adapters name them by grouping factor, the unbalanced synthesis
## A / B / AB / Residual), so they are matched positionally to the grouping
## factors of the descriptor. Used by the EMS TI, vc_extract(), and the
## new-group mean (Gm / Gv); the PI df fallback uses .ddf_containment().
.design_components_fit <- function(model, desc, components, target) {
  dc <- .design_components(desc, components, target, .counts_if_unbalanced(model, desc))
  if (is.null(dc$ems)) return(dc)
  grp <- switch(desc$type,
    oneway  = desc$grp,
    nested  = c(desc$grp_alpha, desc$grp_beta),
    crossed = c(desc$grp_A, desc$grp_B, desc$grp_AB))
  sd <- .stratum_df(model)[c(grp, "Residual")]
  if (anyNA(sd) || length(sd) != length(dc$ems$df)) {
    .abort_internal("the degrees of freedom could not be matched to the mean squares")
  }
  dc$ems$df[] <- unname(sd)
  dc
}

#' Extract variance components and degrees of freedom from a fitted model
#'
#' The single bridge from a fitted `lmerMod` to the method-pure interval
#' constructors: it is the only function in the package that touches `lme4`,
#' `Matrix`, or `numDeriv`. It rejects random slopes, detects the design,
#' estimates the variance components and the observed-information
#' prediction-interval degrees of freedom (the numerical Hessian of the REML
#' log-likelihood on the variance-component scale, Francq 2019 Eq. 23-24),
#' builds the design's expected-mean-square decomposition for the tolerance
#' interval, and returns a
#' canonical `re_components` object evaluated at one prediction point.
#'
#' The returned object carries two attributes: `singular`
#' (`lme4::isSingular()`) and `pi_df_fallback` (`TRUE` when the prediction df
#' is the stratum containment df rather than the Hessian-based df --- the
#' singular-fit width-explosion fix). When the design has no closed-form EMS
#' decomposition (off-catalog designs), `ems` is
#' `NULL` and a `note` attribute explains why; the CI and PI are still returned.
#'
#' @param model A fitted `lmerMod` (random intercepts only).
#' @param design Optional pre-computed design descriptor (as from
#'   `classify_design()`); `NULL` (default) detects it from the fit.
#' @param target `"observable"` (default; future-value variance = all
#'   components) or `"true_value"` (between-level components only).
#' @param newdata Optional one-row data frame giving the fixed-effect
#'   combination `l` to evaluate the mean at; `NULL` uses the first model-frame
#'   row.
#' @return An `re_components` object with `singular`/`pi_df_fallback` attributes.
#' @seealso `ci_mean()`, `pi_newobs()`, `ti_francq()`
#' @noRd
vc_extract <- function(model, design = NULL,
                       target = c("observable", "true_value"),
                       newdata = NULL) {
  if (!inherits(model, "lmerMod")) {
    .abort("`model` must be a linear mixed model fitted with lme4::lmer().",
           class = "reintervals_error_input")
  }
  target <- match.arg(target)
  .assert_random_intercepts(model)
  flist <- lme4::getME(model, "flist")
  n_obs <- length(lme4::getME(model, "y"))
  desc <- if (is.null(design)) classify_design(flist, n_obs) else design

  fx <- .fixed(model, newdata)
  theta <- .theta_cov(model, L = fx$L[1, , drop = FALSE])
  dc <- .design_components_fit(model, desc, theta$components, target)
  ci_ddf <- .ci_ddf(model, fx$L[1, ], theta = theta)$df

  comp <- re_components(
    components = theta$components,
    dfs        = c(ci = ci_ddf, pi = theta$df_pi),
    mean       = fx$fit[1],
    var_mean   = fx$var_fix[1],
    coefs      = dc$coefs,
    ems        = dc$ems,
    target     = target,
    n_levels   = .level_counts(flist),
    estimator  = "reml",
    design     = desc$type
  )
  attr(comp, "singular") <- theta$singular
  attr(comp, "pi_df_fallback") <- theta$pi_df_fallback
  if (!is.null(dc$note)) attr(comp, "note") <- dc$note
  comp
}
