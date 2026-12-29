# =============================================================================
# New-group-mean validation arms (B2; prereg H3 and H4). Selected by
# lmm_interval_control(ngm_method = , slope_ngm_method = ); the defaults
# ("package", "reml") are the 0.2.0 constructions in slope-intervals.R and are
# not routed through this file.
#
# Random intercept (ngm_method):
#   "broad-inference"  W = V_F + sum of the between-group variance components
#                      (REML, as lme4 returns them), Satterthwaite df
#                      2 W^2 / (g' A g) on the variance scale. The
#                      package's construction: W is the prediction-error
#                      variance of mu + a_new (a new group's true mean) with
#                      the REML estimates plugged in, V_F = l C11 l' for the
#                      estimated mean plus the between-group components for
#                      a_new; the df is Satterthwaite's (1946, eq. 7) moment
#                      match with Var(W-hat) by the delta method (Giesbrecht
#                      & Burns 1985, eqs. 3.2-3.3), A the inverse observed
#                      information of the variance parameters (.theta_cov).
#                      McLean, Sanders & Stroup (1991, Section 3, pp. 56-57)
#                      define the broad inference space (inference to the
#                      whole population of random effects) that the target
#                      belongs to; they give no new-level prediction
#                      interval or df. No df fallback: a df
#                      that cannot be formed (no covariance of the variance
#                      parameters, e.g. a singular fit), is non-finite or is
#                      <= 0 gives NA limits, ngm_df_failed; any positive df,
#                      including 0 < df < 1, is used as is (qt takes a
#                      fractional df).
#   "hts"              mu +/- t_{I-2} sqrt(sigma2_L + V_F) (Higgins, Thompson &
#                      Spiegelhalter 2009, with the REML between-group variance
#                      in place of the DerSimonian-Laird tau^2); intercept-only
#                      one-way, I >= 3.
#   "classical"        Ybar +/- t_{I-1} S_L sqrt(1 + 1/I) on the group means
#                      (Meeker, Hahn & Escobar 2017, Section 4.7, eq. 4.7,
#                      p. 55, the single-future-observation interval of an
#                      i.i.d. normal sample; applying it to the balanced
#                      group means is the package's step: it predicts a new
#                      group's sample mean, variance sigma2_A + sigma2/n, so
#                      it is conservative for the true-mean target, variance
#                      sigma2_A); intercept-only one-way, balanced.
# Random slope (slope_ngm_method):
#   "broad-inference"  the default "reml" variance W = V_F + V_G(t0), with the
#                      Satterthwaite df of the whole W, 2 W^2 / (g' A g), g the
#                      gradient of V_F + V_G in the variance-covariance
#                      parameters, A their observed-information covariance.
#                      The package's construction, as for the random-
#                      intercept arm (W the prediction-error variance of
#                      mu(t0) + z0' b_new; broad inference space of McLean,
#                      Sanders & Stroup 1991, the space only). Same
#                      no-fallback rule as the random-intercept arm.
#   "gpq"              generalized prediction interval on the GPQ pivots
#                      (.gpq_ngm_core, gpq.R).
#   "fv-anova"         Ybar_fit +/- t_{K-1} S_L sqrt(1 + 1/K) on the per-lot OLS
#                      fitted values at t0 (package-original; the lot-line
#                      reference is lotline() in the simstudy pilot).
# =============================================================================

## Does the random-intercept arm `arm` apply to `model`? An arm that does not
## apply is a no-op (the default runs, ngm_arm = "not_applicable").
.ngm_arm_applies <- function(model, arm) {
  if (.has_random_slope(model)) return(FALSE)
  switch(arm,
    package = TRUE,
    ## every random-intercept design the package's NGM accepts
    "broad-inference" = .ngm_uses_anova(model) ||
      isTRUE(tryCatch(.design_of(model)$type %in% c("oneway", "nested", "crossed"),
                      error = function(e) FALSE)),
    hts = .is_oneway_intercept_only(model) &&
      nlevels(lme4::getME(model, "flist")[[1]]) >= 3L,
    classical = .is_oneway_intercept_only(model) && {
      n_i <- table(lme4::getME(model, "flist")[[1]])
      length(n_i) >= 2L && length(unique(as.integer(n_i))) == 1L
    },
    FALSE)
}

## Random-intercept NGM by a non-default arm. Rows and eval columns follow the
## default route (.ngm_ri): the time column for the fixed-slope design, none for
## the intercept-only one-way model, the newdata columns otherwise.
.ngm_ri_arm <- function(model, newdata = NULL, level = 0.95,
                        sides = c("two.sided", "lower", "upper"), arm) {
  sides <- match.arg(sides)
  tcrit <- function(df) if (sides == "two.sided") stats::qt(1 - (1 - level) / 2, df)
                        else stats::qt(level, df)
  uses_anova <- .ngm_uses_anova(model)
  time_name <- if (uses_anova) .m1_time_name(model) else NA_character_
  oneway_io <- .is_oneway_intercept_only(model)
  fx <- .fixed(model, if (oneway_io) NULL else newdata)
  method <- if (uses_anova) "anova-mls" else "ems-mls"

  if (arm == "broad-inference") {
    theta <- .theta_cov(model, L = fx$L)
    k <- theta$parts$k
    between <- sum(theta$components[-k])     # REML, bounded at 0 by lme4
    W <- fx$var_fix + between
    df <- .ngm_ri_broad_df(fx, theta, W)
    why <- attr(df, "reason"); df <- as.numeric(df)
    if (is.null(why)) why <- rep(NA_character_, length(df))
    est <- fx$fit
    failed <- !is.finite(df) | df <= 0
    why[failed & is.na(why)] <- "non-finite or non-positive df"
    rule <- "satterthwaite-broad"
  } else if (arm == "hts") {
    I <- nlevels(lme4::getME(model, "flist")[[1]])
    s2L <- .var_components(model)[[1]]
    W <- s2L + fx$var_fix
    df <- I - 2
    est <- fx$fit
    failed <- FALSE
    rule <- "hts-i-minus-2"
  } else if (arm == "classical") {
    g <- lme4::getME(model, "flist")[[1]]
    gm <- as.numeric(tapply(as.numeric(lme4::getME(model, "y")), g, mean))
    I <- length(gm)
    W <- stats::var(gm) * (1 + 1 / I)
    df <- I - 1
    est <- mean(gm)
    failed <- FALSE
    rule <- "classical-i-minus-1"
  } else {
    .abort_internal("unknown ngm_method '", arm, "'")
  }
  if (any(.zero_variance(W, lme4::getME(model, "y")))) {
    .abort("The estimated variance of a new group mean is zero for this fit, so the ",
           "ngm_method = \"", arm, "\" interval cannot be computed. This happens, for ",
           "example, when all group means are identical.",
           class = "reintervals_error_numerical")
  }
  hw <- ifelse(failed, NA_real_, tcrit(ifelse(failed, 1, df)) * sqrt(W))
  rows <- data.frame(type = "new_group_mean", estimate = est,
                     lower = if (sides == "upper") -Inf else est - hw,
                     upper = if (sides == "lower")  Inf else est + hw,
                     level = level, df = df, df_rule = rule, W = W, se = sqrt(W),
                     sides = sides, method = method, stringsAsFactors = FALSE)
  ## why the df could not be formed (broad-inference only; the other arms have
  ## fixed dfs): NA where it was formed
  rows$df_fallback_reason <- if (arm == "broad-inference") why else NA_character_
  if (arm == "broad-inference") {
    rows$ngm_df_failed <- failed
    ## NA limits on both sides when the df failed (no fallback)
    rows$lower[failed] <- NA_real_; rows$upper[failed] <- NA_real_
  }
  out <- if (oneway_io) rows
         else if (!is.na(time_name)) cbind(time = fx$newdata[[time_name]], rows)
         else cbind(fx$newdata, rows)
  rownames(out) <- NULL
  attr(out, "singular") <- .is_singular(model)
  out
}

## Satterthwaite df 2 W^2 / (g' A g) of the random-intercept broad-inference
## variance W = V_F + sum of the between-group components, one per row of fx$L;
## NA where it cannot be formed (no covariance A, no gradient, g' A g <= 0),
## with attr(., "reason") the per-row reason (NA where the df was formed): the
## .theta_cov reason when there is no covariance (e.g. a singular fit), a
## failed numerical derivative, or a non-positive or non-finite g' A g.
.ngm_ri_broad_df <- function(fx, theta, W) {
  k <- theta$parts$k
  a01 <- c(rep(1, k - 1L), 0)                # dW / d(variance components) beyond V_F
  no_cov <- if (is.na(theta$fallback_reason))
              "the uncertainty of the variance components could not be computed"
            else theta$fallback_reason
  res <- lapply(seq_along(W), function(i) {
    if (is.null(theta$cov_theta)) return(list(NA_real_, no_cov))
    cg <- .contrast_var_grad(fx$L[i, ], theta$parts)
    if (is.null(cg)) return(list(NA_real_, "a numerical derivative failed"))
    g <- cg$grad + a01
    v <- as.numeric(t(g) %*% theta$cov_theta %*% g)
    if (!is.finite(v) || v <= 0)
      return(list(NA_real_, "the variance used for the degrees of freedom is not positive"))
    list(2 * W[i]^2 / v, NA_character_)
  })
  structure(vapply(res, `[[`, numeric(1), 1L),
            reason = vapply(res, `[[`, character(1), 2L))
}

## Per-lot OLS lines at t0 (base R; the package port of the simstudy pilot's
## lotline(), commit f4ce68e): the fitted values Y_k(t0), their mean Ybar and
## variance S2L, the per-lot leverages a_k = z0' (Z_k' Z_k)^-1 z0 (`a`) and
## their mean abar, and the pooled residual variance S2E.
## Every lot needs two distinct time points. `df_E` = n - 2K is the residual df
## of S2E (0 when every lot has exactly two observations; S2E is then NA).
## `what` / `opt` / `alt` name the caller and the alternative in the error
## messages (the defaults are the new-group-mean arm's; the fv-anova prediction
## interval passes its own).
.reml_alternative <- function(option) {
  paste0(option, " = \"reml\"", if (.df_arms[[option]]$default == "reml") ", the default"
         else paste0(", which is ", .class_word(option, "reml")))
}
.lotline <- function(y, time, batch, t0, what = "new-group-mean",
                     opt = "slope_ngm_method = \"fv-anova\" (the default)",
                     alt = .reml_alternative("slope_ngm_method")) {
  batch <- factor(batch)
  ok <- !is.na(y) & !is.na(time) & !is.na(batch)
  y <- y[ok]; time <- time[ok]; batch <- droplevels(batch[ok])
  K <- nlevels(batch); n <- length(y)
  if (K < 2L) {
    .abort(sprintf("The %s interval needs at least 2 lots. The data have %d.", what, K),
           class = "reintervals_error_groups")
  }
  n_t <- tapply(time, batch, function(v) length(unique(v)))
  few <- names(n_t)[n_t < 2L]
  if (length(few)) {
    .abort(sprintf(paste0("%s fits one regression line per lot, so every lot needs at least ",
                          "two distinct time points. %d lot(s) have fewer: %s. Refit without ",
                          "these lots, or use %s."), opt, length(few),
                   paste(utils::head(few, 5L), collapse = ", "), alt),
           class = "reintervals_error_time_points",
           data = list(lots = few))
  }
  Yk <- a <- numeric(K); sse <- 0
  for (k in seq_len(K)) {
    i <- which(as.integer(batch) == k); Z <- cbind(1, time[i])
    ZtZi <- solve(crossprod(Z)); b <- ZtZi %*% crossprod(Z, y[i])
    z0 <- c(1, t0); Yk[k] <- sum(z0 * b); a[k] <- drop(t(z0) %*% ZtZi %*% z0)
    sse <- sse + sum((y[i] - Z %*% b)^2)
  }
  list(K = K, Ybar = mean(Yk), S2L = stats::var(Yk),
       S2E = if (n > 2L * K) sse / (n - 2L * K) else NA_real_, df_E = n - 2L * K,
       abar = mean(a), a = a, y = y)
}

## slope_ngm_method = "fv-anova": Ybar_fit +/- t_{K-1} S_L sqrt(1 + 1/K), one
## row per t0. One-sided: t_{1 - alpha}.
.ngm_fv_anova <- function(y, time, batch, t0s, level = 0.95,
                          sides = c("two.sided", "lower", "upper")) {
  sides <- match.arg(sides)
  rows <- lapply(t0s, function(t0) {
    L <- .lotline(y, time, batch, t0)
    W <- L$S2L * (1 + 1 / L$K)
    df <- L$K - 1
    if (.zero_variance(W, y)) {
      .abort("All lots have the same fitted value at time ", t0, ", so the between-lot variance ",
             "is zero there and no new-group-mean interval can be computed. Check the data ",
             "for duplicated lots.",
             class = "reintervals_error_numerical")
    }
    tq <- if (sides == "two.sided") stats::qt(1 - (1 - level) / 2, df) else
      stats::qt(level, df)
    hw <- tq * sqrt(W)
    data.frame(time = t0, estimate = L$Ybar,
               lower = if (sides == "upper") -Inf else L$Ybar - hw,
               upper = if (sides == "lower")  Inf else L$Ybar + hw,
               df = df, W = W, se = sqrt(W), K = L$K, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}

## Satterthwaite df of the whole random-slope prediction variance W = V_F + V_G
## at t0, for parameters `phi` with covariance `cov` (the observed-information
## inverse at phi). V_F(phi) is parsed$vF_fun; its gradient is numerical, that
## of V_G analytic. Returns c(W, df); df is NA when it cannot be formed.
## Used by slope_ngm_method = "broad-inference".
.ngm_rs_broad_df <- function(parsed, phi, cov, t0, W = NULL) {
  x0 <- stats::setNames(c(1, t0), c("(Intercept)", parsed$fe_time))
  if (is.null(W)) W <- parsed$vF_fun(phi, x0) + .vfun_value_VG(parsed$type, phi, t0)
  gF <- tryCatch(.nd_deriv("grad", function(p) parsed$vF_fun(p, x0), phi,
                           .nd_scale(phi)), error = function(e) NULL)
  if (is.null(gF)) return(c(W = W, df = NA_real_))   # cannot be formed -> NA
  gG <- .vfun_grad_VG(parsed$type, t0)[names(phi)]
  c(W = W, df = .vfun_df_satterthwaite(W, gF + gG, cov))
}

## slope_ngm_method = "broad-inference": the default "reml" rows (same center
## and W, so the same SE) with the df replaced by the Satterthwaite df of W.
## No fallback: a df that cannot be formed, is non-finite or is <= 0 gives NA
## limits and ngm_df_failed = TRUE; any positive df (also 0 < df < 1) is used.
.ngm_rs_broad <- function(model, t0s, level, sides) {
  parsed <- .vfun_parse(model)
  rows <- lapply(t0s, function(t0) {
    comp <- vfun_extract(model, t0 = t0, guard_t0 = t0s)
    row <- .vfun_interval(comp, kind = "new_group_mean", level = level, sides = sides)
    df <- .ngm_rs_broad_df(parsed, comp$phi, comp$cov, t0,
                           W = comp$var_mean + comp$V_G)[["df"]]
    failed <- !is.finite(df) || df <= 0
    row$df <- df; row$df_rule <- "satterthwaite-broad"; row$ngm_df_failed <- failed
    row$df_fallback_reason <- NA_character_   # no fallback on this arm
    if (failed) {
      row$lower <- NA_real_; row$upper <- NA_real_
    } else {
      tq <- if (sides == "two.sided") stats::qt(1 - (1 - level) / 2, df) else
        stats::qt(level, df)
      hw <- tq * row$se
      row$lower <- if (sides == "upper") -Inf else row$estimate - hw
      row$upper <- if (sides == "lower")  Inf else row$estimate + hw
    }
    row
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}

## Random-slope NGM by a non-default arm, in the slope-path row schema.
.ngm_rs_arm <- function(model, t0s, time_var, level, sides, arm, control) {
  if (arm == "broad-inference") return(.ngm_rs_broad(model, t0s, level, sides))
  yts <- .model_yts(model, time_var)
  singular <- .is_singular(model)   # NA when the check failed
  if (arm == "gpq") {
    g <- .gpq_ngm_core(yts$y, yts$time, yts$batch, t0 = t0s, level = level,
                       sides = sides, M = control$M, seed = control$seed)
    out <- data.frame(time = g$time, type = "new_group_mean", estimate = g$estimate,
                      lower = g$lower, upper = g$upper, level = g$level,
                      df = NA_real_, df_rule = "gpq", sides = g$sides,
                      design = .slope_design(model), method = "gpq",
                      singular = singular, boundary = NA, vg_floored = NA,
                      tau2_med = g$tau2_med, s2e_med = g$s2e_med,
                      frac_boundary = g$frac_boundary, n_na_draws = g$n_na_draws,
                      mc_se_lower = g$mc_se_lower, mc_se_upper = g$mc_se_upper,
                      K = g$K, df_resid = g$df_resid, phi1 = g$phi1,
                      df_fallback_reason = NA_character_,   # no df, no fallback
                      stringsAsFactors = FALSE)
    for (a in c("gpq_seed", "rng_kind", "mc_sections")) attr(out, a) <- attr(g, a)
    attr(out, "M") <- as.integer(control$M)
    return(out)
  }
  if (arm == "fv-anova") {
    f <- .ngm_fv_anova(yts$y, yts$time, yts$batch, t0s, level = level, sides = sides)
    return(data.frame(time = f$time, type = "new_group_mean", estimate = f$estimate,
                      lower = f$lower, upper = f$upper, se = f$se, level = level,
                      df = f$df, df_rule = "k-minus-1", W = f$W, sides = sides,
                      design = .slope_design(model), method = "fv-anova",
                      singular = singular, boundary = NA, vg_floored = NA,
                      K = f$K,
                      df_fallback_reason = NA_character_,   # fixed df K - 1
                      stringsAsFactors = FALSE))
  }
  .abort_internal("unknown slope_ngm_method '", arm, "'")
}
