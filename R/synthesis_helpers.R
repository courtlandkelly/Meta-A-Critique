# =============================================================================
# synthesis_helpers.R
# Study-level effect sizes and pooling functions shared by
#   depth_synthesis_surface.R   (compares depth-handling approaches)
#   depth_weighting_test.R      (compares weighting / variance approaches)
# Needs: dplyr, tidyr, purrr, metafor already loaded (the calling script does this).
# =============================================================================

# -----------------------------------------------------------------------------
# 1. STUDY-LEVEL EFFECT SIZES
# -----------------------------------------------------------------------------
# Composite concentration of one arm over 0..upto (increments cut at `upto`).
# Variance of the combined mean assumes independent errors between increments.
combine_arm <- function(inc, upto, use_bd) {
  len  <- pmax(pmin(inc$bottom, upto) - inc$top, 0)
  w    <- len * if (use_bd) inc$bd_reported else 1
  keep <- w > 0
  w    <- w[keep]
  c(m   = sum(w * inc$mean_conc[keep]) / sum(w),
    se2 = sum(w^2 * inc$sd_conc[keep]^2 / inc$n[keep]) / sum(w)^2)
}

# Absolute mean difference (g C / kg) and its sampling variance over 0..upto.
# Also returns the pieces other effect sizes need (arm means, squared SEs, n).
effect_at <- function(st, upto, use_bd) {
  ctl <- combine_arm(st$control,   upto, use_bd)
  trt <- combine_arm(st$treatment, upto, use_bd)
  tibble(yi = unname(trt["m"] - ctl["m"]), vi = unname(trt["se2"] + ctl["se2"]), depth = upto,
         m_ctl = unname(ctl["m"]), m_trt = unname(trt["m"]),
         se2_ctl = unname(ctl["se2"]), se2_trt = unname(trt["se2"]), n = st$control$n[1])
}

split_arms <- function(observed) {
  observed |> arrange(study_id, treatment, inc) |> group_split(study_id) |>
    map(function(d) list(id = d$study_id[1],
                         control = filter(d, treatment == "control"),
                         treatment = filter(d, treatment == "treatment")))
}

# Effect sizes a single study contributes under each depth-handling method
# (a method may drop the study)
study_estimates <- function(st, R, tol_frac, use_bd) {
  b       <- st$control$bottom                      # all schemes tile from 0, so bottoms = boundaries
  rows    <- list(first = effect_at(st, min(b), use_bd))
  if (any(abs(b - R) < 1e-6)) rows$exact <- effect_at(st, R, use_bd)
  cand <- b[abs(b - R) <= tol_frac * R + 1e-9]
  if (length(cand)) rows$tolerance <- effect_at(st, cand[which.min(abs(cand - R))], use_bd)
  if (max(b) >= R - 1e-9) rows$prorate <- effect_at(st, R, use_bd)
  rows$closest <- effect_at(st, b[which.min(abs(log(b / R)))], use_bd)
  bind_rows(rows, .id = "method") |> mutate(study_id = st$id)
}

# -----------------------------------------------------------------------------
# 2. POOLING: estimate the mean ABSOLUTE effect (g C / kg) at depth R
#    weighting =
#      "iv"      inverse-variance random-effects model (REML)
#      "equal"   unweighted mean, t-interval (OLS on log depth for method "closest")
#      "nweight" weights = n_c*n_t/(n_c+n_t) (replication only; no SD used), sandwich SE
#      "reg_iv"  inverse-variance meta-regression on the control-arm SOC, predicted at the
#                mean control SOC of the included studies
#      "lnrr"    random-effects model on ln response ratio, converted back to an absolute
#                change at the mean control SOC: C_ref * (exp(lnRR) - 1)
# -----------------------------------------------------------------------------
fit_method <- function(d, method, R, weighting) {
  d <- filter(d, is.finite(yi), is.finite(vi), vi > 0)
  k <- nrow(d)
  na <- tibble(est = NA_real_, lo = NA_real_, hi = NA_real_, tau2 = NA_real_)
  if (k < 3) return(na)
  use_mod <- method == "closest" && n_distinct(round(d$depth, 3)) >= 3

  if (weighting == "equal") {                       # no dependence of weights on concentration
    if (use_mod) {
      return(tryCatch({
        pr <- predict(lm(yi ~ log(depth), data = d), newdata = data.frame(depth = R), interval = "confidence")
        tibble(est = pr[1, "fit"], lo = pr[1, "lwr"], hi = pr[1, "upr"], tau2 = NA_real_)
      }, error = function(e) na))
    }
    se <- sd(d$yi) / sqrt(k); q <- qt(0.975, k - 1)
    return(tibble(est = mean(d$yi), lo = mean(d$yi) - q * se, hi = mean(d$yi) + q * se, tau2 = NA_real_))
  }

  if (weighting == "nweight") {                     # Hedges-style replication weights
    w   <- d$n / 2                                  # n_c*n_t/(n_c+n_t) with n_c = n_t = n
    est <- sum(w * d$yi) / sum(w)
    se  <- sqrt(sum(w^2 * (d$yi - est)^2)) / sum(w) * sqrt(k / (k - 1))   # sandwich SE of the weighted mean
    q   <- qt(0.975, k - 1)
    return(tibble(est = est, lo = est - q * se, hi = est + q * se, tau2 = NA_real_))
  }

  if (weighting == "reg_iv") {
    fit <- tryCatch(suppressWarnings(rma(yi ~ m_ctl, vi, data = d, method = "REML")), error = function(e) NULL)
    if (is.null(fit)) return(na)
    pr <- predict(fit, newmods = mean(d$m_ctl))
    return(tibble(est = pr$pred, lo = pr$ci.lb, hi = pr$ci.ub, tau2 = fit$tau2))
  }

  if (weighting == "lnrr") {
    d <- filter(d, m_trt > 0, m_ctl > 0)
    d$yl <- log(d$m_trt / d$m_ctl)
    d$vl <- d$se2_trt / d$m_trt^2 + d$se2_ctl / d$m_ctl^2          # delta-method variance of ln RR
    fit <- tryCatch(suppressWarnings(rma(yl, vl, data = d, method = "REML")), error = function(e) NULL)
    if (is.null(fit)) return(na)
    cref <- mean(d$m_ctl)
    return(tibble(est = cref * (exp(coef(fit)[[1]]) - 1),
                  lo  = cref * (exp(fit$ci.lb) - 1), hi = cref * (exp(fit$ci.ub) - 1), tau2 = fit$tau2))
  }

  fit_one <- function(meth) suppressWarnings(           # weighting == "iv"
    if (use_mod) rma(yi ~ log(depth), vi, data = d, method = meth)
    else         rma(yi, vi, data = d, method = meth))
  fit <- tryCatch(fit_one("REML"), error = function(e) tryCatch(fit_one("DL"), error = function(e) NULL))
  if (is.null(fit)) return(na)
  if (use_mod) {
    pr <- predict(fit, newmods = log(R))
    tibble(est = pr$pred, lo = pr$ci.lb, hi = pr$ci.ub, tau2 = fit$tau2)
  } else {
    tibble(est = coef(fit)[[1]], lo = fit$ci.lb, hi = fit$ci.ub, tau2 = fit$tau2)
  }
}
