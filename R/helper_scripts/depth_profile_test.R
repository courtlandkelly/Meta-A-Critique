# =============================================================================
# depth_profile_test.R
#
# QUESTION: when the aim is HOW the treatment effect varies with depth, which
# way of using studies that report several depth increments recovers the true
# effect profile best?
#
# Target (estimand): the true treatment effect on SOC concentration (g C / kg) in
# fixed layers 0-10, 10-30, 30-60 and 60-100 cm, averaged over the studies that
# report >= 2 increments within 0-100 cm (equal-weight mean of their true layer
# effects, computed from the 1 cm truth).
#
# Data: only increments whose bottom is <= 100 cm, and only studies that report
# >= 2 such increments (a single increment says nothing about change with depth).
# Each increment gives an observed effect  yi = treatment mean - control mean.
#
# Methods (all use unweighted pooling; see depth_weighting_test.R for why):
#   A_mid        layer-by-layer pooling; an increment is assigned to the layer that holds its
#                midpoint (the common "bin it" approach); several increments of one study in
#                the same layer are averaged first
#   A_contained  as A_mid, but only increments lying entirely inside a layer are used
#   B_loglin     meta-regression  yi ~ log(midpoint depth); layer effect = fitted curve
#                averaged over the layer
#   B_quad       as B_loglin with a log(depth)^2 term
#   C_layer      "layer model": each increment's effect is the thickness-weighted average of the
#                layer effects it spans (yi = sum_l overlap_il / thickness_i * theta_l), fitted by
#                least squares - uses thick increments correctly instead of forcing them into a bin
# Intervals for B and C use study-clustered (CR1) robust standard errors with a t distribution,
# df = number of studies - 1; A uses a t interval on study means.
#
# Usage:  Rscript depth_profile_test.R <Rocci.csv> <output_dir> [depth_toy_sim.R path]
# =============================================================================

suppressPackageStartupMessages({ library(tidyverse) })

args       <- commandArgs(trailingOnly = TRUE)
rocci_path <- if (length(args) >= 1) args[1] else "Data/Roccietal_GC-SOM-MA_data.csv"
base_out   <- if (length(args) >= 2) args[2] else "Output/profile_output"
sim_script <- if (length(args) >= 3) args[3] else "R/helper_scripts/depth_toy_sim.R"

dir.create(base_out, showWarnings = FALSE, recursive = TRUE)
out_dir <- file.path(base_out, "sim")
invisible(capture.output(source(sim_script)))          # template, cfg, simulate_dataset(); quiet
cat("\n================ DEPTH-PROFILE TEST ================\n")

pt <- list(
  n_studies = 150,
  n_rep     = as.integer(Sys.getenv("PT_REPS", "30")),   # replicates per scenario (~3 s each)
  scenarios = c("surface", "uniform", "reversal"),    # true shape of the effect with depth
  breaks    = c(0, 10, 30, 60, 100),                  # layers whose effects are estimated
  seed      = 2026
)
lo <- head(pt$breaks, -1); hi <- tail(pt$breaks, -1); L <- length(lo)
layer_lab <- paste0(lo, "-", hi, " cm")
method_levels <- c("A_mid", "A_contained", "B_loglin", "B_quad", "C_layer")

# ---- cluster-robust OLS (CR1) -------------------------------------------------
cr_ols <- function(X, y, cl) {
  XtXi <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
  if (is.null(XtXi)) return(NULL)
  b <- XtXi %*% crossprod(X, y); e <- drop(y - X %*% b)
  G <- length(unique(cl)); n <- length(y); p <- ncol(X)
  if (G < p + 2) return(NULL)
  meat <- Reduce(`+`, lapply(split(seq_along(y), cl), function(ix) {
    s <- crossprod(X[ix, , drop = FALSE], e[ix]); s %*% t(s) }))
  list(b = b, V = XtXi %*% meat %*% XtXi * (G / (G - 1)) * ((n - 1) / (n - p)), df = G - 1)
}
lincomb <- function(fit, cvec) {                      # estimate and 95% CI of c'b
  est <- sum(cvec * fit$b); se <- sqrt(drop(t(cvec) %*% fit$V %*% cvec)); q <- qt(0.975, fit$df)
  c(est = est, lo = est - q * se, hi = est + q * se)
}
na3 <- c(est = NA_real_, lo = NA_real_, hi = NA_real_)

# ---- one simulated dataset -> increment table, truth, estimates ---------------
one_dataset <- function(s) {
  inc <- s$observed |> filter(bottom <= 100) |>
    select(study_id, inc, top, bottom, thickness, treatment, mean_conc) |>
    pivot_wider(names_from = treatment, values_from = mean_conc) |>
    mutate(yi = treatment - control, mid = (top + bottom) / 2) |>
    group_by(study_id) |> filter(n() >= 2) |> ungroup()
  ids <- unique(inc$study_id)
  if (length(ids) < 15) return(NULL)

  # truth: BD-weighted composite per arm in each layer, effect = trt - ctl, mean over included studies
  truth <- map_dfr(seq_len(L), function(l) {
    s$truth_all |> filter(study_id %in% ids, z_top >= lo[l], z_bot <= hi[l]) |>
      group_by(study_id) |>
      summarise(eff = sum(bd_trt * conc_trt) / sum(bd_trt) - sum(bd_ctl * conc_ctl) / sum(bd_ctl), .groups = "drop") |>
      summarise(layer = l, truth = mean(eff))
  })

  # overlap fractions (thickness-weighted share of each increment lying in each layer)
  Fm <- sapply(seq_len(L), function(l) pmax(pmin(inc$bottom, hi[l]) - pmax(inc$top, lo[l]), 0) / inc$thickness)
  cl <- inc$study_id
  zl <- lapply(seq_len(L), function(l) seq(lo[l] + 0.5, hi[l] - 0.5, by = 1))   # 1 cm grid in each layer

  res <- list()
  # A: layer-by-layer pooling of study means
  pool_layer <- function(assign_mat, method) {
    map_dfr(seq_len(L), function(l) {
      d <- inc[assign_mat[, l], ] |> group_by(study_id) |> summarise(y = mean(yi), .groups = "drop")
      k <- nrow(d)
      if (k < 3) return(tibble(method = method, layer = l, est = NA_real_, lo = NA_real_, hi = NA_real_, k = k))
      se <- sd(d$y) / sqrt(k); q <- qt(0.975, k - 1)
      tibble(method = method, layer = l, est = mean(d$y), lo = mean(d$y) - q * se, hi = mean(d$y) + q * se, k = k)
    })
  }
  mid_mat  <- sapply(seq_len(L), function(l) inc$mid >= lo[l] & inc$mid < hi[l] | (l == L & inc$mid == hi[l]))
  cont_mat <- sapply(seq_len(L), function(l) inc$top >= lo[l] - 1e-9 & inc$bottom <= hi[l] + 1e-9)
  res$A_mid <- pool_layer(mid_mat, "A_mid"); res$A_contained <- pool_layer(cont_mat, "A_contained")

  # B: meta-regression on log midpoint
  lm_ <- log(inc$mid)
  for (m in c("B_loglin", "B_quad")) {
    X <- if (m == "B_loglin") cbind(1, lm_) else cbind(1, lm_, lm_^2)
    fit <- cr_ols(X, inc$yi, cl)
    res[[m]] <- map_dfr(seq_len(L), function(l) {
      cv <- if (m == "B_loglin") c(1, mean(log(zl[[l]]))) else c(1, mean(log(zl[[l]])), mean(log(zl[[l]])^2))
      v <- if (is.null(fit)) na3 else lincomb(fit, cv)
      tibble(method = m, layer = l, est = v[["est"]], lo = v[["lo"]], hi = v[["hi"]], k = length(ids))
    })
  }

  # C: layer model, yi = sum_l F_il theta_l
  fitC <- if (qr(Fm)$rank == L) cr_ols(Fm, inc$yi, cl) else NULL
  res$C_layer <- map_dfr(seq_len(L), function(l) {
    cv <- replace(numeric(L), l, 1); v <- if (is.null(fitC)) na3 else lincomb(fitC, cv)
    tibble(method = "C_layer", layer = l, est = v[["est"]], lo = v[["lo"]], hi = v[["hi"]], k = n_distinct(inc$study_id[Fm[, l] > 0]))
  })

  bind_rows(res) |> left_join(truth, by = "layer") |>
    mutate(n_studies_incl = length(ids), n_incr = nrow(inc))
}

run_scenario <- function(scn) {
  cfg_s <- modifyList(cfg, list(n_studies = pt$n_studies, effect_shape = scn))
  map_dfr(seq_len(pt$n_rep), function(r) {
    set.seed(pt$seed + r)
    out <- one_dataset(simulate_dataset(cfg_s))
    if (is.null(out)) NULL else mutate(out, rep = r, scenario = scn)
  })
}

cat("Running", pt$n_rep, "replicates x", length(pt$scenarios), "scenarios (", pt$n_studies, "studies each) ...\n")
reps <- map_dfr(pt$scenarios, run_scenario) |>
  mutate(method = factor(method, method_levels), layer_lab = factor(layer_lab[layer], layer_lab),
         scenario = factor(scenario, pt$scenarios))
write_csv(reps, file.path(base_out, "profile_replicates.csv"))

summ <- reps |> group_by(scenario, layer_lab, method) |>
  summarise(truth = round(mean(truth), 2),
            pct_estimable = round(100 * mean(is.finite(est)), 0),
            est_mean = round(mean(est, na.rm = TRUE), 2),
            bias = round(mean(est - truth, na.rm = TRUE), 2),
            rmse = round(sqrt(mean((est - truth)^2, na.rm = TRUE)), 2),
            coverage = round(mean(lo <= truth & truth <= hi, na.rm = TRUE), 2),
            mean_k = round(mean(k), 0), .groups = "drop")
write_csv(summ, file.path(base_out, "profile_summary.csv"))
cat("\nStudies with >= 2 increments within 0-100 cm per dataset: mean",
    round(mean(distinct(reps, scenario, rep, n_studies_incl)$n_studies_incl), 1), "of", pt$n_studies, "\n")
cat("Truth and estimates in g C / kg. bias = mean(est - truth); coverage = share of 95% CIs holding the truth.\n\n")
print(as.data.frame(summ), row.names = FALSE)
cat("\nDone. Files written to:", normalizePath(base_out), "\n")
