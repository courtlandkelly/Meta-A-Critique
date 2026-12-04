# =============================================================================
# depth_weighting_test.R
#
# QUESTION: is the poor performance of inverse-variance (IV) weighting for
# ABSOLUTE effects an artifact of how "truth" was defined (an equal-weight mean
# of study effects), and which pooling approaches are defensible?
#
# Design - depth handling is held fixed so that only the pooling differs:
#   * studies are kept only if they report a boundary exactly at R ("exact",
#     no depth mismatch), R = 10 and 30 cm;
#   * two data-generating processes, so no estimator is favoured by the truth:
#       multiplicative  the effect scales with baseline SOC (ln RR ~ N(0.10, 0.10))
#                       -> true absolute effects are LARGER in high-SOC soils, and
#                          sampling variance (SD ~ mean) is also larger there
#       additive        the effect is a fixed change in g C / kg, independent of
#                       baseline SOC (mean 2.0, SD 1.0)
#                       -> weights and true effects are unrelated; any bias is
#                          then NOT caused by the weight/effect correlation
#   * every estimator is scored against several ESTIMANDS (what "truth" means):
#       E1  equal-weight mean of the included studies' true effects
#       E2  precision-weighted mean of the included studies' true effects, using
#           the weights an IV random-effects model targets: 1 / (true sampling
#           variance + estimated tau^2)
#   * estimators (see synthesis_helpers.R):
#       equal    unweighted mean, t-interval
#       iv       inverse-variance random effects (REML)
#       nweight  replication weights n_c*n_t/(n_c+n_t), sandwich SE
#       reg_iv   IV meta-regression on control SOC, predicted at the mean control SOC
#       lnrr     random effects on ln response ratio, back-converted to an absolute
#                change at the mean control SOC
#
# Usage:  Rscript depth_weighting_test.R <Rocci.csv> <output_dir> [depth_toy_sim.R path]
# =============================================================================

suppressPackageStartupMessages({ library(metafor) })

args       <- commandArgs(trailingOnly = TRUE)
rocci_path <- if (length(args) >= 1) args[1] else "Roccietal_GC-SOM-MA_data.csv"
base_out   <- if (length(args) >= 2) args[2] else "weighting_output"
sim_script <- if (length(args) >= 3) args[3] else "depth_toy_sim.R"

dir.create(base_out, showWarnings = FALSE, recursive = TRUE)
out_dir <- file.path(base_out, "sim")
invisible(capture.output(source(sim_script)))          # template, cfg, simulate_dataset(); quiet
source(file.path(dirname(sim_script), "synthesis_helpers.R"))
cat("\n================ WEIGHTING TEST ================\n")

wt <- list(
  n_studies      = 150,                 # per simulated meta-analysis (so R = 30 still keeps ~35 studies)
  n_rep          = 60,
  targets        = c(10, 30),
  dgps           = c("multiplicative", "additive"),
  additive_mean  = 2.0,                 # g C / kg; similar size to the multiplicative effect at 10 cm
  estimators     = c("equal", "iv", "nweight", "reg_iv", "lnrr"),
  seed           = 2026
)
est_labels <- c(equal = "Equal weights", iv = "Inverse-variance RE", nweight = "Replication weights (n)",
                reg_iv = "IV meta-regression on control SOC", lnrr = "ln RR pooled, back-converted")

run_dgp <- function(dgp) {
  cfg_s <- modifyList(cfg, list(n_studies = wt$n_studies, effect_mode = dgp,
                                effect_mean = c(multiplicative = 0.10, additive = wt$additive_mean)))
  map_dfr(seq_len(wt$n_rep), function(r) {
    set.seed(wt$seed + r)
    s    <- simulate_dataset(cfg_s)
    arms <- split_arms(s$observed)
    map_dfr(wt$targets, function(R) {
      d <- map_dfr(arms, study_estimates, R = R, tol_frac = 0.25, use_bd = TRUE) |>
        filter(method == "exact") |>
        left_join(s$truth_effects |> filter(ref_depth == R) |> select(study_id, d_conc, conc_ctl, conc_trt),
                  by = "study_id") |>
        left_join(select(s$study_params, study_id, cv, n_rep), by = "study_id")
      vstar <- d$cv^2 * (d$conc_trt^2 + d$conc_ctl^2) / d$n_rep   # true sampling variance of each study's effect
      fits  <- map_dfr(wt$estimators, function(e) bind_cols(fit_method(d, "exact", R, e), tibble(estimator = e)))
      tau2  <- fits$tau2[fits$estimator == "iv"]
      fits |> mutate(dgp = dgp, rep = r, R = R, k = nrow(d),
                     E1 = mean(d$d_conc),                                   # equal-weight estimand
                     E2 = weighted.mean(d$d_conc, 1 / (vstar + tau2)),      # precision-weighted estimand
                     cor_w_eff = cor(1 / vstar, d$d_conc))                  # do weights track true effects?
    })
  })
}

cat("Running", wt$n_rep, "replicates x", length(wt$dgps), "data-generating processes (",
    wt$n_studies, "studies each) ...\n")
res <- map_dfr(wt$dgps, run_dgp) |>
  mutate(estimator = factor(estimator, wt$estimators, est_labels[wt$estimators]),
         dgp = factor(dgp, wt$dgps))

summ <- res |>
  mutate(err1 = est - E1, err2 = est - E2, cov1 = lo <= E1 & hi >= E1) |>
  group_by(dgp, R, estimator) |>
  summarise(k_studies = round(mean(k)), E1 = round(mean(E1), 2), E2 = round(mean(E2), 2),
            est_mean = round(mean(est, na.rm = TRUE), 2),
            bias_vs_E1 = round(mean(err1, na.rm = TRUE), 2), rmse_vs_E1 = round(sqrt(mean(err1^2, na.rm = TRUE)), 2),
            coverage_vs_E1 = round(mean(cov1, na.rm = TRUE), 2),
            bias_vs_E2 = round(mean(err2, na.rm = TRUE), 2),
            cor_weight_effect = round(mean(cor_w_eff), 2), .groups = "drop")

options(width = 200)
cat("\nTruths are in g C / kg. E1 = equal-weight estimand, E2 = precision-weighted estimand.\n")
cat("cor_weight_effect = correlation, across studies, between IV weight and the TRUE effect.\n\n")
print(as.data.frame(arrange(summ, dgp, R, estimator)), row.names = FALSE)

write_csv(summ, file.path(base_out, "weighting_summary.csv"))
write_csv(res,  file.path(base_out, "weighting_replicates.csv"))
cat("\nDone. Files written to:", normalizePath(base_out), "\n")
