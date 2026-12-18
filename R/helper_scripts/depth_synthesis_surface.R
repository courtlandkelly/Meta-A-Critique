# =============================================================================
# depth_synthesis_surface.R
#
# QUESTION: a synthesis wants the treatment effect on "surface soil" (0-10 or
# 0-30 cm) as an ABSOLUTE change in SOC concentration (g C / kg soil), and is
# not interested in how the effect varies with depth. Studies report different
# depth increments. Which way of handling that gets closest to the truth, and
# how many studies does each way throw away?
#
# Uses the toy data from depth_toy_sim.R (sourced below), where the true
# 0-R cm effect of every study is known.
#
# Five depth-handling approaches, each applied to the absolute mean difference
# (treatment - control, g C / kg) and each analysed two ways:
#   iv     inverse-variance random-effects model (REML) - the usual meta-analysis
#   equal  equal weights (plain mean, or OLS for method E) with t-intervals.
# WHY BOTH: the sampling variance of an ABSOLUTE difference grows with baseline
# SOC (SD is roughly proportional to the mean), so inverse-variance weights favour
# low-SOC sites - which have the smallest absolute effects - and pull the pooled
# effect down regardless of how depth is handled.
#   first      A. Take each study's first (surface) increment as reported,
#                 whatever its depth. Nothing is excluded or adjusted.
#   exact      B. Keep only studies with an increment boundary exactly at R;
#                 combine increments from 0 to R.
#   tolerance  C. Keep studies with a boundary within +/- tol_frac of R and
#                 treat that depth as R.
#   prorate    D. Keep studies whose deepest increment reaches R; if an
#                 increment straddles R, include only the part above R
#                 (assumes SOC is uniform within that increment).
#   closest    E. Keep every study: use the cumulative 0-b effect at the
#                 boundary b closest to R, then fit a meta-regression on
#                 log(b) and predict the effect at R.
# Increments are combined with weights = thickness x reported bulk density
# (set use_bd = FALSE to use thickness only).
#
# Usage:  Rscript depth_synthesis_surface.R <Rocci.csv> <output_dir> [depth_toy_sim.R path]
# Needs:  everything depth_toy_sim.R needs, plus metafor
# =============================================================================

suppressPackageStartupMessages({ library(metafor) })

args       <- commandArgs(trailingOnly = TRUE)
rocci_path <- if (length(args) >= 1) args[1] else "Data/Roccietal_GC-SOM-MA_data.csv"
base_out   <- if (length(args) >= 2) args[2] else "Output/synthesis_output"
sim_script <- if (length(args) >= 3) args[3] else "R/helper_scripts/depth_toy_sim.R"

dir.create(base_out, showWarnings = FALSE, recursive = TRUE)
out_dir <- file.path(base_out, "sim")        # where depth_toy_sim.R writes its outputs
source(sim_script)                           # builds the template, cfg, simulate_dataset(), `sim`, ...
cat("\n================ SYNTHESIS COMPARISON ================\n")

# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------
syn <- list(
  target_depths = c(10, 30),     # cm; "surface soil" definitions to compare
  tol_frac      = 0.25,          # method C: accept boundaries within +/- 25% of R
  use_bd        = TRUE,          # weight combined increments by thickness x reported BD
  n_rep         = 50,            # simulated datasets per scenario (raise for smoother estimates; ~2 min per 25)
  weightings    = c("iv", "equal"),
  scenarios     = c("surface", "uniform", "reversal"),   # true shape of the effect with depth
  seed          = 2026
)
weight_labels <- c(iv = "Inverse-variance RE", equal = "Equal weights")
method_levels <- c("first", "exact", "tolerance", "prorate", "closest")
method_labels <- c(first     = "A. First increment, any depth",
                   exact     = "B. Exact 0-R only",
                   tolerance = "C. Boundary within tolerance",
                   prorate   = "D. Prorated to R",
                   closest   = "E. Closest depth + meta-regression")

# -----------------------------------------------------------------------------
# 1-2. STUDY-LEVEL EFFECT SIZES AND POOLING FUNCTIONS (shared with depth_weighting_test.R)
# -----------------------------------------------------------------------------
source(file.path(dirname(sim_script), "synthesis_helpers.R"))

# Run every method at every target depth on one simulated dataset
synthesize <- function(sim_r, targets, tol_frac, use_bd) {
  arms <- split_arms(sim_r$observed)
  map_dfr(targets, function(R) {
    est   <- map_dfr(arms, study_estimates, R = R, tol_frac = tol_frac, use_bd = use_bd)
    truth <- filter(sim_r$truth_effects, ref_depth == R)
    map_dfr(method_levels, function(m) {
      d <- filter(est, method == m)
      map_dfr(syn$weightings, function(wt)
        bind_cols(fit_method(d, m, R, wt),
                  tibble(method = m, weighting = wt, R = R, n_studies = nrow(d),
                         mean_depth_used = if (nrow(d)) mean(d$depth) else NA_real_,
                         true_all  = mean(truth$d_conc),     # true mean effect, ALL studies
                         true_incl = if (nrow(d)) mean(truth$d_conc[truth$study_id %in% d$study_id]) else NA_real_)))
    })
  })
}

# -----------------------------------------------------------------------------
# 3. HOW MANY STUDIES SURVIVE AS A FUNCTION OF THE TARGET DEPTH?
#    (expected share of studies, from the scheme libraries - no simulation noise)
# -----------------------------------------------------------------------------
retention <- function(lib, w, Rs, tol) {
  w <- w / sum(w)
  map_dfr(Rs, function(R) tibble(
    R = R,
    `exact boundary at R`   = sum(w[map_lgl(lib$bounds, ~ any(abs(.x - R) < 1e-6))]),
    `boundary within tol.`  = sum(w[map_lgl(lib$bounds, ~ any(abs(.x - R) <= tol * R + 1e-9))]),
    `reaches R (prorate)`   = sum(w[map_dbl(lib$bounds, max) >= R - 1e-9])))
}
Rs <- c(5, 10, 15, 20, 25, 30, 40, 50, 60, 75, 100)
ret <- bind_rows(
  retention(emp_schemes, emp_schemes$n_profiles, Rs, syn$tol_frac) |> mutate(source = "Rocci profiles only"),
  retention(scheme_lib,  scheme_lib$weight,      Rs, syn$tol_frac) |> mutate(source = "Toy library (Rocci + literature)")
) |> pivot_longer(-c(R, source), names_to = "rule", values_to = "share")

cat("\nShare of studies kept by each rule (Rocci profiles only):\n")
retained_table <- ret |> filter(#source == "Rocci profiles only", 
              R %in% c(10, 20, 30, 50, 100)) |>
  mutate(share = sprintf("%.0f%%", 100 * share)) |> pivot_wider(names_from = rule, values_from = share) |> print()

retained_table <- as.data.frame(retained_table)
write.csv(retained_table, file = "Output/method_observation_retained.csv")
# -----------------------------------------------------------------------------
# 4. ONE DATASET (the one depth_toy_sim.R just made): estimates vs truth
# -----------------------------------------------------------------------------
sim <- list(cfg = cfg, scheme_lib = scheme_lib, study_params = study_params,
            truth = truth_all, observed = observed, truth_effects = truth_effects)

single <- synthesize(sim, syn$target_depths, syn$tol_frac, syn$use_bd) |>
  mutate(method = factor(method, method_levels, method_labels[method_levels]),
         weighting = factor(weighting, names(weight_labels), weight_labels))
cat("\nSingle simulated dataset (", cfg$n_studies, " studies). Truth = true mean 0-R effect, g C / kg:\n", sep = "")
single |> arrange(R, weighting, method) |> transmute(R, weighting, method, studies = n_studies, depth_used_cm = round(mean_depth_used, 1),
                    estimate = round(est, 2), ci = sprintf("[%.2f, %.2f]", lo, hi), truth = round(true_all, 2)) |>
  as.data.frame() |> print(row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. REPLICATED SIMULATION: bias, RMSE, coverage, retention
#    The same seeds are reused across scenarios, so only the true shape of the
#    treatment effect with depth differs between them.
# -----------------------------------------------------------------------------
run_scenario <- function(scn) {
  cfg_s <- modifyList(cfg, list(effect_shape = scn))
  map_dfr(seq_len(syn$n_rep), function(r) {
    set.seed(syn$seed + r)
    synthesize(simulate_dataset(cfg_s), syn$target_depths, syn$tol_frac, syn$use_bd) |>
      mutate(rep = r, scenario = scn)
  })
}
cat("\nRunning", syn$n_rep, "replicates x", length(syn$scenarios), "scenarios ...\n")
reps <- map_dfr(syn$scenarios, run_scenario) |>
  mutate(method = factor(method, method_levels), scenario = factor(scenario, syn$scenarios),
         weighting = factor(weighting, names(weight_labels), weight_labels))

summ <- reps |>
  mutate(err = est - true_all, covered = lo <= true_all & hi >= true_all) |>
  group_by(scenario, R, method, weighting) |>
  summarise(pct_studies_used = round(100 * mean(n_studies) / cfg$n_studies),
            depth_used_cm    = round(mean(mean_depth_used, na.rm = TRUE), 1),
            true_mean        = round(mean(true_all), 2),
            est_mean         = round(mean(est, na.rm = TRUE), 2),
            bias             = round(mean(err, na.rm = TRUE), 2),
            rmse             = round(sqrt(mean(err^2, na.rm = TRUE)), 2),
            coverage_95      = round(mean(covered, na.rm = TRUE), 2),
            pct_fits_ok      = round(100 * mean(!is.na(est))),
            .groups = "drop")

cat("\nResults (bias/RMSE in g C / kg; truth = mean true 0-R effect across all studies):\n")
print(as.data.frame(summ), row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. OUTPUTS
# -----------------------------------------------------------------------------
write_csv(summ,   file.path(base_out, "synthesis_summary.csv"))
write_csv(reps,   file.path(base_out, "synthesis_replicates.csv"))
write_csv(ret,    file.path(base_out, "retention_by_target_depth.csv"))
write_csv(single, file.path(base_out, "synthesis_single_dataset.csv"))

lab <- function(x) factor(x, method_levels, method_labels[method_levels])

# Fig A: how many studies survive vs target depth
pA <- ggplot(ret, aes(R, 100 * share, colour = rule)) +
  geom_line(linewidth = 0.8) + geom_point() +
  geom_vline(xintercept = syn$target_depths, linetype = 3, colour = "grey40") +
  facet_wrap(~ source) + scale_x_continuous(breaks = Rs) +
  labs(x = "Target depth R (cm)", y = "% of studies kept", colour = NULL,
       title = "How many studies each rule keeps, by target depth") +
  theme_bw() + theme(legend.position = "bottom")
pA
ggsave(file.path(base_out, "figA_retention_vs_target_depth.png"), pA, width = 10, height = 4.5, dpi = 150)

# Fig B: estimation error by method, scenario and target depth
pB <- reps |> mutate(err = est - true_all, method = lab(method)) |>
  ggplot(aes(method, err, fill = weighting)) +
  geom_hline(yintercept = 0, colour = "red") +
  geom_boxplot(outlier.size = 0.6, position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("grey75", "steelblue3")) +
  facet_grid(scenario ~ R, labeller = labeller(R = function(x) paste0("R = ", x, " cm"),
                                                scenario = function(x) paste("true effect:", x))) +
  labs(x = NULL, y = "Estimate - true mean effect (g C / kg soil)", fill = NULL,
       title = "Error of the pooled absolute effect on surface soil",
       subtitle = paste(syn$n_rep, "simulated datasets of", cfg$n_studies, "studies per panel")) +
  theme_bw() + scale_x_discrete(labels = function(x) vapply(x, function(l) paste(strwrap(l, 14), collapse = "\n"), character(1))) +
  theme(axis.text.x = element_text(size = 7.5), legend.position = "bottom")
ggsave(file.path(base_out, "figB_error_by_method.png"), pB, width = 11, height = 8, dpi = 150)

# Fig C: the single dataset, estimates with CIs against the truth
pC <- ggplot(single, aes(est, method, colour = weighting)) +
  geom_vline(aes(xintercept = true_all), colour = "red") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("grey40", "steelblue3")) +
  facet_wrap(~ R, ncol = 1, scales = "free_x", labeller = labeller(R = function(x) paste0("R = ", x, " cm"))) +
  labs(x = "Pooled effect (g C / kg soil); red line = truth", y = NULL, colour = NULL,
       title = "One simulated dataset") + theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(base_out, "figC_single_dataset.png"), pC, width = 9, height = 6, dpi = 150)

cat("\nDone. Files written to:", normalizePath(base_out), "\n")
