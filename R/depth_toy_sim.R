# =============================================================================
# depth_toy_sim.R
#
# Toy soil-C data for testing depth-harmonization methods in meta-analysis.
#
#   1. Use the Rocci et al. (GC-SOM-MA) dataset as a TEMPLATE for:
#        - which depth increments studies actually report (depth-scheme library)
#        - realistic control SOC concentration (g C / kg soil) and how it
#          declines with depth
#        - realistic bulk density, replicate numbers and between-replicate CV
#   2. Simulate a "truth" at 1 cm resolution (0-200 cm) for a control and a
#      treatment arm, with a depth-dependent treatment effect you choose.
#   3. Aggregate the 1 cm truth into the increments each toy study "reports"
#      (mass-weighted composite concentration, bulk density, stock) and add
#      sampling noise.
#   4. Compute the TRUE absolute effects at reference depths (e.g. 0-30 cm)
#      to benchmark whatever synthesis method you test next.
#
# Usage:  Rscript depth_toy_sim.R <path/to/Rocci.csv> <output_dir>
#   or source() it in R after editing `rocci_path` / `out_dir` below.
# Needs:  dplyr, tidyr, purrr, readr, ggplot2   (R >= 4.1 for |>)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2)
})

args       <- commandArgs(trailingOnly = TRUE)
# (if another script that source()s this one has already set these, they are respected)
if (!exists("rocci_path")) rocci_path <- if (length(args) >= 1) args[1] else "Roccietal_GC-SOM-MA_data.csv"
if (!exists("out_dir"))    out_dir    <- if (length(args) >= 2) args[2] else "toy_depth_output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 0. SETTINGS  (everything you are likely to want to change lives here)
# -----------------------------------------------------------------------------
cfg <- list(
  seed        = 42,
  n_studies   = 80,       # number of toy studies (one control + one treatment each)
  max_depth   = 200,      # cm; depth of the 1 cm truth
  ref_depths  = c(10, 30, 50, 100),  # cm; depths at which true effects are summarised

  # --- depth schemes reported by studies ---
  scheme_source = "both",  # "empirical" (Rocci only), "standard" (literature list), "both"
  std_share     = 0.25,    # if "both": share of sampling weight given to the standard list
  min_increments = 1,      # set to 2 to force every study to report >= 2 increments

  # --- control SOC profile: C(z) = C0 * [floor + (1 - floor) * exp(-k z)] ---
  floor_frac  = NA,        # deep-soil SOC as a fraction of surface SOC. NA = estimate from Rocci
                           # (jointly with k); set a number (0-1) to fix it instead
  k_cv        = 0.25,      # ASSUMPTION: between-study CV of the decay rate k (too noisy to estimate)

  # --- bulk density (g/cm3): BD(z) = BD0 + delta * (1 - exp(-z / zscale)) ---
  bd_deep_delta = 0.25,    # ASSUMPTION: BD increase from surface to depth
  bd_zscale     = 40,
  bd_valid      = c(0.3, 1.9),  # Rocci Soil_Bd values outside this are treated as errors
  bd_trt_frac   = 0,       # fractional change in BD under treatment at the surface (0 = none)
  bd_report_cv  = 0.05,    # noise on the BD "reported" with each increment

  # --- treatment effect: effect(z) = amp * shape(z) ---
  effect_mode   = "multiplicative",  # "multiplicative": amp is a ln response ratio
                                      # "additive":       amp is a change in g C / kg
  effect_shape  = "surface",  # "surface" (decays w/ depth), "uniform", "reversal" (+ at top, - below), "deep"
  effect_zscale = 20,         # cm; e-folding depth for the shapes above
  effect_mean   = c(multiplicative = 0.10, additive = 1.5),
  effect_sd     = c(multiplicative = 0.10, additive = 1.0),  # between-study SD of amp

  # --- measurement noise on reported increment means ---
  obs_noise = TRUE,
  cv_bounds = c(0.03, 0.80)
)
set.seed(cfg$seed)

# -----------------------------------------------------------------------------
# 1. READ ROCCI DATA AND RECOVER INCREMENT TOP / BOTTOM
#    Deep_depth = bottom of increment; Soil_Depth = thickness  =>  top = bottom - thickness
# -----------------------------------------------------------------------------
rocci <- read_csv(rocci_path, show_col_types = FALSE, guess_max = 5000) |>
  mutate(
    depth_bottom = Deep_depth,
    thickness    = Soil_Depth,
    depth_top    = round(Deep_depth - Soil_Depth, 3)    # round away floating-point noise (e.g. 12.3 - 7.2)
  ) |>
  # PROFILE ID: one sampling unit = study ID x experiment x experiment length x site.
  # ID + Exp_N alone is too coarse (e.g. one study reports 35 sites under one ID/Exp_N), so a
  # given increment would carry many different control values. Rows come in file order, so
  # within each ID/Exp_N/Exp_Length/increment the n-th distinct control value is assigned
  # site index n; the same index at the next increment is taken to be the same site.
  group_by(ID, Exp_N, Exp_Length, depth_top, depth_bottom) |>
  mutate(site_idx = match(Total_cntrl_final, unique(Total_cntrl_final))) |>
  ungroup() |>
  mutate(profile_id = paste(ID, Exp_N, Exp_Length, site_idx, sep = "_"))

cat("Rocci rows:", nrow(rocci), "| profiles:", n_distinct(rocci$profile_id),
    "| rows with no depth info:", sum(is.na(rocci$depth_top)), "\n")

# QC: does each profile's set of increments tile the soil continuously from 0 cm?
profile_qc <- rocci |>
  filter(!is.na(depth_top), !is.na(depth_bottom)) |>
  distinct(profile_id, depth_top, depth_bottom) |>
  arrange(profile_id, depth_top, depth_bottom) |>
  group_by(profile_id) |>
  mutate(gap = depth_top - lag(depth_bottom, default = 0)) |>   # 0 = contiguous; >0 gap; <0 overlap
  summarise(n_inc = n(), deepest = max(depth_bottom),
            tiles_from_surface = all(abs(gap) < 1e-6), .groups = "drop")

cat("Profiles that tile contiguously from 0 cm:", sum(profile_qc$tiles_from_surface), "of", nrow(profile_qc),
    "(the rest start below 0, have gaps, or have nested/overlapping increments)\n")

# -----------------------------------------------------------------------------
# 2a. DEPTH-SCHEME LIBRARY
# -----------------------------------------------------------------------------
bounds_label <- function(b) paste(b, collapse = "-")

emp_schemes <- rocci |>
  semi_join(filter(profile_qc, tiles_from_surface), by = "profile_id") |>
  distinct(profile_id, depth_bottom) |>
  arrange(profile_id, depth_bottom) |>
  group_by(profile_id) |>
  summarise(bounds = list(c(0, depth_bottom)), .groups = "drop") |>
  mutate(scheme_label = map_chr(bounds, bounds_label)) |>
  group_by(scheme_label) |>
  summarise(bounds = bounds[1], n_profiles = n(), .groups = "drop") |>
  mutate(source = "rocci", weight_raw = n_profiles / sum(n_profiles))

# Increments commonly reported in the wider literature (edit freely)
std_bounds <- list(
  c(0, 10), c(0, 15), c(0, 20), c(0, 30),
  c(0, 10, 20), c(0, 10, 20, 30), c(0, 5, 10, 20), c(0, 15, 30), c(0, 10, 30),
  c(0, 30, 100), c(0, 30, 60, 100), c(0, 20, 40, 60, 80, 100), c(0, 10, 20, 40, 60, 100),
  c(0, 25, 50, 75, 100), c(0, 10, 30, 50, 100),
  c(0, 5, 15, 30, 60, 100, 200)                      # GlobalSoilMap standard depths
)
std_schemes <- tibble(bounds = std_bounds) |>
  mutate(scheme_label = map_chr(bounds, bounds_label), n_profiles = NA_integer_,
         source = "standard", weight_raw = 1 / n())

scheme_lib <- switch(cfg$scheme_source,
  empirical = emp_schemes |> mutate(weight = weight_raw),
  standard  = std_schemes |> mutate(weight = weight_raw),
  both      = bind_rows(emp_schemes |> mutate(weight = weight_raw * (1 - cfg$std_share)),
                        std_schemes |> mutate(weight = weight_raw * cfg$std_share)),
  stop("scheme_source must be 'empirical', 'standard' or 'both'")
) |>
  mutate(n_increments = map_int(bounds, ~ length(.x) - 1L),
         deepest = map_dbl(bounds, max)) |>
  filter(n_increments >= cfg$min_increments, deepest <= cfg$max_depth) |>
  group_by(scheme_label) |>                            # merge a scheme that appears in both lists
  summarise(bounds = bounds[1], n_increments = n_increments[1], deepest = deepest[1],
            weight = sum(weight), source = paste(unique(source), collapse = "+"), .groups = "drop") |>
  mutate(weight = weight / sum(weight), scheme_id = row_number())

cat("Depth schemes in library:", nrow(scheme_lib), "\n")

# -----------------------------------------------------------------------------
# 2b. CONTROL SOC PROFILE TEMPLATE  (gC/kg soil rows only)
#     Same functional form as the truth is fitted so the template and the
#     simulation are consistent:  log C_ij = log C0_i + log g(mid_ij; k)
#     with a pooled k estimated from within-profile depth contrasts.
# -----------------------------------------------------------------------------
g_shape <- function(z, k, f) f + (1 - f) * exp(-k * z)

ctrl <- rocci |>
  filter(Response_units == "gC/kg soil", !is.na(depth_top),
         !is.na(Total_cntrl_final), Total_cntrl_final > 0) |>
  select(profile_id, depth_top, depth_bottom, Total_cntrl_final,
         Total_cntrl_err_final, Total_cntrl_N) |>
  distinct(profile_id, depth_top, depth_bottom, .keep_all = TRUE) |>   # one control value per profile x increment
  mutate(mid = (depth_top + depth_bottom) / 2, logC = log(Total_cntrl_final))

# Joint estimate of decay rate k and floor fraction f from within-profile depth
# contrasts (profile intercepts are profiled out). Uses only profiles that tile
# contiguously from the surface and have >= 2 distinct increment midpoints.
# Check: every profile now has exactly one control value per increment
stopifnot(!anyDuplicated(ctrl[, c("profile_id", "depth_top", "depth_bottom")]))

fit_decay <- function(dat, f_fixed = NA) {
  multi <- dat |> group_by(profile_id) |> filter(n_distinct(mid) >= 2) |> ungroup()
  sse <- function(k, f) {
    r <- multi$logC - log(g_shape(multi$mid, k, f))
    sum(tapply(r, multi$profile_id, function(x) sum((x - mean(x))^2)))
  }
  if (is.na(f_fixed)) {
    grid <- expand.grid(k = exp(seq(log(0.003), log(0.3), length.out = 40)), f = seq(0, 0.9, 0.05))
    grid$sse <- mapply(sse, grid$k, grid$f)
    best <- grid[which.min(grid$sse), ]
    fit <- optim(c(log(best$k), qlogis(min(max(best$f, 0.01), 0.99))),
                 function(p) sse(exp(p[1]), plogis(p[2])), method = "Nelder-Mead")
    out <- list(k = exp(fit$par[1]), f = plogis(fit$par[2]))
  } else {
    out <- list(k = optimize(function(k) sse(k, f_fixed), c(0.002, 0.3))$minimum, f = f_fixed)
  }
  c(out, n_multi = n_distinct(multi$profile_id))
}
ctrl_fit <- ctrl |> semi_join(filter(profile_qc, tiles_from_surface), by = "profile_id")
dec     <- fit_decay(ctrl_fit, cfg$floor_frac)
floor_f <- dec$f

c0_tab <- ctrl |>
  mutate(logC0 = logC - log(g_shape(mid, dec$k, floor_f))) |>
  group_by(profile_id) |> summarise(logC0 = mean(logC0), .groups = "drop")
c0_par <- list(meanlog = mean(c0_tab$logC0), sdlog = sd(c0_tab$logC0))

cat(sprintf("Control SOC template: k = %.4f /cm, floor = %.2f of surface (from %d multi-increment profiles) | C0 ~ lnN(%.2f, %.2f) => median %.1f g/kg\n",
            dec$k, dec$f, dec$n_multi, c0_par$meanlog, c0_par$sdlog, exp(c0_par$meanlog)))

# --- bulk density, replicates, CV, and (for reference) empirical lnRR -------
bd_pool <- rocci |> filter(!is.na(Soil_Bd), Soil_Bd >= cfg$bd_valid[1], Soil_Bd <= cfg$bd_valid[2]) |>
  distinct(profile_id, Soil_Bd) |> pull(Soil_Bd)
bd_par <- list(mean = mean(bd_pool), sd = sd(bd_pool))

n_pool  <- ctrl |> filter(!is.na(Total_cntrl_N), Total_cntrl_N >= 2) |> pull(Total_cntrl_N)
cv_pool <- ctrl |> mutate(cv = Total_cntrl_err_final / Total_cntrl_final) |>
  filter(is.finite(cv), cv >= cfg$cv_bounds[1], cv <= cfg$cv_bounds[2]) |> pull(cv)

lnrr_top <- rocci |>
  filter(Response_units == "gC/kg soil", depth_top == 0, Total_trt_final > 0, Total_cntrl_final > 0) |>
  mutate(lnrr = log(Total_trt_final / Total_cntrl_final)) |> pull(lnrr)

cat(sprintf("BD pool: n=%d profiles, mean %.2f (sd %.2f) | replicates median %g | CV median %.2f\n",
            length(bd_pool), bd_par$mean, bd_par$sd, median(n_pool), median(cv_pool)))
cat(sprintf("Reference only - empirical surface (top = 0) lnRR across Rocci rows: mean %.3f, SD %.3f (SD includes sampling error)\n",
            mean(lnrr_top), sd(lnrr_top)))

# -----------------------------------------------------------------------------
# 3. TRUTH GENERATOR (1 cm layers)
# -----------------------------------------------------------------------------
effect_shape_fun <- function(shape, L) {
  switch(shape,
    surface  = function(z) exp(-z / L),
    uniform  = function(z) rep(1, length(z)),
    reversal = function(z) exp(-z / L) - 0.5 * (1 - exp(-z / L)),
    deep     = function(z) 1 - exp(-z / L),
    stop("effect_shape must be surface, uniform, reversal or deep"))
}

# Layer-level truth for one study ---------------------------------------------
build_truth <- function(p, cfg, shape_fun) {
  z0  <- seq(0, cfg$max_depth - 1); z1 <- z0 + 1; mid <- z0 + 0.5
  s   <- shape_fun(mid)
  c_ctl <- p$C0 * g_shape(mid, p$k, floor_f)
  c_trt <- if (cfg$effect_mode == "multiplicative") c_ctl * exp(p$amp * s)
           else pmax(c_ctl + p$amp * s, 0.01)
  bd_ctl <- p$BD0 + cfg$bd_deep_delta * (1 - exp(-mid / cfg$bd_zscale))
  bd_trt <- bd_ctl * (1 + cfg$bd_trt_frac * exp(-mid / cfg$effect_zscale))
  tibble(study_id = p$study_id, z_top = z0, z_bot = z1, z_mid = mid,
         conc_ctl = c_ctl, conc_trt = c_trt, bd_ctl = bd_ctl, bd_trt = bd_trt,
         stock_ctl = c_ctl * bd_ctl / 10,    # Mg C / ha per 1 cm layer  (g/kg * g/cm3 * cm / 10)
         stock_trt = c_trt * bd_trt / 10)
}

# -----------------------------------------------------------------------------
# 4. AGGREGATE TRUTH INTO REPORTED INCREMENTS
#    Composite sample over [a, b): concentration is MASS-weighted
#    (sum(C*BD*w) / sum(BD*w)); stock = sum(C*BD*w)/10; w = overlap of 1 cm
#    layer with the increment, so fractional bounds (7.5, 12.3...) work.
# -----------------------------------------------------------------------------
overlap_weights <- function(z0, z1, a, b) {
  nr <- length(a); nc <- length(z0)
  hi <- pmin(matrix(z1, nr, nc, byrow = TRUE), b)   # b recycles down the rows
  lo <- pmax(matrix(z0, nr, nc, byrow = TRUE), a)
  pmax(hi - lo, 0)
}

add_noise <- function(true_val, n, cv) {
  se_log <- sqrt(log(1 + cv^2 / n))                  # lognormal noise on a mean of n replicates
  true_val * exp(rnorm(length(true_val), -se_log^2 / 2, se_log))
}

aggregate_study <- function(tr, p, bounds, cfg) {
  a <- head(bounds, -1); b <- tail(bounds, -1)
  W <- overlap_weights(tr$z_top, tr$z_bot, a, b)
  thick <- rowSums(W)
  one_arm <- function(conc, bd, arm) {
    mass <- as.numeric(W %*% bd); cm <- as.numeric(W %*% (conc * bd))
    tibble(treatment = arm, inc = seq_along(a), top = a, bottom = b, thickness = thick,
           true_conc = cm / mass, true_bd = mass / thick, true_stock = cm / 10)
  }
  out <- bind_rows(one_arm(tr$conc_ctl, tr$bd_ctl, "control"),
                   one_arm(tr$conc_trt, tr$bd_trt, "treatment")) |>
    mutate(study_id = p$study_id, scheme_id = p$scheme_id, n = p$n_rep)
  if (cfg$obs_noise) {
    out <- out |> mutate(
      mean_conc = add_noise(true_conc, n, p$cv),
      bd_reported = add_noise(true_bd, 1, cfg$bd_report_cv))
  } else {
    out <- out |> mutate(mean_conc = true_conc, bd_reported = true_bd)
  }
  out |> mutate(sd_conc   = p$cv * mean_conc,
                mean_stock = mean_conc * bd_reported * thickness / 10)   # Mg C / ha
}

# -----------------------------------------------------------------------------
# 3-5. ONE FULL SIMULATED DATASET  (callable, so other scripts can replicate it)
#      simulate_dataset(cfg_run) returns study_params, truth_all (1 cm),
#      observed (reported increments) and truth_effects (estimands).
#      Override settings with e.g.  simulate_dataset(modifyList(cfg, list(effect_shape = "uniform")))
# -----------------------------------------------------------------------------
simulate_dataset <- function(cfg_run = cfg) {
  shape_fun <- effect_shape_fun(cfg_run$effect_shape, cfg_run$effect_zscale)

  study_params <- tibble(study_id = seq_len(cfg_run$n_studies)) |>
    mutate(
      C0        = rlnorm(n(), c0_par$meanlog, c0_par$sdlog),                     # surface SOC, g/kg
      k         = dec$k * exp(rnorm(n(), -cfg_run$k_cv^2 / 2, cfg_run$k_cv)),    # decay rate, /cm
      BD0       = pmin(pmax(rnorm(n(), bd_par$mean, bd_par$sd), cfg_run$bd_valid[1]), cfg_run$bd_valid[2]),
      amp       = rnorm(n(), cfg_run$effect_mean[[cfg_run$effect_mode]], cfg_run$effect_sd[[cfg_run$effect_mode]]),
      scheme_id = sample(scheme_lib$scheme_id, n(), replace = TRUE, prob = scheme_lib$weight),
      n_rep     = sample(n_pool, n(), replace = TRUE),
      cv        = sample(cv_pool, n(), replace = TRUE)
    ) |>
    left_join(select(scheme_lib, scheme_id, scheme_label, n_increments, deepest_reported = deepest),
              by = "scheme_id")

  truth_all <- study_params |> split(~study_id) |>
    map_dfr(build_truth, cfg = cfg_run, shape_fun = shape_fun)

  observed <- map_dfr(seq_len(nrow(study_params)), function(i) {
    p <- study_params[i, ]
    aggregate_study(filter(truth_all, study_id == p$study_id), p,
                    scheme_lib$bounds[[which(scheme_lib$scheme_id == p$scheme_id)]], cfg_run)
  }) |>
    select(study_id, scheme_id, treatment, inc, top, bottom, thickness, n,
           mean_conc, sd_conc, bd_reported, mean_stock, starts_with("true_"))

  # TRUE EFFECTS AT REFERENCE DEPTHS (the estimands to recover)
  truth_effects <- map_dfr(cfg_run$ref_depths, function(R) {
    truth_all |> filter(z_bot <= R) |> group_by(study_id) |>
      summarise(ref_depth = R,
                stock_ctl = sum(stock_ctl), stock_trt = sum(stock_trt),
                conc_ctl  = sum(conc_ctl * bd_ctl) / sum(bd_ctl),
                conc_trt  = sum(conc_trt * bd_trt) / sum(bd_trt), .groups = "drop")
  }) |>
    mutate(d_stock = stock_trt - stock_ctl,          # Mg C / ha
           d_conc  = conc_trt - conc_ctl,            # g C / kg soil (mass-weighted)
           lnRR    = log(conc_trt / conc_ctl)) |>
    left_join(select(study_params, study_id, scheme_label, n_increments, deepest_reported), by = "study_id") |>
    mutate(covers_ref = deepest_reported >= ref_depth)

  list(study_params = study_params, truth_all = truth_all,
       observed = observed, truth_effects = truth_effects)
}

# Main run (same RNG stream as before the refactor, so results are unchanged)
sim           <- simulate_dataset(cfg)
study_params  <- sim$study_params
truth_all     <- sim$truth_all
observed      <- sim$observed
truth_effects <- sim$truth_effects

cat("\nTrue across-study mean effects by reference depth:\n")
truth_effects |> group_by(ref_depth) |>
  summarise(mean_d_stock_MgCha = mean(d_stock), mean_d_conc_gkg = mean(d_conc),
            mean_lnRR = mean(lnRR), pct_studies_covering = 100 * mean(covers_ref)) |>
  print()

# Sanity check: simulated vs Rocci control concentrations in surface increments
chk_obs <- ctrl |> filter(depth_top == 0) |> pull(Total_cntrl_final)
chk_sim <- observed |> filter(treatment == "control", top == 0) |> pull(mean_conc)
cat("\nSurface-increment control conc (g/kg), quantiles 10/25/50/75/90:\n")
cat("  Rocci:", round(quantile(chk_obs, c(.1, .25, .5, .75, .9)), 1), "\n")
cat("  Toy:  ", round(quantile(chk_sim, c(.1, .25, .5, .75, .9)), 1), "\n")

# Integrity check: aggregation must conserve carbon mass in the truth
conserve <- observed |> filter(treatment == "control") |>
  group_by(study_id) |> summarise(agg = sum(true_stock), .groups = "drop") |>
  left_join(study_params |> select(study_id, deepest_reported), by = "study_id") |>
  mutate(truth = map2_dbl(study_id, deepest_reported, function(id, dmax) {
    tr <- filter(truth_all, study_id == id)
    sum(tr$stock_ctl * as.numeric(overlap_weights(tr$z_top, tr$z_bot, 0, dmax)))   # handles fractional bounds
  }))
stopifnot(all(abs(conserve$agg - conserve$truth) < 1e-8))
cat("Check passed: aggregated stocks equal summed 1 cm truth for every study.\n")

# -----------------------------------------------------------------------------
# 6. WRITE OUTPUTS + DIAGNOSTIC FIGURES
# -----------------------------------------------------------------------------
write_csv(select(scheme_lib, -bounds), file.path(out_dir, "depth_scheme_library.csv"))
write_csv(study_params,  file.path(out_dir, "study_params.csv"))
write_csv(truth_all,     file.path(out_dir, "truth_1cm.csv"))
write_csv(observed,      file.path(out_dir, "observed_increments.csv"))
write_csv(truth_effects, file.path(out_dir, "truth_effects.csv"))
saveRDS(list(cfg = cfg, scheme_lib = scheme_lib, study_params = study_params, truth = truth_all,
             observed = observed, truth_effects = truth_effects),
        file.path(out_dir, "toy_depth_sim.rds"))

# Fig 1: the most common reporting schemes
top_schemes <- scheme_lib |> arrange(desc(weight)) |> slice_head(n = 25) |>
  mutate(scheme_label = factor(scheme_label, levels = scheme_label)) |>
  rowwise() |> mutate(inc = list(tibble(a = head(bounds, -1), b = tail(bounds, -1)))) |>
  ungroup() |> select(scheme_label, source, inc) |> unnest(inc)

p1 <- ggplot(top_schemes, aes(xmin = as.integer(scheme_label) - 0.4, xmax = as.integer(scheme_label) + 0.4,
                              ymin = a, ymax = b, fill = source)) +
  geom_rect(colour = "white") +
  scale_x_continuous(breaks = seq_along(levels(top_schemes$scheme_label)), labels = levels(top_schemes$scheme_label)) +
  scale_y_reverse() + labs(x = NULL, y = "Depth (cm)", fill = "Source",
                           title = "25 most heavily weighted depth schemes in the library") +
  theme_bw() + theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(out_dir, "fig1_depth_schemes.png"), p1, width = 9, height = 5, dpi = 150)

# Fig 2: truth vs what each study reports (6 studies with the most increments)
show_ids <- study_params |> arrange(desc(n_increments), study_id) |> slice_head(n = 6) |> pull(study_id)
tr_long <- truth_all |> filter(study_id %in% show_ids) |>
  select(study_id, z_mid, control = conc_ctl, treatment = conc_trt) |>
  pivot_longer(c(control, treatment), names_to = "treatment", values_to = "conc")
obs_show <- observed |> filter(study_id %in% show_ids)

p2 <- ggplot() +
  geom_path(data = tr_long, aes(conc, z_mid, colour = treatment), linewidth = 0.4) +
  geom_segment(data = obs_show, aes(x = mean_conc, xend = mean_conc, y = top, yend = bottom, colour = treatment),
               linewidth = 2.2, alpha = 0.55, lineend = "butt") +
  facet_wrap(~ study_id, scales = "free_x", labeller = label_both) +
  scale_y_reverse() + coord_cartesian(ylim = c(120, 0)) +
  labs(x = "SOC (g C / kg soil)", y = "Depth (cm)", colour = NULL,
       title = "1 cm truth (thin lines) vs reported increments (thick bars)") + theme_bw()
ggsave(file.path(out_dir, "fig2_truth_vs_reported.png"), p2, width = 10, height = 6, dpi = 150)

cat("\nDone. Files written to:", normalizePath(out_dir), "\n")
