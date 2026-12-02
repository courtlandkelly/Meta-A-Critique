# =============================================================================
# Handling mismatched depth reporting in a SOC synthesis, ABSOLUTE values
# Effect size: mean difference (MD) = treatment - control, in g C / kg soil.
# Variance of an MD = var(treatment mean) + var(control mean).
# (toy data: soc_toy_long.csv)
#
#   Method 1: equal-area spline harmonization -> SOC conc (g C/kg) in standard
#             layers 0-10 cm (mid 5), 10-20 cm (mid 15), 30-50 cm (mid 40)
#   Method 2: equivalent soil mass (ESM): mass-weighted SOC conc (g C/kg) of the
#             soil mass that sits above 30 cm in the shallower-mass profile
#   Method 3: native increments, bottom depth as a continuous moderator
#             (+ a midpoint-depth sensitivity version)
#
# Run from the folder with the CSVs:  Rscript soc_depth_methods_abs.R
# Needs: dplyr, tidyr, ggplot2, metafor (>= 3.8 for vcalc), clubSandwich
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(metafor)
})
set.seed(2026)

# ---- settings ---------------------------------------------------------------
DATA_FILE   <- "Data/soc_toy_long.csv"
TRUTH_FILE  <- "Data/soc_toy_site_truth.csv"   # only used to grade the methods
OUT_DIR     <- "Output/results_abs"
LAMBDA      <- 0.1    # spline smoothing (small = follows layer means closely)
ESM_DEPTH   <- 30     # cm; sets the reference soil mass
N_MC        <- 1000   # Monte Carlo draws for ESM variance
RHO_WITHIN  <- 0      # correlation of sampling errors among layers of one site. Toy data are independent by construction; for real data try ~0.5 and run a sensitivity check
std_layers  <- data.frame(label = c("0-10 cm", "10-20 cm", "30-50 cm"),
                          top = c(0, 10, 30), bot = c(10, 20, 50))
dir.create(OUT_DIR, showWarnings = FALSE)

dat   <- read.csv(DATA_FILE, stringsAsFactors = FALSE)
truth <- read.csv(TRUTH_FILE, stringsAsFactors = FALSE)
dat   <- dat %>% arrange(site_id, treatment, depth_top_cm)

make_V <- function(d, vi, obs) {
  if (exists("vcalc", envir = asNamespace("metafor"))) {
    metafor::vcalc(vi = vi, cluster = d$site_id, obs = obs, rho = RHO_WITHIN)
  } else { warning("metafor::vcalc not found; using diagonal V"); diag(vi) }
}
pool <- function(m, d) robust(m, cluster = d$study_id, clubSandwich = TRUE)

# =============================================================================
# TRUTH (grading only): true site-level treatment - control SOC, g C / kg soil
# =============================================================================
true_conc_diff <- function(p, top, bot) {
  z <- seq(top, bot, length.out = 400)
  cc <- p$par_C0 * exp(-z / p$par_k)
  ct <- cc * exp(p$par_lrr0 * exp(-z / p$par_kt))
  mean(ct) - mean(cc)
}
true_esm_diff <- function(p, depth = ESM_DEPTH) {
  dz <- 0.1; z <- seq(dz / 2, 100, by = dz)
  cc <- p$par_C0 * exp(-z / p$par_k); ct <- cc * exp(p$par_lrr0 * exp(-z / p$par_kt))
  bdc <- p$par_BD0 + (p$par_BDmax - p$par_BD0) * (1 - exp(-z / 40))
  bdt <- bdc * (1 - p$par_bd_drop * exp(-z / 10))
  mc <- cumsum(bdc * dz * 100); mt <- cumsum(bdt * dz * 100)            # Mg soil/ha
  sc <- cumsum(cc / 1000 * bdc * dz * 100); st <- cumsum(ct / 1000 * bdt * dz * 100)  # Mg C/ha
  i <- round(depth / dz); M <- min(mc[i], mt[i])
  1000 * (approx(mt, st, M)$y - approx(mc, sc, M)$y) / M
}
truth_layers <- do.call(rbind, lapply(seq_len(nrow(truth)), function(i) {
  p <- truth[i, ]
  data.frame(site_id = p$site_id, layer = std_layers$label,
             true_md = mapply(function(a, b) true_conc_diff(p, a, b), std_layers$top, std_layers$bot))
}))
truth_esm <- data.frame(site_id = truth$site_id,
                        true_md = sapply(seq_len(nrow(truth)), function(i) true_esm_diff(truth[i, ])))

# =============================================================================
# METHOD 1: equal-area (mass-preserving) spline -> standard layers
# Each site x treatment profile = 1-cm grid x minimizing
#   || A x - y ||^2 + lambda * || D x ||^2
# A = layer-averaging operator (observed increment = mean of x across that
# increment), D = second differences. x is linear in y, so the predicted layer
# concentrations and their sampling variance are exact. No extrapolation below
# the deepest sampled depth; single-increment profiles are skipped.
# =============================================================================
spline_profile <- function(x, targets, lambda = LAMBDA) {
  n <- max(x$depth_bottom_cm); k <- nrow(x)
  if (k < 2) return(data.frame(layer = targets$label, m = NA_real_, v = NA_real_))
  A <- matrix(0, k, n)
  for (i in seq_len(k)) A[i, (x$depth_top_cm[i] + 1):x$depth_bottom_cm[i]] <- 1 / x$thickness_cm[i]
  D <- diff(diag(n), differences = 2)
  M <- solve(crossprod(A) + lambda * crossprod(D) + 1e-8 * diag(n), t(A))
  se <- x$soc_sd / sqrt(x$n)
  out <- lapply(seq_len(nrow(targets)), function(j) {
    if (targets$bot[j] > n) return(c(NA_real_, NA_real_))
    Tj <- numeric(n); Tj[(targets$top[j] + 1):targets$bot[j]] <- 1 / (targets$bot[j] - targets$top[j])
    p <- as.numeric(Tj %*% M)
    c(sum(p * x$soc_g_kg), sum(p^2 * se^2))
  })
  data.frame(layer = targets$label, m = sapply(out, `[`, 1), v = sapply(out, `[`, 2))
}
m1_profiles <- dat %>% group_by(site_id, study_id, scheme, treatment) %>%
  group_modify(~ spline_profile(.x, std_layers)) %>% ungroup()
m1_site <- m1_profiles %>%
  pivot_wider(names_from = treatment, values_from = c(m, v)) %>%
  filter(!is.na(m_control), !is.na(m_treatment)) %>%
  mutate(yi = m_treatment - m_control, vi = v_treatment + v_control,
         layer = factor(layer, levels = std_layers$label))

m1_fits <- lapply(split(m1_site, m1_site$layer), function(d) {
  m <- rma.mv(yi, vi, random = ~ 1 | study_id, data = d, method = "REML")
  list(fit = pool(m, d), k = nrow(d))
})
m1_all <- m1_site %>% arrange(site_id, layer)
m1_joint <- tryCatch({
  V <- make_V(m1_all, m1_all$vi, as.character(m1_all$layer))
  pool(rma.mv(yi, V, mods = ~ layer, random = ~ 1 | study_id / site_id, data = m1_all), m1_all)
}, error = function(e) { message("Joint spline model failed: ", conditionMessage(e)); NULL })

# =============================================================================
# METHOD 2: ESM SOC concentration to ~30 cm of mineral soil mass
# Cumulative soil mass (Mg/ha) = BD * thickness * 100; cumulative C (Mg/ha) =
# SOC/1000 * mass. Reference mass M = the smaller of the control and treatment
# soil mass to 30 cm (neither profile is extrapolated deeper than sampled); the
# heavier profile is truncated at M by linear interpolation of cumulative C vs
# cumulative mass. ESM SOC (g C / kg soil) = 1000 * C(M) / M, which is the
# mass-weighted mean concentration of exactly the same soil mass in both
# treatments. Variance: Monte Carlo over layer SOC and BD sampling error.
# =============================================================================
esm_cum <- function(top, bot, soc, bd) {
  mass <- bd * (bot - top) * 100
  list(depth = c(0, bot), mass = c(0, cumsum(mass)), cstock = c(0, cumsum(soc / 1000 * mass)))
}
esm_calc <- function(xc, xt, depth = ESM_DEPTH) {
  cc <- esm_cum(xc$depth_top_cm, xc$depth_bottom_cm, xc$soc_g_kg, xc$bd_g_cm3)
  ct <- esm_cum(xt$depth_top_cm, xt$depth_bottom_cm, xt$soc_g_kg, xt$bd_g_cm3)
  M <- min(approx(cc$depth, cc$mass, depth)$y, approx(ct$depth, ct$mass, depth)$y)
  if (is.na(M)) return(rep(NA_real_, 4))
  conc_c <- 1000 * approx(cc$mass, cc$cstock, M)$y / M
  conc_t <- 1000 * approx(ct$mass, ct$cstock, M)$y / M
  c(conc_t - conc_c, M, conc_c, conc_t)
}
m2_site <- do.call(rbind, lapply(split(dat, dat$site_id), function(d) {
  if (anyNA(d$bd_g_cm3)) return(NULL)                      # no bulk density reported
  xc <- d[d$treatment == "control", ]; xt <- d[d$treatment == "treatment", ]
  est <- esm_calc(xc, xt); if (is.na(est[1])) return(NULL)
  pert <- function(x) { x$soc_g_kg <- pmax(rnorm(nrow(x), x$soc_g_kg, x$soc_sd / sqrt(x$n)), 1e-3)
                        x$bd_g_cm3 <- pmax(rnorm(nrow(x), x$bd_g_cm3, x$bd_sd / sqrt(x$n)), 0.2); x }
  draws <- replicate(N_MC, esm_calc(pert(xc), pert(xt))[1])
  data.frame(site_id = d$site_id[1], study_id = d$study_id[1], scheme = d$scheme[1],
             yi = est[1], vi = var(draws, na.rm = TRUE), ref_mass_Mg_ha = est[2],
             esm_soc_control_gkg = est[3], esm_soc_treatment_gkg = est[4])
}))
m2_fit <- pool(rma.mv(yi, vi, random = ~ 1 | study_id, data = m2_site), m2_site)

# =============================================================================
# METHOD 3: native increments; depth as a continuous moderator
# One MD per site x increment. Within-site error correlation via V; random
# effects for study and site; cluster-robust inference by study.
# PRIMARY: bottom depth (linear vs log form chosen by AIC, ML fits).
# SENSITIVITY: increment midpoint, which is less sensitive to thick increments.
# =============================================================================
m3_dat <- dat %>%
  select(site_id, study_id, scheme, treatment, n, depth_top_cm, depth_bottom_cm,
         thickness_cm, soc_g_kg, soc_sd) %>%
  pivot_wider(names_from = treatment, values_from = c(n, soc_g_kg, soc_sd)) %>%
  mutate(yi = soc_g_kg_treatment - soc_g_kg_control,
         vi = soc_sd_treatment^2 / n_treatment + soc_sd_control^2 / n_control,
         bottom = depth_bottom_cm, log_bottom = log(depth_bottom_cm),
         mid = (depth_top_cm + depth_bottom_cm) / 2, log_mid = log((depth_top_cm + depth_bottom_cm) / 2),
         inc_id = paste(depth_top_cm, depth_bottom_cm, sep = "-")) %>%
  arrange(site_id, depth_top_cm)
V3 <- make_V(m3_dat, m3_dat$vi, m3_dat$inc_id)
fit3 <- function(form, method) rma.mv(yi, V3, mods = form, random = ~ 1 | study_id / site_id,
                                      data = m3_dat, method = method)
forms <- list(bottom = ~ bottom, log_bottom = ~ log_bottom, mid = ~ mid, log_mid = ~ log_mid)
m3_ml <- c(list(null = fit3(~ 1, "ML")), lapply(forms, fit3, method = "ML"))
m3_aic <- data.frame(model = names(m3_ml), AIC = sapply(m3_ml, AIC))
m3_aic$dAIC <- m3_aic$AIC - min(m3_aic$AIC)
pick <- function(cands) cands[which.min(m3_aic$AIC[match(cands, m3_aic$model)])]
best_b <- pick(c("bottom", "log_bottom")); best_m <- pick(c("mid", "log_mid"))
m3_b <- pool(fit3(forms[[best_b]], "REML"), m3_dat)
m3_m <- pool(fit3(forms[[best_m]], "REML"), m3_dat)
pred3 <- function(m, name, x) {
  p <- predict(m, newmods = if (grepl("^log_", name)) log(x) else x)
  data.frame(est = p$pred, se = p$se, lo = p$ci.lb, hi = p$ci.ub)
}
m3_pred_b <- cbind(layer = std_layers$label, pred3(m3_b, best_b, std_layers$bot))
m3_pred_m <- cbind(layer = std_layers$label, pred3(m3_m, best_m, (std_layers$top + std_layers$bot) / 2))

# =============================================================================
# SUMMARY TABLE + GRADING
# =============================================================================
tr_layer <- truth_layers %>% group_by(layer) %>% summarise(true_md = mean(true_md))
true_esm_mean <- mean(truth_esm$true_md[truth_esm$site_id %in% m2_site$site_id])
mk <- function(method, target, k, est, lo, hi) data.frame(method, target, k_sites = k,
                                                          est_gkg = est, ci_lo = lo, ci_hi = hi)
res <- bind_rows(
  do.call(rbind, lapply(names(m1_fits), function(l) { f <- m1_fits[[l]]$fit
    mk("1 spline", l, m1_fits[[l]]$k, as.numeric(f$beta), f$ci.lb, f$ci.ub) })),
  mk("2 ESM (~30 cm mass)", "ESM ~30 cm", nrow(m2_site), as.numeric(m2_fit$beta), m2_fit$ci.lb, m2_fit$ci.ub),
  mk(paste0("3 bottom depth (", best_b, ")"), m3_pred_b$layer, n_distinct(m3_dat$site_id),
     m3_pred_b$est, m3_pred_b$lo, m3_pred_b$hi),
  mk(paste0("3b midpoint depth (", best_m, ")"), m3_pred_m$layer, n_distinct(m3_dat$site_id),
     m3_pred_m$est, m3_pred_m$lo, m3_pred_m$hi)
)
res$true_gkg <- ifelse(res$target %in% std_layers$label, tr_layer$true_md[match(res$target, tr_layer$layer)], true_esm_mean)
res$bias_gkg <- res$est_gkg - res$true_gkg
res$covers_truth <- res$ci_lo <= res$true_gkg & res$ci_hi >= res$true_gkg
write.csv(res, file.path(OUT_DIR, "pooled_effects_by_method_gkg.csv"), row.names = FALSE)

# baseline (control) and treated SOC for context, absolute units
base <- bind_rows(
  m1_site %>% group_by(target = as.character(layer)) %>%
    summarise(method = "1 spline", k_sites = n(), control_gkg = mean(m_control), treatment_gkg = mean(m_treatment)),
  m2_site %>% summarise(method = "2 ESM", target = "ESM ~30 cm", k_sites = n(),
                        control_gkg = mean(esm_soc_control_gkg), treatment_gkg = mean(esm_soc_treatment_gkg)))
write.csv(base, file.path(OUT_DIR, "mean_soc_control_vs_treatment_gkg.csv"), row.names = FALSE)

acc1 <- m1_site %>% left_join(truth_layers, by = c("site_id", "layer")) %>%
  group_by(scheme, layer) %>%
  summarise(n = n(), bias_gkg = mean(yi - true_md), rmse_gkg = sqrt(mean((yi - true_md)^2)), .groups = "drop")
acc2 <- m2_site %>% left_join(truth_esm, by = "site_id") %>%
  summarise(n = n(), bias_gkg = mean(yi - true_md), rmse_gkg = sqrt(mean((yi - true_md)^2)))
write.csv(acc1, file.path(OUT_DIR, "method1_site_accuracy_by_scheme_gkg.csv"), row.names = FALSE)
write.csv(m1_site, file.path(OUT_DIR, "method1_site_effects_gkg.csv"), row.names = FALSE)
write.csv(m2_site, file.path(OUT_DIR, "method2_site_effects_gkg.csv"), row.names = FALSE)

# =============================================================================
# PLOT
# =============================================================================
res$target <- factor(res$target, levels = c(std_layers$label, "ESM ~30 cm"))
pl <- ggplot(res, aes(target, est_gkg, colour = method)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(0.6)) +
  geom_point(aes(y = true_gkg), shape = 4, size = 3, stroke = 1.2, colour = "black") +
  labs(x = NULL, y = "Treatment - control SOC (g C / kg soil)",
       caption = "Black x = true value (mean of site-level truths); bars = 95% CI (cluster-robust)") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
ggsave(file.path(OUT_DIR, "method_comparison_gkg.png"), pl, width = 8.5, height = 5, dpi = 150)

# =============================================================================
# PRINT
# =============================================================================
options(width = 150)
cat("\n==== POOLED TREATMENT EFFECT, g C / kg soil ====\n")
print(res %>% mutate(across(where(is.numeric), ~ round(.x, 2))), row.names = FALSE)
cat("\n==== MEAN SOC (g C / kg soil) in the sites each method used ====\n")
print(as.data.frame(base %>% mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)
cat("\n==== METHOD 1: does the effect differ among layers? ====\n"); if (!is.null(m1_joint)) print(m1_joint)
cat("\n==== METHOD 1: site-level accuracy by increment scheme (g C / kg) ====\n")
print(as.data.frame(acc1 %>% mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
cat("\n==== METHOD 2: site-level ESM accuracy (g C / kg) ====\n"); print(round(acc2, 2))
cat("\n==== METHOD 3: functional form (ML) ====\n"); print(m3_aic, row.names = FALSE)
cat("\n==== METHOD 3: bottom-depth model (", best_b, ") ====\n"); print(m3_b)
cat("\n==== METHOD 3b: midpoint model (", best_m, ") ====\n"); print(m3_m)
