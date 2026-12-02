# =============================================================================
# Comparing three ways to handle mismatched depth increments in a SOC
# concentration meta-analysis (toy data: soc_toy_long.csv)
#
#   Method 1: equal-area spline harmonization -> SOC conc in standard layers
#             0-10 cm (mid 5), 10-20 cm (mid 15), 30-50 cm (mid 40)
#   Method 2: equivalent soil mass (ESM) SOC to ~30 cm of mineral soil mass
#   Method 3: native increments, bottom depth as a continuous moderator
#
# Effect size everywhere: log response ratio, LRR = ln(treatment / control)
# Run from the folder containing the two CSVs:  Rscript soc_depth_methods.R
# Needs: dplyr, tidyr, ggplot2, metafor (>= 3.8 for vcalc), clubSandwich
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(metafor)
})
set.seed(2026)

# ---- settings ---------------------------------------------------------------
DATA_FILE   <- "soc_toy_long.csv"
TRUTH_FILE  <- "soc_toy_site_truth.csv"   # only used to grade the methods
OUT_DIR     <- "results"
LAMBDA      <- 0.1    # spline smoothing (small = follows layer means closely)
ESM_DEPTH   <- 30     # cm; reference depth used to set the reference soil mass
N_MC        <- 1000   # Monte Carlo draws for ESM variance
RHO_WITHIN  <- 0      # correlation of sampling errors among layers of one site. Toy data are independent by construction; for real data try ~0.5 and run a sensitivity check
std_layers  <- data.frame(label = c("0-10 cm", "10-20 cm", "30-50 cm"),
                          top = c(0, 10, 30), bot = c(10, 20, 50))
dir.create(OUT_DIR, showWarnings = FALSE)

dat   <- read.csv(DATA_FILE, stringsAsFactors = FALSE)
truth <- read.csv(TRUTH_FILE, stringsAsFactors = FALSE)
dat   <- dat %>% arrange(site_id, treatment, depth_top_cm)

# helper: V matrix with within-site correlation if metafor::vcalc is available
make_V <- function(d, vi, obs) {
  if (exists("vcalc", envir = asNamespace("metafor"))) {
    metafor::vcalc(vi = vi, cluster = d$site_id, obs = obs, rho = RHO_WITHIN)
  } else { warning("metafor::vcalc not found; using diagonal V"); diag(vi) }
}
# helper: pooled estimate with cluster-robust (by study) inference
pool <- function(m, d) robust(m, cluster = d$study_id, clubSandwich = TRUE)

# =============================================================================
# TRUTH (for grading only): true site-level LRRs from the generating model
# =============================================================================
true_conc_lrr <- function(p, top, bot) {
  z <- seq(top, bot, length.out = 400)
  cc <- p$par_C0 * exp(-z / p$par_k)
  ct <- cc * exp(p$par_lrr0 * exp(-z / p$par_kt))
  log(mean(ct) / mean(cc))
}
true_esm_lrr <- function(p, depth = ESM_DEPTH) {
  dz <- 0.1; z <- seq(dz / 2, 100, by = dz)
  cc <- p$par_C0 * exp(-z / p$par_k); ct <- cc * exp(p$par_lrr0 * exp(-z / p$par_kt))
  bdc <- p$par_BD0 + (p$par_BDmax - p$par_BD0) * (1 - exp(-z / 40))
  bdt <- bdc * (1 - p$par_bd_drop * exp(-z / 10))
  mc <- cumsum(bdc * dz * 100); mt <- cumsum(bdt * dz * 100)
  sc <- cumsum(cc / 1000 * bdc * dz * 100); st <- cumsum(ct / 1000 * bdt * dz * 100)
  i <- round(depth / dz); M <- min(mc[i], mt[i])
  log(approx(mt, st, M)$y / approx(mc, sc, M)$y)
}
truth_layers <- do.call(rbind, lapply(seq_len(nrow(truth)), function(i) {
  p <- truth[i, ]
  data.frame(site_id = p$site_id, layer = std_layers$label,
             true_lrr = mapply(function(a, b) true_conc_lrr(p, a, b),
                               std_layers$top, std_layers$bot))
}))
truth_esm <- data.frame(site_id = truth$site_id,
                        true_lrr = sapply(seq_len(nrow(truth)), function(i) true_esm_lrr(truth[i, ])))

# =============================================================================
# METHOD 1: equal-area (mass-preserving) spline -> standard layers
# Each site x treatment profile is a 1-cm grid of values x chosen to minimize
#   || A x - y ||^2 + lambda * || D x ||^2
# A = layer-averaging operator (each observed increment = mean of x over that
# increment: the "equal-area" constraint), D = second differences (smoothness).
# x is linear in y, so layer predictions AND their sampling variance are exact.
# Standard layers that extend below the deepest sampled depth are NOT
# extrapolated (NA), and single-increment profiles (no depth resolution) are
# skipped.
# =============================================================================
spline_profile <- function(x, targets, lambda = LAMBDA) {
  n <- max(x$depth_bottom_cm); k <- nrow(x)
  if (k < 2) return(data.frame(layer = targets$label, m = NA_real_, v = NA_real_))
  A <- matrix(0, k, n)
  for (i in seq_len(k)) A[i, (x$depth_top_cm[i] + 1):x$depth_bottom_cm[i]] <- 1 / x$thickness_cm[i]
  D <- diff(diag(n), differences = 2)
  M <- solve(crossprod(A) + lambda * crossprod(D) + 1e-8 * diag(n), t(A))   # x = M %*% y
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
  mutate(yi = log(m_treatment / m_control),
         vi = v_treatment / m_treatment^2 + v_control / m_control^2,
         layer = factor(layer, levels = std_layers$label))

# pooled effect per standard layer (random effect for study)
m1_fits <- lapply(split(m1_site, m1_site$layer), function(d) {
  m <- rma.mv(yi, vi, random = ~ 1 | study_id, data = d, method = "REML")
  list(fit = pool(m, d), k = nrow(d), d = d)
})
# test whether the effect differs among layers (all layers jointly; V accounts
# for the same site contributing to several layers)
m1_all <- m1_site %>% arrange(site_id, layer)
m1_joint <- tryCatch({
  V <- make_V(m1_all, m1_all$vi, as.character(m1_all$layer))
  m <- rma.mv(yi, V, mods = ~ layer, random = ~ 1 | study_id / site_id, data = m1_all)
  pool(m, m1_all)
}, error = function(e) { message("Joint spline model failed: ", conditionMessage(e)); NULL })

# =============================================================================
# METHOD 2: ESM SOC to ~30 cm of mineral soil mass
# Cumulative soil mass (Mg/ha) and cumulative C (Mg/ha) are built from layer BD,
# thickness and SOC. The reference mass is the smaller of the control and
# treatment soil mass to 30 cm (so neither is extrapolated deeper than sampled);
# the profile with more mass is truncated at that mass by linear interpolation
# of cumulative C vs cumulative mass. Because both treatments are then compared
# on the SAME soil mass, ln(C stock ratio) equals ln(mass-weighted SOC conc ratio).
# Variance: Monte Carlo over layer SOC and BD sampling error.
# =============================================================================
esm_cum <- function(top, bot, soc, bd) {
  mass <- bd * (bot - top) * 100              # Mg soil / ha  (BD g/cm3, cm)
  cstk <- soc / 1000 * mass                   # Mg C / ha     (SOC g/kg)
  list(depth = c(0, bot), mass = c(0, cumsum(mass)), cstock = c(0, cumsum(cstk)))
}
esm_lrr <- function(xc, xt, depth = ESM_DEPTH) {
  cc <- esm_cum(xc$depth_top_cm, xc$depth_bottom_cm, xc$soc_g_kg, xc$bd_g_cm3)
  ct <- esm_cum(xt$depth_top_cm, xt$depth_bottom_cm, xt$soc_g_kg, xt$bd_g_cm3)
  mc30 <- approx(cc$depth, cc$mass, depth)$y; mt30 <- approx(ct$depth, ct$mass, depth)$y
  M <- min(mc30, mt30)
  if (is.na(M)) return(c(NA, NA, NA, NA))
  sc <- approx(cc$mass, cc$cstock, M)$y; st <- approx(ct$mass, ct$cstock, M)$y
  c(log(st / sc), M, sc, st)
}
m2_site <- do.call(rbind, lapply(split(dat, dat$site_id), function(d) {
  if (anyNA(d$bd_g_cm3)) return(NULL)                      # no bulk density reported
  xc <- d[d$treatment == "control", ]; xt <- d[d$treatment == "treatment", ]
  est <- esm_lrr(xc, xt)
  if (is.na(est[1])) return(NULL)
  draws <- replicate(N_MC, {
    pert <- function(x) { x$soc_g_kg <- pmax(rnorm(nrow(x), x$soc_g_kg, x$soc_sd / sqrt(x$n)), 1e-3)
                          x$bd_g_cm3 <- pmax(rnorm(nrow(x), x$bd_g_cm3, x$bd_sd / sqrt(x$n)), 0.2); x }
    esm_lrr(pert(xc), pert(xt))[1]
  })
  data.frame(site_id = d$site_id[1], study_id = d$study_id[1], scheme = d$scheme[1],
             yi = est[1], vi = var(draws, na.rm = TRUE), ref_mass_Mg_ha = est[2],
             esm_soc_control_Mg_ha = est[3], esm_soc_treatment_Mg_ha = est[4])
}))
m2_fit <- pool(rma.mv(yi, vi, random = ~ 1 | study_id, data = m2_site), m2_site)

# =============================================================================
# METHOD 3: native increments; bottom depth as a continuous moderator
# One LRR per site x increment. Within-site correlation of sampling errors is
# handled through V (rho = RHO_WITHIN); random effects for study and site;
# inference is cluster-robust by study. Two functional forms are compared by
# AIC (ML fits): linear in bottom depth and linear in log(bottom depth).
# =============================================================================
m3_dat <- dat %>%
  select(site_id, study_id, scheme, treatment, n, depth_top_cm, depth_bottom_cm,
         thickness_cm, soc_g_kg, soc_sd) %>%
  pivot_wider(names_from = treatment, values_from = c(n, soc_g_kg, soc_sd)) %>%
  mutate(yi = log(soc_g_kg_treatment / soc_g_kg_control),
         vi = soc_sd_treatment^2 / (n_treatment * soc_g_kg_treatment^2) +
              soc_sd_control^2   / (n_control   * soc_g_kg_control^2),
         bottom = depth_bottom_cm, log_bottom = log(depth_bottom_cm),
         inc_id = paste(depth_top_cm, depth_bottom_cm, sep = "-")) %>%
  arrange(site_id, depth_top_cm)
V3 <- make_V(m3_dat, m3_dat$vi, m3_dat$inc_id)
fit3 <- function(form, method) rma.mv(yi, V3, mods = form, random = ~ 1 | study_id / site_id,
                                      data = m3_dat, method = method)
m3_ml <- list(null = fit3(~ 1, "ML"), linear = fit3(~ bottom, "ML"), log = fit3(~ log_bottom, "ML"))
m3_aic <- data.frame(model = names(m3_ml), AIC = sapply(m3_ml, AIC), logLik = sapply(m3_ml, logLik))
m3_aic$dAIC <- m3_aic$AIC - min(m3_aic$AIC)
m3_lin <- pool(fit3(~ bottom, "REML"), m3_dat)
m3_log <- pool(fit3(~ log_bottom, "REML"), m3_dat)
best <- m3_aic$model[which.min(m3_aic$AIC)]
m3_best <- if (best == "log") m3_log else m3_lin
# predictions at the bottom depth of each standard layer (10, 20, 50 cm)
pred3 <- function(m, log_scale) {
  nm <- if (log_scale) log(std_layers$bot) else std_layers$bot
  p <- predict(m, newmods = nm)
  data.frame(layer = std_layers$label, est = p$pred, se = p$se, lo = p$ci.lb, hi = p$ci.ub)
}
m3_pred <- pred3(m3_best, best == "log")

# =============================================================================
# SUMMARY TABLE + GRADING AGAINST TRUTH
# =============================================================================
fmt <- function(est, lo, hi) data.frame(est_lrr = est, ci_lo = lo, ci_hi = hi,
                                        pct_change = 100 * (exp(est) - 1),
                                        pct_lo = 100 * (exp(lo) - 1), pct_hi = 100 * (exp(hi) - 1))
tr_layer <- truth_layers %>% group_by(layer) %>% summarise(true_lrr = mean(true_lrr))
res <- bind_rows(
  do.call(rbind, lapply(names(m1_fits), function(l) {
    f <- m1_fits[[l]]
    cbind(method = "1 spline", target = l, k_sites = f$k,
          fmt(as.numeric(f$fit$beta), f$fit$ci.lb, f$fit$ci.ub))
  })),
  cbind(method = "2 ESM (~30 cm mass)", target = "ESM ~30 cm", k_sites = nrow(m2_site),
        fmt(as.numeric(m2_fit$beta), m2_fit$ci.lb, m2_fit$ci.ub)),
  cbind(method = paste0("3 bottom depth (", best, ")"), target = m3_pred$layer,
        k_sites = n_distinct(m3_dat$site_id), fmt(m3_pred$est, m3_pred$lo, m3_pred$hi))
)
res$true_lrr <- ifelse(res$target %in% std_layers$label,
                       tr_layer$true_lrr[match(res$target, tr_layer$layer)],
                       mean(truth_esm$true_lrr[truth_esm$site_id %in% m2_site$site_id]))
res$bias <- res$est_lrr - res$true_lrr
res$covers_truth <- res$ci_lo <= res$true_lrr & res$ci_hi >= res$true_lrr
write.csv(res, file.path(OUT_DIR, "pooled_effects_by_method.csv"), row.names = FALSE)

# site-level accuracy of the harmonization step itself (methods 1 and 2)
acc1 <- m1_site %>% left_join(truth_layers, by = c("site_id", "layer")) %>%
  group_by(scheme, layer) %>%
  summarise(n = n(), bias = mean(yi - true_lrr), rmse = sqrt(mean((yi - true_lrr)^2)), .groups = "drop")
acc2 <- m2_site %>% left_join(truth_esm, by = "site_id") %>%
  summarise(n = n(), bias = mean(yi - true_lrr), rmse = sqrt(mean((yi - true_lrr)^2)))
write.csv(acc1, file.path(OUT_DIR, "method1_site_accuracy_by_scheme.csv"), row.names = FALSE)
write.csv(m1_site, file.path(OUT_DIR, "method1_site_effects.csv"), row.names = FALSE)
write.csv(m2_site, file.path(OUT_DIR, "method2_site_effects.csv"), row.names = FALSE)

# =============================================================================
# PLOT
# =============================================================================
res$target <- factor(res$target, levels = c(std_layers$label, "ESM ~30 cm"))
pl <- ggplot(res, aes(target, pct_change, colour = method)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_pointrange(aes(ymin = pct_lo, ymax = pct_hi), position = position_dodge(0.5)) +
  geom_point(aes(y = 100 * (exp(true_lrr) - 1)), shape = 4, size = 3, stroke = 1.2,
             colour = "black") +
  labs(x = NULL, y = "Treatment effect on SOC (% change)",
       caption = "Black x = true value (mean of site-level truths); bars = 95% CI (cluster-robust)") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "method_comparison.png"), pl, width = 8, height = 4.8, dpi = 150)

# =============================================================================
# PRINT
# =============================================================================
options(width = 140); cat("\n==== POOLED EFFECTS (LRR and % change) ====\n")
print(res %>% mutate(across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)
cat("\n==== METHOD 1: do the spline-harmonized effects differ among layers? ====\n")
if (!is.null(m1_joint)) print(m1_joint)
cat("\n==== METHOD 1: site-level accuracy by increment scheme ====\n")
print(as.data.frame(acc1 %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\n==== METHOD 2: site-level ESM accuracy ====\n"); print(round(acc2, 3))
cat("\n==== METHOD 3: functional form (ML) ====\n"); print(m3_aic, row.names = FALSE)
cat("\n==== METHOD 3: linear-in-bottom-depth model ====\n"); print(m3_lin)
cat("\n==== METHOD 3: log(bottom depth) model ====\n"); print(m3_log)
