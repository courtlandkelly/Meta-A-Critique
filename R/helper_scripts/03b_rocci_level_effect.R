# =============================================================================
# 03b_rocci_level_effect.R   (EXPLORATORY)
# Level-effect plot for the Rocci et al. (2021) N-fertilization reanalysis
# (Figure 3 data): SOC, MAOC and POC, topsoil, g C / kg soil.
#
# Uses exactly the Figure 3 absolute-units model, fitted per pool:
#   value ~ condition * max_depth_c + (1 | pair_id)
# and reads three quantities from its output:
#   level             = (Intercept)      control C at the mean sampling depth
#   absolute effect   = condition        T - C at the mean sampling depth (= Fig 3 panel C)
#   proportional (%)  = 100 * condition / (Intercept), 95% CI by the delta method
#                       using the model's covariance between the two estimates
#
# Note: this model has only a pair random effect (no study level, shared
# controls counted twice), so its CIs are likely too narrow -- the same caveat
# as Figure 3 itself.
#
# Input:  objects from 03_rocci.R (df_top, reshape_pool); sources it if needed
# Output: Output/03b_rocci_level_effect/fig_rocci_level_effect.tiff
#         Output/03b_rocci_level_effect/fig_rocci_traditional_vs_recommended.tiff
#         Output/03b_rocci_level_effect/rocci_level_effect.csv
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(cowplot)
library(here)

out_03b <- here("Output", "03b_rocci_level_effect")
dir.create(out_03b, recursive = TRUE, showWarnings = FALSE)

if (!exists("df_top") || !exists("reshape_pool") || !exists("p.r.2")) source(here("R", "helper_scripts", "03_rocci.R"))

pools <- list(SOC  = c("Total_trt_final", "Total_cntrl_final"),
              MAOC = c("MAOM_trt_final",  "MAOM_cntrl_final"),
              POC  = c("POM_trt_final",   "POM_cntrl_final"))

level_effect <- bind_rows(lapply(names(pools), function(p) {
  dat <- reshape_pool(df_top, pools[[p]][1], pools[[p]][2])
  fit <- lmerTest::lmer(value ~ condition * max_depth_c + (1 | pair_id), data = dat, REML = TRUE)
  cf  <- summary(fit)$coefficients
  V   <- as.matrix(vcov(fit))[c("(Intercept)", "condition"), c("(Intercept)", "condition")]
  b0  <- cf["(Intercept)", "Estimate"]; se0 <- cf["(Intercept)", "Std. Error"]
  b1  <- cf["condition",   "Estimate"]; se1 <- cf["condition",   "Std. Error"]
  t0  <- qt(0.975, cf["(Intercept)", "df"]); t1 <- qt(0.975, cf["condition", "df"])
  grad <- c(-b1 / b0^2, 1 / b0)
  se_p <- sqrt(drop(t(grad) %*% V %*% grad))
  tibble(pool = p, k_pairs = n_distinct(dat$pair_id),
         level  = b0, level_lo  = b0 - t0 * se0, level_hi  = b0 + t0 * se0,
         effect = b1, effect_lo = b1 - t1 * se1, effect_hi = b1 + t1 * se1,
         prop_pct = 100 * b1 / b0,
         prop_lo  = 100 * (b1 / b0 - 1.96 * se_p),
         prop_hi  = 100 * (b1 / b0 + 1.96 * se_p))
})) %>%
  mutate(pool = factor(pool, levels = c("SOC", "MAOC", "POC")))

write.csv(level_effect, file.path(out_03b, "rocci_level_effect.csv"), row.names = FALSE)
cat("Level, absolute effect and proportional effect (g C/kg; %), Figure 3 model:\n\n")
print(as.data.frame(level_effect), digits = 3, row.names = FALSE)

# ── Figure ────────────────────────────────────────────────────────────────────
xmax <- max(level_effect$level_hi) * 1.1
ymax <- max(level_effect$effect_hi) * 1.15
ymin <- min(0, min(level_effect$effect_lo)) * 1.1

# Proportional-effect rays every 1%, shaded by size; every 5% slightly darker and labelled
p_hi <- max(0.10, min(0.50, ceiling(1.2 * max(level_effect$prop_hi)) / 100))
p_lo <- if (min(level_effect$prop_lo) < 0) max(-0.50, floor(1.2 * min(level_effect$prop_lo)) / 100) else 0.01
rays <- tibble(p = round(seq(p_lo, p_hi, by = 0.01), 2)) %>%
  filter(p != 0) %>%
  mutate(xend  = ifelse(p > 0, pmin(xmax, ymax / p), pmin(xmax, ymin / p)),
         yend  = p * xend,
         major = abs(round(100 * p)) %% 5 == 0,
         lab   = paste0(ifelse(p > 0, "+", ""), round(100 * p), "%"))

fig_rocci_le <- ggplot(level_effect, aes(x = level, y = effect)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_segment(data = rays, aes(x = 0, y = 0, xend = xend, yend = yend,
                                colour = abs(p), linewidth = major),
               alpha = 0.45, inherit.aes = FALSE) +
  geom_text(data = filter(rays, major), aes(x = xend, y = yend, label = lab),
            hjust = -0.15, vjust = 0.3, size = 2.8, colour = "grey50", inherit.aes = FALSE) +
  scale_colour_gradient(low = "grey88", high = "grey45", guide = "none") +
  scale_linewidth_manual(values = c(`FALSE` = 0.2, `TRUE` = 0.4), guide = "none") +
  geom_errorbarh(aes(xmin = level_lo, xmax = level_hi), height = 0) +
  geom_errorbar(aes(ymin = effect_lo, ymax = effect_hi), width = 0) +
  geom_point(aes(shape = pool, fill = pool), size = 4) +
  geom_text(aes(label = paste0(pool, " (k = ", k_pairs, ")")), hjust = -0.12, vjust = -0.7, size = 3.2) +
  scale_shape_manual(values = c("SOC" = 23, "MAOC" = 21, "POC" = 19)) +
  scale_fill_manual(values  = c("SOC" = "white", "MAOC" = "grey50", "POC" = "black")) +
  coord_cartesian(xlim = c(0, xmax), ylim = c(ymin, ymax), clip = "off") +
  labs(x = expression(paste("Level: control C (g C kg soil"^{-1}, ")")),
       y = expression(paste("Absolute effect: T - C (g C kg soil"^{-1}, ")"))) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none",
        plot.margin = margin(5.5, 34, 5.5, 5.5))

fig_rocci_le

ggsave(file.path(out_03b, "fig_rocci_level_effect.tiff"),
       plot = fig_rocci_le, width = 5.5, height = 4.5, dpi = 600, compression = "lzw")

# ── Two-panel comparison: traditional (A) vs recommended (B) ─────────────────
# A = the response-ratio panel exactly as built in 03_rocci.R (p.r.2: mean percent
#     change, rma.mv on ln RR, k = pairs with SD and n)
# B = the level-effect plot above (Figure 3 absolute model; k = pairs with means)
title_theme_03b <- theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5))

panel_A <- p.r.2 + ggtitle("Traditional: response ratio") + title_theme_03b
panel_B <- fig_rocci_le + ggtitle("Recommended: level, absolute and proportional effect") + title_theme_03b

fig_rocci_trad_vs_rec <- plot_grid(panel_A, panel_B,
                                   nrow = 1, labels = c("A", "B"), label_size = 12,
                                   rel_widths = c(1, 1.3))
fig_rocci_trad_vs_rec <- ggdraw(fig_rocci_trad_vs_rec) +
  theme(plot.background = element_rect(fill = "white", color = NA))

fig_rocci_trad_vs_rec

ggsave(file.path(out_03b, "fig_rocci_traditional_vs_recommended.tiff"),
       plot = fig_rocci_trad_vs_rec, width = 11, height = 4.5, dpi = 600, compression = "lzw")
