# =============================================================================
# S01_toy_variance.R
# Figure S1: toy data showing how response ratios mislead about variance
# between two contrasting soil pools.
#
# Input:  none (toy data generated below; set.seed(42) inside)
# Output: Output/S01_toy_variance/figS01_variance.tiff
#
# The section below is the Part 3.1 chunk from the master Rmd, copied exactly.
# The only change: ggsave() writes to Output/S01_toy_variance with LZW
# compression (and the file is renamed figS01_variance.tiff).
#
# Called from the master Rmd; can also be run on its own.
# =============================================================================

library(ggplot2)
library(dplyr)
library(lme4)
library(lmerTest)
library(tidyr)
library(cowplot)
library(metafor)
library(tibble)
library(here)

out_S01 <- here("Output", "S01_toy_variance")
dir.create(out_S01, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# CHUNK: synthetic_data_two_constrasting_soil_pools_variance
# =============================================================================
# ── Parameters ────────────────────────────────────────────────────────────────
set.seed(42)
n_studies     <- 250
true_effect   <- 3
sigma_between <- 3    # between-study SD in baseline — same for both pools
sigma_trt     <- 1    # SD of treatment noise — same for both pools
assumed_n     <- 5    # assumed replicates per arm for vi
assumed_sd    <- 2    # assumed within-study SD for vi

col_large <- "#0072B2"
col_small <- "#E69F00"
pool_colors <- c("Large pool" = col_large, "Small pool" = col_small)

# ── Generate study-level data ─────────────────────────────────────────────────
syn_pools <- bind_rows(
  tibble(pool = "Large pool",
         study_id = paste0("L_", 1:n_studies),
         ctrl = rnorm(n_studies, mean = 20, sd = sigma_between)),
  tibble(pool = "Small pool",
         study_id = paste0("S_", 1:n_studies),
         ctrl = rnorm(n_studies, mean = 10, sd = sigma_between))
) %>%
  mutate(
    trt  = ctrl + rnorm(n(), mean = true_effect, sd = sigma_trt),
    yi   = log(trt / ctrl),
    vi   = assumed_sd^2 / (assumed_n * trt^2) + assumed_sd^2 / (assumed_n * ctrl^2),
    pool = factor(pool, levels = c("Small pool", "Large pool"))
  )

syn_pools_sum <- syn_pools %>% 
  group_by(pool) %>%
  summarise(range = max(ctrl) - min(ctrl))

# ── Long format for lmer ──────────────────────────────────────────────────────
syn_long <- syn_pools %>%
  pivot_longer(cols = c(ctrl, trt), names_to = "arm", values_to = "value") %>%
  mutate(
    condition = ifelse(arm == "trt", 1L, 0L),
    arm       = factor(arm, levels = c("ctrl", "trt"),
                       labels = c("Control", "Treatment"))
  )

# ── Panel B: rma per pool (back-transformed to % change) ─────────────────────
fit_rma_pool <- function(pool_label) {
  dat <- syn_pools %>% filter(pool == pool_label)
  fit <- metafor::rma(yi, vi, data = dat, method = "REML")
  tibble(
    pool     = pool_label,
    estimate = (exp(fit$b[1])    - 1) * 100,
    lo       = (exp(fit$ci.lb)   - 1) * 100,
    hi       = (exp(fit$ci.ub)   - 1) * 100
  )
}

rma_results <- bind_rows(
  fit_rma_pool("Large pool"),
  fit_rma_pool("Small pool")
) %>% mutate(pool = factor(pool, levels = c("Small pool", "Large pool")))

# ── Panel C: lmer per pool ────────────────────────────────────────────────────
fit_lmer_pool <- function(pool_label) {
  dat <- syn_long %>% filter(pool == pool_label)
  fit <- lmerTest::lmer(value ~ condition + (1 | study_id), data = dat, REML = TRUE)
  cf     <- summary(fit)$coefficients["condition", ]
  t_crit <- qt(0.975, df = cf["df"])
  tibble(
    pool     = pool_label,
    estimate = cf["Estimate"],
    lo       = cf["Estimate"] - t_crit * cf["Std. Error"],
    hi       = cf["Estimate"] + t_crit * cf["Std. Error"]
  )
}

lmer_results <- bind_rows(
  fit_lmer_pool("Large pool"),
  fit_lmer_pool("Small pool")
) %>% mutate(pool = factor(pool, levels = c("Small pool", "Large pool")))

# ── Shared theme ──────────────────────────────────────────────────────────────
theme_fig <- theme_bw() +
  theme(panel.grid  = element_blank(),
        axis.text   = element_text(size = 11),
        axis.title  = element_text(size = 12),
        plot.title  = element_text(face = "bold", size = 11, hjust = 0.5),
        plot.background = element_rect(fill = "white", color = NA))

# ── Panel A: paired raw data ──────────────────────────────────────────────────

syn_long_plot <- syn_long %>%
  mutate(
    y_group = factor(
      paste(pool, arm, sep = "\n"),
      levels = c("Small pool\nTreatment", "Small pool\nControl",
                 "", # blank spacer
                 "Large pool\nTreatment", "Large pool\nControl")
    )
  )

# add blank rows for the spacer level so ggplot draws the axis position
syn_long_plot <- bind_rows(
  syn_long_plot,
  tibble(y_group = factor("", levels = levels(syn_long_plot$y_group)))
)

pA <- ggplot(syn_long_plot, aes(x = value, y = y_group)) +
  geom_boxplot(aes(fill = pool),
               alpha = 0.35, outlier.shape = NA, width = 0.5,
               na.rm = TRUE) +
  geom_jitter(aes(color = pool, shape = arm),
              height = 0.15, size = 1.5, alpha = 0.7,
              na.rm = TRUE) +
  scale_fill_manual(values  = pool_colors, guide = "none", na.translate = FALSE) +
  scale_color_manual(values = pool_colors, guide = "none", na.translate = FALSE) +
  scale_shape_manual(values = c("Control" = 22, "Treatment" = 24), name = NULL,
                     na.translate = FALSE) +
  labs(x = expression("SOC concentration (g C kg soil"^{-1}*")"),
       y = NULL, title = " ") +
  theme_fig +
  theme(legend.position   = c(0.15, 0.5),
        legend.background = element_blank(),
        legend.key        = element_blank())

# ── Panel B: LRR back-transformed to % change ─────────────────────────────────
pB <- ggplot(rma_results, aes(x = estimate, y = pool, fill = pool)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.15, linewidth = 0.8) +
  geom_point(size = 4, shape = 21, color = "black") +
  scale_fill_manual(values = pool_colors, guide = "none") +
  labs(x = "Treatment effect (%)", y = NULL, title = "Response ratio") +
  theme_fig +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ── Panel C: mixed model in absolute units ────────────────────────────────────
pC <- ggplot(lmer_results, aes(x = estimate, y = pool, fill = pool)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.15, linewidth = 0.8) +
  geom_point(size = 4, shape = 21, color = "black") +
  scale_fill_manual(values = pool_colors, guide = "none") +
  labs(x = expression("Treatment effect (g C kg soil"^{-1}*")"),
       y = NULL, title = "Absolute units") +
  theme_fig +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ── Assemble ──────────────────────────────────────────────────────────────────
fig_variance <- plot_grid(pA, pB, pC,
                          nrow = 1,
                          labels = c("A", "B", "C"),
                          label_size = 12,
                          rel_widths = c(1.4, 1, 1))

fig_variance <- ggdraw(fig_variance) +
  theme(plot.background = element_rect(fill = "white", color = NA))

fig_variance

ggsave(file.path(out_S01, "figS01_variance.tiff"),
       plot = fig_variance, width = 11, height = 4, dpi = 600,
       compression = "lzw")

l <- rnorm(n_studies, mean = 20, sd = sigma_between)
s <- rnorm(n_studies, mean = 10, sd = sigma_between)
sd(l)
sd(s)
