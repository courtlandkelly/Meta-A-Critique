# =============================================================================
# 02_toy_rr_vs_abs.R
# Figure 2: toy example of why response ratios mislead.
# Two pools (control 20 vs 10 units) gain the same 3 units under treatment:
#   A = pool sizes, B = percent change (response ratio), C = absolute change.
#
# Input:  none (toy values defined below)
# Output: Output/02_toy_rr_vs_abs/fig2_syn.tiff
#
# Called from the master Rmd; can also be run on its own.
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(cowplot)
library(here)

out_02 <- here("Output", "02_toy_rr_vs_abs")
dir.create(out_02, recursive = TRUE, showWarnings = FALSE)

# ── Colors + shape/size scales ────────────────────────────────────────────────
col_large   <- "#0072B2"
col_small   <- "#E69F00"
pool_colors <- c("Large pool" = col_large, "Small pool" = col_small)
shape_vals  <- c("Control" = 22, "Treatment" = 24)
size_vals   <- c("Control" = 5,  "Treatment" = 4)

# ── Data ──────────────────────────────────────────────────────────────────────
syn_pools <- tibble(
  Pool      = factor(c("Large pool", "Small pool"),
                     levels = c("Small pool", "Large pool")),
  Control   = c(20, 10),
  Treatment = c(23, 13)
) %>%
  mutate(
    Absolute_change = Treatment - Control,
    Percent_change  = 100 * (Treatment - Control) / Control
  )

syn_long <- syn_pools %>%
  dplyr::select(Pool, Control, Treatment) %>%
  pivot_longer(c(Control, Treatment),
               names_to  = "Condition",
               values_to = "Value") %>%
  mutate(
    Condition = factor(Condition, levels = c("Control", "Treatment")),
    x         = ifelse(Condition == "Control", 0, 1)
  )

syn_coef <- syn_pools %>% mutate(estimate = 3)

# ── Shared theme ──────────────────────────────────────────────────────────────
theme_fig <- theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text        = element_text(size = 11),
    axis.title       = element_text(size = 12),
    legend.position  = "none"
  )

# ── Panel A: pool size, control vs treatment ──────────────────────────────────
pA <- ggplot(syn_long, aes(x = Value, y = Pool,
                            fill = Pool, shape = Condition, size = Condition)) +
  geom_line(aes(group = Pool, color = Pool), linewidth = 1) +
  geom_point(color = "black") +
  scale_fill_manual(values = pool_colors, guide = "none") +
  scale_color_manual(values = pool_colors, guide = "none") +
  scale_shape_manual(values = shape_vals, name = NULL) +
  scale_size_manual(values = size_vals,   guide = "none") +
  scale_x_continuous(limits = c(-1, 30)) +
  labs(x = "Pool size (units)", y = NULL) +
  theme_fig +
  theme(legend.position = c(0.25, 0.78),
        legend.background = element_blank(),
        legend.key        = element_blank())

pA_titled <- pA + ggtitle(" ") +   # blank title to match spacing
  theme(plot.title = element_text(size = 11))

# ── Panel B: percent change ───────────────────────────────────────────────────
pB <- ggplot(syn_pools, aes(x = Percent_change, y = Pool, fill = Pool)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 4, shape = 21, color = "black") +
  scale_fill_manual(values = pool_colors) +
  scale_x_continuous(limits = c(-2, 40)) +
  labs(x = "Percent change (%)", y = NULL) +
  theme_fig

# ── Panel C: absolute change ──────────────────────────────────────────────────
# RECONSTRUCTED (Dec 19 2026): the code that created pD was missing from the Rmd.
# Rebuilt from the saved figure and the unused syn_coef table, styled like Panel B.
# Compare against the old fig2_syn.tiff and adjust the x-axis limits if needed.
pD <- ggplot(syn_coef, aes(x = estimate, y = Pool, fill = Pool)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 4, shape = 21, color = "black") +
  scale_fill_manual(values = pool_colors) +
  scale_x_continuous(limits = c(-0.5, 5)) +
  labs(x = "Absolute change (units)", y = NULL) +
  theme_fig

# ── Mixed-model visualization (not used in Figure 2; kept from the Rmd) ──────
pC <- ggplot(syn_long, aes(x = x, y = Value,
                            fill = Pool, shape = Condition, size = Condition)) +
  geom_line(aes(group = Pool, color = Pool), linewidth = 1) +
  geom_point(color = "black") +
  scale_fill_manual(values = pool_colors,  guide = "none") +
  scale_color_manual(values = pool_colors, guide = "none") +
  scale_shape_manual(values = shape_vals, name = NULL) +
  scale_size_manual(values = size_vals,   guide = "none") +
  scale_x_continuous(breaks = c(0, 1),
                     labels = c("Control", "Treatment"),
                     limits = c(-0.3, 1.3)) +
  scale_y_continuous(limits = c(0, 30)) +
  labs(x = "Condition", y = "Pool size\n(units)") +
  theme_fig +
  theme(legend.position = "none",
        axis.title.y = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

# ── Method labels as plot titles ──────────────────────────────────────────────
title_theme <- theme(
  plot.title = element_text(face = "bold", size = 11, hjust = 0.5)
)

pB_titled <- pB + ggtitle("Response ratio") + title_theme +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

pD_titled <- pD + ggtitle("Absolute units") +
  labs(x = "Absolute change (units)", y = NULL) +
  title_theme +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# ── Assemble: three horizontal panels ────────────────────────────────────────
fig_syn2 <- plot_grid(
  pA_titled, pB_titled, pD_titled,
  nrow       = 1,
  labels     = c("A", "B", "C"),
  label_size = 12,
  rel_widths = c(1.2, 1, 1)
)

ggsave(file.path(out_02, "fig2_syn.tiff"),
       plot = fig_syn2, width = 10, height = 3.8, dpi = 600,
       compression = "lzw")
