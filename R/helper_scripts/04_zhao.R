# =============================================================================
# 04_zhao.R
# Figure 4: reanalysis of Zhao et al. (2025, GCB): SOC, MAOC and POC under
# land-use change, as log response ratios and in absolute units.
#
# Input:  Data/Zhao_et_al_2025_data_sources.csv
# Output: Output/04_zhao/fig4_Zhao.tiff
#
# The two sections below are the two Zhao chunks from the master Rmd, copied
# exactly. The only changes: the read_csv() line uses here(), and ggsave()
# writes to Output/04_zhao with LZW compression.
#
# Called from the master Rmd with source(..., print.eval = TRUE) so tables and
# plots print as they did in the Rmd. Can also be run on its own.
# =============================================================================

library(ggplot2)
library(dplyr)
library(lme4)
library(lmerTest)
library(tidyr)
library(stringr)
library(cowplot)
library(metafor)
library(tibble)
library(here)

out_04 <- here("Output", "04_zhao")
dir.create(out_04, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# CHUNK: zhao_2025_gcb_re_make_meta_analysis
# =============================================================================

df.z <- readr::read_csv(here("Data", "Zhao_et_al_2025_data_sources.csv"), show_col_types = FALSE)

colnames(df.z) <- c(
  "id",
  "title",
  "latitude",
  "longitude",
  "luc_a",
  "c_moc_g_kg",
  "t_moc_g_kg",
  "c_soc_g_kg",
  "t_soc_g_kg",
  "c_poc_g_kg",
  "t_poc_g_kg"
)

# 1) Map luc_a to panels (edit patterns if your luc_a labels differ)
df.z.2 <- df.z %>%
  mutate(
    direction = case_when(
      str_detect(luc_a, "\\+") ~ "Restoration",
      str_detect(luc_a, "-")   ~ "Degradation",
      TRUE                     ~ NA_character_
    )
  )

#add soc_class
df.z.2 <- df.z.2 %>%
  mutate(soc_class = ifelse(c_soc_g_kg <= 10, "poor", "rich"))


#create a concatenation of title with integer representing different locations (lat / long) within a paper
df.z.2 <- df.z.2 %>%
  group_by(title) %>%
  mutate(
    loc_num = as.integer(factor(paste(latitude, longitude))),
    n_locs  = n_distinct(paste(latitude, longitude)),
    site_id = ifelse(n_locs > 1, paste0(title, "_", loc_num), title)
  ) %>%
  ungroup() %>%
  dplyr::select(-loc_num, -n_locs)

# 2) Compute effect sizes (LRR = ln(T/C)) for pools + fractions
#    Fractions: fMAOC = MAOC/SOC, fPOC = POC/SOC
effects_long <- df.z.2 %>%
  mutate(
    # fractions in control / treatment
    c_fmaoc = c_moc_g_kg / c_soc_g_kg,
    t_fmaoc = t_moc_g_kg / t_soc_g_kg,
    c_fpoc  = c_poc_g_kg / c_soc_g_kg,
    t_fpoc  = t_poc_g_kg / t_soc_g_kg,

    # LRRs (drop later if any are invalid)
    lrr_soc   = log(t_soc_g_kg / c_soc_g_kg),
    lrr_maoc  = log(t_moc_g_kg / c_moc_g_kg),
    lrr_poc   = log(t_poc_g_kg / c_poc_g_kg),
    lrr_fmaoc = log(t_fmaoc / c_fmaoc),
    lrr_fpoc  = log(t_fpoc  / c_fpoc)
  ) %>%
  dplyr::select(site_id, direction, soc_class, starts_with("lrr_")) %>%
  pivot_longer(
    cols = starts_with("lrr_"),
    names_to = "response",
    values_to = "yi"
  ) %>%
  mutate(
    response = recode(
      response,
      lrr_soc   = "SOC",
      lrr_maoc  = "MAOC",
      lrr_poc   = "POC",
      lrr_fmaoc = "fMAOC",
      lrr_fpoc  = "fPOC"
    ),
    response = factor(response, levels = c("SOC", "MAOC", "POC", "fMAOC", "fPOC"))
  ) %>%
  # Keep only usable values: finite, not NA
  filter(!is.na(direction), !is.na(soc_class), is.finite(yi))

# 3) Meta-analysis helper
#    - Uses equal within-effect variance (vi = 1) because we don't have SD/n
#    - Then applies robust SEs clustered by 'title' (study id proxy)
fit_meta <- function(dat) {
  # Need at least a few points
  if (nrow(dat) < 3) return(NULL)

  # Random-effects meta-analysis (REML)
  m <- rma.uni(yi = yi, vi = rep(1, nrow(dat)), method = "REML", data = dat)

  # Robust SE clustered by study (site_id)
  # metafor::robust gives cluster-robust inference
  mr <- robust(m, cluster = dat$site_id)

  # Pull estimate + robust CI + p
  out <- tibble(
    estimate = as.numeric(mr$b),
    ci_lb    = as.numeric(mr$ci.lb),
    ci_ub    = as.numeric(mr$ci.ub),
    pval     = as.numeric(mr$pval),
    k        = dplyr::n_distinct(dat$site_id),
    n_study  = dplyr::n_distinct(dat$site_id)
  )
  out
}

# 4) Run meta-analyses per panel x response
meta_sum <- effects_long %>%
  group_by(direction, response) %>%
  group_modify(~{
    res <- fit_meta(.x)
    if (is.null(res)) return(tibble())
    res
  }) %>%
  ungroup() %>%
  mutate(
    stars = case_when(
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ ""
    ),
    # label like the figure: "SOC-493"
    y_lab = paste0(as.character(response), "-", k)
  )

meta_sum
# View(meta_sum)

# --- Colors approximating the figure ---
resp_colors <- c(
  "SOC"   = "#8B1A1A",   # dark red
  "MAOC"  = "#C9A227",   # gold
  "POC"   = "#1F3A6E",   # dark navy
  "fMAOC" = "#2E7D52",   # dark green
  "fPOC"  = "#5B9BD5"    # steel blue
)

# --- Fix ordering ---
# ggplot draws y bottom-to-top, so fPOC first → SOC ends up at top
meta_sum_plot <- meta_sum %>%
  mutate(
    response  = factor(response,  levels = c("fPOC", "fMAOC", "POC", "MAOC", "SOC")),
    direction = factor(direction, levels = c("Restoration", "Degradation"))
  ) %>%
  arrange(direction, response) %>%
  mutate(y_lab = factor(y_lab, levels = unique(y_lab)))  # preserves sort order as factor

# --- Plot ---
p2 <- ggplot(meta_sum_plot, aes(x = estimate, y = y_lab, color = response)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = ci_lb, xmax = ci_ub), height = 0.15) +
  geom_point(size = 3) +
  geom_text(
    aes(x = ci_ub, label = stars),   # anchored to CI upper end, not estimate
    color = "black",
    hjust = -0.2, vjust = 0.5,
    size  = 4.5
  ) +
  scale_color_manual(values = resp_colors) +
  facet_wrap(~direction, nrow = 1, scales = "free_y") +  # free_y = labels on both panels
  labs(x = "Mean effect size (LRR with 95% CI)", y = NULL) +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 11),
    panel.grid       = element_blank(),
    legend.position  = "none",
    axis.text.y      = element_text(size = 10)
  )

p2

###the initial SOC partitionin figure

# ── meta_sum: add soc_class to group_by ───────────────────────────────────────
meta_sum_soc <- effects_long %>%
  group_by(direction, response, soc_class) %>%
  group_modify(~{
    res <- fit_meta(.x)
    if (is.null(res)) return(tibble())
    res
  }) %>%
  ungroup() %>%
  mutate(
    stars = case_when(
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ ""
    )
  )

# ── Plot: LRR version, SOC/MAOC/POC only ─────────────────────────────────────
soc_colors <- c("rich" = "#8B1A1A", "poor" = "#C9A227")

meta_sum_plot <- meta_sum_soc %>%
  filter(response %in% c("SOC", "MAOC", "POC")) %>%
  mutate(
    response  = factor(response,  levels = c("SOC", "MAOC", "POC")),
    direction = factor(direction, levels = c("Restoration", "Degradation")),
    soc_class = factor(soc_class, levels = c("poor", "rich"))
  )

p.z.lrr <- ggplot(meta_sum_plot,
                   aes(x = estimate, y = soc_class, color = soc_class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = ci_lb, xmax = ci_ub), height = 0) +
  geom_point(size = 3) +
  geom_text(
    aes(x = ci_ub, label = stars),
    color = "black", hjust = -0.2, vjust = 0.5, size = 4
  ) +
    geom_text(
    aes(x = -1.1, label = k),
    hjust = 0, color = "black", size = 3.2
  ) +
  scale_color_manual(
    values = soc_colors,
    labels = c("rich" = "Initial rich SOC (>10 g/kg)",
               "poor" = "Initial poor SOC (≤10 g/kg)"),
    name   = NULL
  ) +
  scale_y_discrete(labels = NULL) +
  scale_x_continuous(limits = c(-1.2, 1.2), breaks = c(-1, 0, 1)) +
  facet_grid(response ~ direction) +
  coord_cartesian(clip = "off") +
  labs(x = "Mean effect size (LRR with 95% CI)", y = NULL) +
  geom_text(
    data = meta_sum_plot %>% distinct(response, direction),
    aes(x = 1.15, y = 2.4, label = response),
    inherit.aes = FALSE,
    hjust = 1, vjust = 1, fontface = "bold", size = 3.5, color = "black"
  ) +
  theme_bw() +
  theme(
    strip.background     = element_blank(),
    strip.text           = element_text(face = "bold", size = 10),
    panel.grid           = element_blank(),
    axis.text.y          = element_blank(),
    axis.ticks.y         = element_blank(),
    legend.position      = "top",
    legend.justification = "right",
    plot.margin          = margin(5, 5, 5, 35)
  ) +
  theme(strip.text.y = element_blank())

p.z.lrr


# =============================================================================
# CHUNK: zhao_2025_gcb_plotting
# =============================================================================

# ── 1. Build long format with all 5 pools ─────────────────────────────────────
df_long <- df.z.2 %>%
  mutate(
    direction = case_when(
      str_detect(luc_a, "\\+") ~ "Restoration",
      str_detect(luc_a, "-")   ~ "Degradation"
    ),
    # fractions computed before pivoting
    c_fmaoc = c_moc_g_kg / c_soc_g_kg,
    t_fmaoc = t_moc_g_kg / t_soc_g_kg,
    c_fpoc  = c_poc_g_kg / c_soc_g_kg,
    t_fpoc  = t_poc_g_kg / t_soc_g_kg
  ) %>%
  filter(!is.na(direction), !is.na(soc_class)) %>%
  dplyr::select(site_id, direction, soc_class,
         c_soc_g_kg, t_soc_g_kg,
         c_moc_g_kg, t_moc_g_kg,
         c_poc_g_kg, t_poc_g_kg,
         c_fmaoc,    t_fmaoc,
         c_fpoc,     t_fpoc) %>%
  pivot_longer(
    cols      = -c(site_id, direction, soc_class),
    names_to  = "var",
    values_to = "value"
  ) %>%
  mutate(
    condition = ifelse(str_starts(var, "c_"), 0L, 1L),
    # fmaoc/fpoc checked first — both contain "moc"/"poc" so order matters
    pool = case_when(
      str_detect(var, "fmaoc") ~ "fMAOC",
      str_detect(var, "fpoc")  ~ "fPOC",
      str_detect(var, "soc")   ~ "SOC",
      str_detect(var, "moc")   ~ "MAOC",
      str_detect(var, "poc")   ~ "POC"
    ),
    pool = factor(pool, levels = c("SOC", "MAOC", "POC", "fMAOC", "fPOC"))
  ) %>%
  filter(is.finite(value))

# ── 2. Fit helper ─────────────────────────────────────────────────────────────
fit_luc_model <- function(dat) {
  if (n_distinct(dat$site_id) < 3) return(tibble())
  fit    <- lmerTest::lmer(value ~ condition + (1 | site_id), data = dat, REML = TRUE)
  cf     <- summary(fit)$coefficients["condition", ]
  t_crit <- qt(0.975, df = cf["df"])
  tibble(
    estimate = cf["Estimate"],
    se       = cf["Std. Error"],
    lo       = cf["Estimate"] - t_crit * cf["Std. Error"],
    hi       = cf["Estimate"] + t_crit * cf["Std. Error"],
    pval     = cf["Pr(>|t|)"],
    k        = dplyr::n_distinct(dat$site_id),
    n_sites  = n_distinct(dat$site_id)
  )
}

# ── 3. Run ────────────────────────────────────────────────────────────────────
results <- df_long %>%
  group_by(direction, soc_class, pool) %>%
  group_modify(~ fit_luc_model(.x)) %>%
  ungroup() %>%
  mutate(
    stars     = case_when(
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ ""
    ),
    soc_class = factor(soc_class, levels = c("poor", "rich")),
    direction = factor(direction, levels = c("Restoration", "Degradation"))
  )

# ── 4. Plot ───────────────────────────────────────────────────────────────────
soc_colors <- c("rich" = "#8B1A1A", "poor" = "#C9A227")

p.z.mm <- ggplot(subset(results, pool != "fPOC" & pool != "fMAOC"), aes(x = estimate, y = soc_class, color = soc_class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) +
  geom_point(size = 3) +
  geom_text(
    aes(x = hi, label = stars),
    color = "black", hjust = -0.2, vjust = 0.5, size = 4
  ) +
  geom_text(
    aes(x = -13, label = k),
    hjust = 1.3, color = "black", size = 3.2
  ) +
  scale_color_manual(
    values = soc_colors,
    labels = c("rich" = "Initial rich SOC (>10 g/kg)",
               "poor" = "Initial poor SOC (≤10 g/kg)"),
    name   = NULL
  ) +
  scale_y_discrete(labels = NULL) +
   scale_x_continuous(limits = c(-15, 15), breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  # free_x is important here — g/kg and fraction scales are incomparable
  facet_grid(pool ~ direction) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Mean absolute change (g C/kg soil)",
    y = NULL
  ) +
  geom_text(
    data = subset(results, pool != "fPOC" & pool != "fMAOC") %>% distinct(pool, direction),
    aes(x = 15, y = 2.4, label = pool),
    inherit.aes = FALSE,
    hjust = 1, vjust = 1, fontface = "bold", size = 3.5, color = "black"
  ) +
  theme_bw() +
  theme(
    strip.background     = element_blank(),
    strip.text           = element_text(face = "bold", size = 10),
    panel.grid           = element_blank(),
    axis.text.y          = element_blank(),
    axis.ticks.y         = element_blank(),
    legend.position      = "top",
    legend.justification = "right",
    plot.margin          = margin(5, 5, 5, 35)
  ) +
  theme(strip.text.y = element_blank())

p.z.mm

label_es <- ggdraw() +
  draw_label("Response ratio", angle = 90, fontface = "bold", size = 10)
label_mm <- ggdraw() +
  draw_label("Absolute units", angle = 90, fontface = "bold", size = 10)

row1_lab <- plot_grid(label_es, p.z.lrr, ncol = 2, rel_widths = c(0.08, 1))
row2_lab <- plot_grid(label_mm, p.z.mm,  ncol = 2, rel_widths = c(0.08, 1))

fig.4 <- plot_grid(row1_lab, row2_lab, nrow = 2, labels = c("A", "B"), label_size = 12)

fig.4 

ggsave(file.path(out_04, "fig4_Zhao.tiff"),
       plot = fig.4, width = 6, height = 9, dpi = 600,
       compression = "lzw")
