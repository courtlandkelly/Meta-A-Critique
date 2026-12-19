# =============================================================================
# 03_rocci.R
# Figure 3: reanalysis of Rocci et al. (2021, STOTEN), N fertilization,
# topsoil, SOC / MAOC / POC in g C / kg soil: response ratio vs absolute units.
#
# Input:  Data/Roccietal_GC-SOM-MA_data.csv
# Output: Output/03_rocci/fig3_Rocci.tiff
#
# The four sections below are the four Rocci chunks from the master Rmd,
# copied exactly. The only changes: the read.csv() line uses here(), and
# ggsave() writes to Output/03_rocci with LZW compression.
#
# Called from the master Rmd with source(..., print.eval = TRUE) so the
# cleaning diagnostics print as they did in the Rmd. Can also be run alone.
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

out_03 <- here("Output", "03_rocci")
dir.create(out_03, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# CHUNK: rocci_2021_stoten_data_cleaning
# =============================================================================

df.r <- read.csv(here("Data", "Roccietal_GC-SOM-MA_data.csv"))

#cleaning up
df.r <- df.r %>%
  mutate(Biome_Spec = str_squish(Biome_Spec),          # removes extra/trailing spaces
         Biome_Spec = na_if(Biome_Spec, ""),           # blank → NA
         Biome_Spec = recode(Biome_Spec,
           "convential tillage"       = "conventional tillage",
           "confierous"               = "coniferous",
           "partial resdue retention" = "partial residue retention"
         ))

#making sure that text entries that should be identical for pair_id construction later are, in fact, identical
df.r <- df.r %>%
  mutate(
    Dom_Veg = str_squish(Dom_Veg),
    Dom_Veg = na_if(Dom_Veg, ""),
    Dom_Veg = recode(Dom_Veg, "Corn" = "corn")
  )

#recreate Figure 2, top panel only 

#in Rocci et al, "Soil_Depth" refers to the LENGTH of the sampling increment; a 100 to 120cm soil sample woul have Soil_Depth == 20; creating depth_upper and depth_lower from 'Depth_decriptor' 


# ── Summary of N-rate observations by reporting unit and BD availability ──────
df_n_summary <- df.r %>%
  filter(grepl("N", GC_factor, ignore.case = TRUE)) %>%
  mutate(
    unit_category = case_when(
      grepl("g/kg|mg/kg|gC/kg", Response_units, ignore.case = TRUE) ~ "Concentration",
      grepl("Mg/ha|g/m2|kg/ha|MgC/ha", Response_units, ignore.case = TRUE) ~ "Stock",
      TRUE ~ "Other"
    ),
    has_BD = !is.na(Soil_Bd)
  ) %>%
  group_by(unit_category) %>%
  summarise(
    n_obs        = n(),
    n_with_BD    = sum(has_BD),
    pct_with_BD  = round(100 * mean(has_BD), 1),
    .groups = "drop"
  ) %>%
  arrange(desc(n_obs))

df_n_summary

# ── Also print total N observations and unique units for sanity check ─────────
df.r %>%
  filter(grepl("N", GC_factor, ignore.case = TRUE)) %>%
  count(Response_units, sort = TRUE)

#filtering to gC/kg soil

# ── 1. Filter to N fertilization  ────────────────────
df_n <- df.r %>% filter(grepl("N", GC_factor, ignore.case = TRUE)) %>% 
  filter(Response_units =="gC/kg soil") %>%
  mutate(
    depth_upper = as.numeric(sub(" to .*", "", Depth_decriptor)),
    depth_lower = as.numeric(sub(".* to ", "", Depth_decriptor)),
    depth_inc   = depth_lower - depth_upper
  ) 

#for ID == 163 (Yanni et al 2016), they report just a bunch of individual soils. Here I append a unique number to their Soil_Type, which is otherwise identical for all soils, so Soil_Type can be used to distinguish them:
df_n <- df_n %>%
   mutate(
    Soil_Type = if_else(
      ID == 163,
      paste0(Soil_Type, "_", row_number()),
      Soil_Type
    )
  )

#for  ID == 138, there are two soil types distinguished only by texture; creating the distinguishing Soil_Type here (same general logic as for ID == 163)
df_n <- df_n %>%
  mutate(
    Soil_Type = case_when(
      ID == 138 & Per_sand == 72.80 ~ paste0(Soil_Type, "_1"),
      ID == 138 & Per_sand == 61.50 ~ paste0(Soil_Type, "_2"),
      TRUE ~ Soil_Type
    )
  )

#and finally, for ID == 218, there are very subtly different observations for the N+eCO2, as noted in the 'LQ_CN' column; here I append to the GC_factor 
df_n <- df_n %>%
group_by(ID, GC_factor) %>%
  mutate(
    GC_factor = if_else(
      ID == 218 & GC_factor == "N+eCO2",
      paste0(GC_factor, "_", row_number()),
      GC_factor
    )
  ) %>%
  ungroup()

# ── 1. Pair ID and Experiment ID ──────────────────────────────────────────────────────────
df_n <- df_n %>%
  mutate(pair_id = paste(ID, GC_factor, State_Region, Soil_Type, Biome_Spec, Dom_Veg, N_Type, N_rate_total, N_rate_by.year, Exp_Length,  sep = "_"), #this is for calculation of C concentration within a profile
         exp_id = paste(ID, Soil_Type)) # this is for use as random effect 

# ── 2. Layer classification ───────────────────────────────────────────────────
df_n <- df_n %>%
  mutate(
    layer = case_when(
      depth_upper < 30 & depth_lower <= 30 ~ "topsoil",
      depth_upper >= 30                    ~ "subsoil",
      TRUE                                 ~ "discard"   # straddles 30 cm
    )
  )

# ── 3. Overlap detection ──────────────────────────────────────────────────────
has_overlap <- function(u, l) {
  n <- length(u)
  if (n <= 1) return(FALSE)
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      if (u[i] < l[j] && u[j] < l[i]) return(TRUE)
    }
  }
  FALSE
}

overlap_groups <- df_n %>%
  filter(layer != "discard") %>%
  group_by(pair_id, layer) %>%
  summarise(overlapping = has_overlap(depth_upper, depth_lower), .groups = "drop") %>%
  filter(overlapping)

# ── 4. Flag, print, exclude ───────────────────────────────────────────────────
df_n <- df_n %>%
  mutate(
    overlap_flag = paste(pair_id, layer) %in% paste(overlap_groups$pair_id, overlap_groups$layer)
  )

flagged_rows <- df_n %>%
  filter(overlap_flag) %>%
  dplyr::select(pair_id, layer, Depth_decriptor, depth_upper, depth_lower)

print(flagged_rows)
cat(sprintf("\n%d rows flagged in %d group\u00d7layer combinations\n",
            nrow(flagged_rows), nrow(overlap_groups)))

# ── 5. Clean dataset ──────────────────────────────────────────────────────────
df_clean <- df_n %>%
  filter(layer != "discard", !overlap_flag)
#excluded observaitons are: 0-50cm, and 20-40cm


# ── Weighted mean helper ───────────────────────────────────────────────────────
wt_mean <- function(x, w) {
  keep <- is.finite(x) & is.finite(w)
  if (sum(keep) == 0) return(NA_real_)
  sum(x[keep] * w[keep]) / sum(w[keep])
}

# ── Depth-weighted averages ────────────────────────────────────────────────────
df_avg <- df_clean %>%
  group_by(pair_id, layer) %>%
  summarise(
    ID             = first(ID),
    exp_id         = first(exp_id),
    N_Type         = first(N_Type),
    N_rate_total   = first(N_rate_total),
    N_rate_by.year = first(N_rate_by.year),
    Biome_Spec     = first(Biome_Spec),
    Dom_Veg        = first(Dom_Veg),
    Total_trt_final   = wt_mean(Total_trt_final,   depth_inc),
    Total_cntrl_final = wt_mean(Total_cntrl_final,  depth_inc),
    MAOM_trt_final    = wt_mean(MAOM_trt_final,    depth_inc),
    MAOM_cntrl_final  = wt_mean(MAOM_cntrl_final,   depth_inc),
    POM_trt_final     = wt_mean(POM_trt_final,     depth_inc),
    POM_cntrl_final   = wt_mean(POM_cntrl_final,    depth_inc),
    n_depths       = n(),
    max_depth      = max(depth_lower),
    Total_trt_err_final   = wt_mean(Total_trt_err_final,   depth_inc),
    Total_cntrl_err_final = wt_mean(Total_cntrl_err_final, depth_inc),
    Total_trt_N           = first(Total_trt_N),
    Total_cntrl_N         = first(Total_cntrl_N),
    MAOM_trt_err_final    = wt_mean(MAOM_trt_err_final,    depth_inc),
    MAOM_cntrl_err_final  = wt_mean(MAOM_cntrl_err_final,  depth_inc),
    MAOM_trt_N            = first(MAOM_trt_N),
    MAOM_cntrl_N          = first(MAOM_cntrl_N),
    POM_trt_err_final     = wt_mean(POM_trt_err_final,     depth_inc),
    POM_cntrl_err_final   = wt_mean(POM_cntrl_err_final,   depth_inc),
    POM_trt_N             = first(POM_trt_N),
    POM_cntrl_N           = first(POM_cntrl_N),
    .groups = "drop"
  )

ggplot(df_avg, aes(ID, max_depth, color = layer)) + geom_point() + geom_hline(yintercept = 30)

# ── 1. Reshape helper ─────────────────────────────────────────────────────────
reshape_pool <- function(dat, trt_col, ctrl_col) {
  dat %>%
    filter(
      is.finite(.data[[trt_col]]),
      is.finite(.data[[ctrl_col]]),
      is.finite(max_depth_c),
      .data[[trt_col]] > 0,
      .data[[ctrl_col]] > 0
    ) %>%
    dplyr::select(ID, pair_id, exp_id, max_depth_c, all_of(c(trt_col, ctrl_col))) %>%
    pivot_longer(
      cols     = all_of(c(trt_col, ctrl_col)),
      names_to = "arm", values_to = "value"
    ) %>%
    mutate(condition = ifelse(arm == trt_col, 1L, 0L))
}

# ── 2. Filter to topsoil and center depth ────────────────────────────────────
df_top     <- df_avg %>% filter(layer == "topsoil")
depth_mean <- mean(df_top$max_depth, na.rm = TRUE)
df_top     <- df_top %>% mutate(max_depth_c = max_depth - depth_mean)

# How many unique studies per pool after cleaning?
reshape_pool(df_top, "Total_trt_final", "Total_cntrl_final") %>% 
  summarise(n_studies = n_distinct(ID), n_pairs = n_distinct(pair_id))

reshape_pool(df_top, "MAOM_trt_final", "MAOM_cntrl_final") %>% 
  summarise(n_studies = n_distinct(ID), n_pairs = n_distinct(pair_id))

reshape_pool(df_top, "POM_trt_final", "POM_cntrl_final") %>% 
  summarise(n_studies = n_distinct(ID), n_pairs = n_distinct(pair_id))


# =============================================================================
# CHUNK: rocci_2021_stoten_response_ratio
# =============================================================================

fit_pool_lrr <- function(dat, m_trt, sd_trt, n_trt, m_ctrl, sd_ctrl, n_ctrl) {
  d <- dat %>%
    filter(
      is.finite(.data[[m_trt]]),  is.finite(.data[[m_ctrl]]),
      is.finite(.data[[sd_trt]]), is.finite(.data[[sd_ctrl]]),
      is.finite(.data[[n_trt]]),  is.finite(.data[[n_ctrl]]),
      .data[[m_trt]] > 0,         .data[[m_ctrl]] > 0
    )

  d <- escalc(
    measure = "ROM",
    m1i  = d[[m_trt]],  sd1i = d[[sd_trt]],  n1i = d[[n_trt]],
    m2i  = d[[m_ctrl]], sd2i = d[[sd_ctrl]], n2i = d[[n_ctrl]],
    data  = d
  ) %>%
    filter(is.finite(yi), is.finite(vi))

  res <- rma.mv(yi, vi,
                random = ~ 1 | ID / pair_id,
                method = "REML",
                data   = d)

  tibble(
    mpc   = (exp(as.numeric(coef(res))) - 1) * 100,
    ci_lb = (exp(res$ci.lb) - 1) * 100,
    ci_ub = (exp(res$ci.ub) - 1) * 100,
    pval  = res$pval,
    k     = nrow(d)
  )
}

results <- bind_rows(
  fit_pool_lrr(df_top, "Total_trt_final", "Total_trt_err_final", "Total_trt_N",
                       "Total_cntrl_final", "Total_cntrl_err_final", "Total_cntrl_N") %>%
    mutate(pool = "SOC"),
  fit_pool_lrr(df_top, "MAOM_trt_final", "MAOM_trt_err_final", "MAOM_trt_N",
                       "MAOM_cntrl_final", "MAOM_cntrl_err_final", "MAOM_cntrl_N") %>%
    mutate(pool = "MAOC"),
  fit_pool_lrr(df_top, "POM_trt_final", "POM_trt_err_final", "POM_trt_N",
                       "POM_cntrl_final", "POM_cntrl_err_final", "POM_cntrl_N") %>%
    mutate(pool = "POC")
) %>%
  mutate(pool = factor(pool, levels = c("POC", "MAOC", "SOC")))



# =============================================================================
# CHUNK: rocci_2021_stoten_absolute_units
# =============================================================================

# ── 3. Fit helper ─────────────────────────────────────────────────────────────
fit_pool_lmer <- function(dat) {
  if (n_distinct(dat$ID) < 3) return(tibble())
  
  fit      <- lmerTest::lmer(
    value ~ condition * max_depth_c + (1 | pair_id),
    data = dat, REML = TRUE
  )
  coef_mat <- summary(fit)$coefficients
  if (!"condition" %in% rownames(coef_mat)) return(tibble())
  
  cf       <- coef_mat["condition", ]
  cf_int   <- coef_mat["condition:max_depth_c", ]
  t_crit   <- qt(0.975, df = cf["df"])
  t_crit_i <- qt(0.975, df = cf_int["df"])
  
  tibble(
    estimate     = cf["Estimate"],
    se           = cf["Std. Error"],
    lo           = cf["Estimate"] - t_crit * cf["Std. Error"],
    hi           = cf["Estimate"] + t_crit * cf["Std. Error"],
    pval         = cf["Pr(>|t|)"],
    int_estimate = cf_int["Estimate"],
    int_se       = cf_int["Std. Error"],
    int_lo       = cf_int["Estimate"] - t_crit_i * cf_int["Std. Error"],
    int_hi       = cf_int["Estimate"] + t_crit_i * cf_int["Std. Error"],
    int_pval     = cf_int["Pr(>|t|)"],
    k            = n_distinct(dat$pair_id)
  )
}

# ── 4. Run ────────────────────────────────────────────────────────────────────
results_lmer <- bind_rows(
  reshape_pool(df_top, "Total_trt_final", "Total_cntrl_final") %>%
    fit_pool_lmer() %>% mutate(pool = "SOC"),
  reshape_pool(df_top, "MAOM_trt_final",  "MAOM_cntrl_final")  %>%
    fit_pool_lmer() %>% mutate(pool = "MAOC"),
  reshape_pool(df_top, "POM_trt_final",   "POM_cntrl_final")   %>%
    fit_pool_lmer() %>% mutate(pool = "POC")
) %>%
  mutate(pool = factor(pool, levels = c("POC", "MAOC", "SOC")))


# =============================================================================
# CHUNK: rocci_2021_stoten_visualize
# =============================================================================

# ── Rocci panel A: pool concentration distributions ─────────────────────────

df_top_long <- df_top %>%
  select(pair_id, ID,
         SOC_ctrl  = Total_cntrl_final, SOC_trt  = Total_trt_final,
         MAOC_ctrl = MAOM_cntrl_final,  MAOC_trt = MAOM_trt_final,
         POC_ctrl  = POM_cntrl_final,   POC_trt  = POM_trt_final) %>%
  pivot_longer(
    cols      = -c(pair_id, ID),
    names_to  = c("pool", "condition"),
    names_sep = "_",
    values_to = "value"
  ) %>%
  filter(is.finite(value)) %>%
  mutate(
    pool      = factor(pool, levels = c("POC", "MAOC", "SOC")),
    condition = factor(condition,
                       levels = c("trt", "ctrl"),
                       labels = c("N-amended", "Control"))
  )

pA_rocci <- ggplot(df_top_long,
                   aes(x = value, y = pool)) +
  geom_boxplot(aes(fill = condition),
               alpha = 0.4, outlier.shape = NA, width = 0.5,
               position = position_dodge(0.7)) +
  geom_jitter(aes(fill = condition),
              shape = 21, color = "black",
              position = position_jitterdodge(jitter.height = 0,
                                              dodge.width   = 0.7,
                                              jitter.width  = 0.15),
              size = 1.5, alpha = 0.2) +
   scale_fill_manual(values = c("Control" = "grey85", "N-amended" = "grey25"),
                  breaks = c("Control", "N-amended"),
                  name = NULL) +
  labs(x = expression("SOC concentration (g C kg soil"^{-1}*")"),
       y = NULL) +
  ggtitle(" ") +  
  theme_bw() + # blank title for spacing (#1)
  theme(legend.position   = c(0.8, 0.3),
        legend.background = element_blank(),
        legend.key        = element_blank(),
        panel.grid        = element_blank())


# ── Plot response ratios  ───────────────────────────────────────────────────────────────────
p.r.2 <- ggplot(results, aes(y = pool, x = mpc, xmin = ci_lb, xmax = ci_ub)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(height = 0.15) +
  geom_point(aes(shape = pool, fill = pool), size = 4) +
  geom_text(aes(x = Inf, label = paste0("k = ", k)),
            hjust = 1.1, size = 3.5) +
  scale_shape_manual(values = c("SOC" = 23, "MAOC" = 21, "POC" = 19)) +
  scale_fill_manual(values  = c("SOC" = "white", "MAOC" = "grey50", "POC" = "black")) +
  coord_cartesian(clip = "off") +
  labs(x = "Mean percent change (%)", y = NULL) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid      = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.2)))

# ------ plot absolute units --------
p.r.2.new <- ggplot(results_lmer, aes(y = pool, x = estimate, xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(height = 0.15) +
  geom_point(aes(shape = pool, fill = pool), size = 4) +
  geom_text(aes(x = Inf, label = paste0("k = ", k)),
            hjust = 1.1, size = 3.5) +
  scale_shape_manual(values = c("SOC" = 23, "MAOC" = 21, "POC" = 19)) +
  scale_fill_manual(values  = c("SOC" = "white", "MAOC" = "grey50", "POC" = "black")) +
  coord_cartesian(clip = "off") +
 labs(
  x = expression(paste("Mean absolute change (g C kg soil"^{-1},")")),
  y = NULL
) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid  = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.35)))

#-----
p.r.2_notitle     <- p.r.2     + ggtitle("Response ratio") +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())

p.r.2.new_notitle <- p.r.2.new + ggtitle("Absolute units") +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())

pA_titled <- pA_rocci + ggtitle(" ") +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5))

fig.3 <- plot_grid(
  pA_titled, p.r.2_notitle, p.r.2.new_notitle,
  nrow       = 1,
  labels     = c("A", "B", "C"),
  label_size = 12,
  rel_widths = c(1.2, 1, 1)
)
fig.3 <- ggdraw(fig.3) +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(file.path(out_03, "fig3_Rocci.tiff"),
       plot = fig.3, width = 10, height = 3.8, dpi = 600,
       compression = "lzw")
