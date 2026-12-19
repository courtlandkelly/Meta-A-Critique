# =============================================================================
# 07_subgroups.R
# Part 7 (first try): subgroup analysis on the 0-10 cm toy studies, comparing
# the mean-difference (MD) meta-analysis with the mixed model on arm means.
#
# Three two-level subgroup variables, built from the generator's own settings
# for each study (the generator itself is not changed):
#   sg_baseline  BASELINE: the study's baseline SOC (generator C0) above or
#                below the median. In the toy data the treatment effect is
#                proportional, so high-SOC studies have larger ABSOLUTE effects:
#                this subgroup changes the level AND (through scaling) the effect.
#   sg_process   PROCESS: a noisy indicator of the study's true response size
#                (generator amp, a proportional effect). Unrelated to baseline
#                SOC: this subgroup changes the effect but not the level.
#   sg_null      NULL: a random split. Changes nothing.
#
# For each subgroup variable, four models (as in 06_md_vs_arm_fig.R):
#   MD, inverse-variance      rma(yi, vi, mods = ~ 0 + g)
#   MD, unweighted            lm(yi ~ 0 + g)
#   Mixed, inverse-variance   rma.mv(mean, vi, mods = ~ 0 + g + g:trt,
#                               random = ~ arm | study_id)        [TENTATIVE]
#   Mixed, unweighted         lmer(mean ~ 0 + g + g:trt + (1 | study_id))
# The mixed models also estimate the control LEVEL in each subgroup.
#
# Truth (answer key) = average TRUE 0-10 cm effect and control SOC per subgroup.
#
# Input:  Output/06_md_vs_arm_data/toy_0_10cm_studies.csv
# Output: Output/07_subgroups/
#           fig_subgroups.tiff         treatment effect by subgroup, per model, truth marked
#           subgroup_effects.csv       effect per subgroup + p-value for the difference
#           subgroup_levels.csv        control SOC level per subgroup (mixed models) + truth
#
# Called from the master Rmd with source(..., print.eval = TRUE).
# =============================================================================

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(metafor)
library(lme4)
library(lmerTest)
library(here)

out_07 <- here("Output", "07_subgroups")
dir.create(out_07, recursive = TRUE, showWarnings = FALSE)

studies <- read_csv(here("Output", "06_md_vs_arm_data", "toy_0_10cm_studies.csv"),
                    show_col_types = FALSE)

# ── Build the subgroups ───────────────────────────────────────────────────────
set.seed(2026)
studies <- studies %>%
  mutate(
    sg_baseline = ifelse(C0 > median(C0), "high", "low"),
    sg_process  = ifelse(amp + rnorm(n(), 0, sd(amp) / 2) > median(amp), "high", "low"),
    sg_null     = sample(rep(c("high", "low"), length.out = n()))
  )

sg_labels <- c(sg_baseline = "Baseline subgroup: low vs high baseline SOC",
               sg_process  = "Process subgroup: weak vs strong response",
               sg_null     = "Null subgroup: random split")

# Effect sizes (one row per study) and arm data (two rows per study)
es <- escalc(measure = "MD",
             m1i = trt_mean, sd1i = trt_sd, n1i = trt_n,
             m2i = ctl_mean, sd2i = ctl_sd, n2i = ctl_n,
             data = studies)

arms <- bind_rows(
  studies %>% transmute(study_id, arm = "control",   trt = 0L, mean = ctl_mean, vi = ctl_sd^2 / ctl_n,
                        sg_baseline, sg_process, sg_null),
  studies %>% transmute(study_id, arm = "treatment", trt = 1L, mean = trt_mean, vi = trt_sd^2 / trt_n,
                        sg_baseline, sg_process, sg_null)
) %>%
  mutate(study_id = factor(study_id), arm = factor(arm, levels = c("control", "treatment")))

model_levels <- c("Mean difference, inverse-variance",
                  "Mean difference, unweighted",
                  "Mixed model, inverse-variance (tentative)",
                  "Mixed model, unweighted")

# ── Fit all four models for one subgroup variable ────────────────────────────
fit_subgroup <- function(v) {
  d <- es   %>% mutate(g = factor(.data[[v]], levels = c("low", "high")))
  a <- arms %>% mutate(g = factor(.data[[v]], levels = c("low", "high")))
  grp <- c("low", "high")

  # 1. MD, inverse-variance
  m1  <- rma(yi, vi, mods = ~ 0 + g, data = d, method = "REML")
  m1d <- rma(yi, vi, mods = ~ g,     data = d, method = "REML")
  r1 <- tibble(model = model_levels[1], group = grp, estimate = as.numeric(coef(m1)),
               ci_lb = m1$ci.lb, ci_ub = m1$ci.ub, p_difference = m1d$pval[2])

  # 2. MD, unweighted
  m2  <- lm(yi ~ 0 + g, data = d); ci2 <- confint(m2)
  m2d <- lm(yi ~ g, data = d)
  r2 <- tibble(model = model_levels[2], group = grp, estimate = as.numeric(coef(m2)),
               ci_lb = ci2[, 1], ci_ub = ci2[, 2],
               p_difference = summary(m2d)$coefficients["ghigh", "Pr(>|t|)"])

  # 3. Mixed, inverse-variance (TENTATIVE weighting choice)
  m3  <- rma.mv(mean, vi, mods = ~ 0 + g + g:trt, random = ~ arm | study_id, struct = "UN",
                data = a, method = "REML")
  m3d <- rma.mv(mean, vi, mods = ~ g * trt,       random = ~ arm | study_id, struct = "UN",
                data = a, method = "REML")
  i3 <- match(c("glow:trt", "ghigh:trt"), rownames(m3$beta))
  r3 <- tibble(model = model_levels[3], group = grp, estimate = m3$beta[i3, 1],
               ci_lb = m3$ci.lb[i3], ci_ub = m3$ci.ub[i3],
               p_difference = m3d$pval[rownames(m3d$beta) == "ghigh:trt"])

  # 4. Mixed, unweighted
  m4  <- lmerTest::lmer(mean ~ 0 + g + g:trt + (1 | study_id), data = a, REML = TRUE)
  m4d <- lmerTest::lmer(mean ~ g * trt       + (1 | study_id), data = a, REML = TRUE)
  cf4 <- summary(m4)$coefficients
  rows4 <- c("glow:trt", "ghigh:trt")
  tq4 <- qt(0.975, cf4[rows4, "df"])
  r4 <- tibble(model = model_levels[4], group = grp, estimate = cf4[rows4, "Estimate"],
               ci_lb = cf4[rows4, "Estimate"] - tq4 * cf4[rows4, "Std. Error"],
               ci_ub = cf4[rows4, "Estimate"] + tq4 * cf4[rows4, "Std. Error"],
               p_difference = summary(m4d)$coefficients["ghigh:trt", "Pr(>|t|)"])

  effects <- bind_rows(r1, r2, r3, r4) %>% mutate(variable = v, .before = 1)

  # Control LEVEL per subgroup (mixed models only; MD models have no level)
  i3l <- match(c("glow", "ghigh"), rownames(m3$beta))
  levels_tbl <- bind_rows(
    tibble(model = model_levels[3], group = grp, level = m3$beta[i3l, 1],
           ci_lb = m3$ci.lb[i3l], ci_ub = m3$ci.ub[i3l]),
    tibble(model = model_levels[4], group = grp, level = cf4[c("glow", "ghigh"), "Estimate"],
           ci_lb = cf4[c("glow", "ghigh"), "Estimate"] - qt(0.975, cf4[c("glow", "ghigh"), "df"]) * cf4[c("glow", "ghigh"), "Std. Error"],
           ci_ub = cf4[c("glow", "ghigh"), "Estimate"] + qt(0.975, cf4[c("glow", "ghigh"), "df"]) * cf4[c("glow", "ghigh"), "Std. Error"])
  ) %>% mutate(variable = v, .before = 1)

  truth <- d %>% group_by(group = as.character(g)) %>%
    summarise(true_effect = mean(true_md), true_level = mean(true_ctl), n_studies = n(), .groups = "drop") %>%
    mutate(variable = v, .before = 1)

  list(effects = effects, levels = levels_tbl, truth = truth)
}

res <- lapply(names(sg_labels), fit_subgroup)
effects <- bind_rows(lapply(res, `[[`, "effects"))
levels_ <- bind_rows(lapply(res, `[[`, "levels"))
truth   <- bind_rows(lapply(res, `[[`, "truth"))

effects <- effects %>% left_join(truth %>% select(variable, group, true_effect, n_studies), by = c("variable", "group"))
levels_ <- levels_ %>% left_join(truth %>% select(variable, group, true_level), by = c("variable", "group"))

write_csv(effects, file.path(out_07, "subgroup_effects.csv"))
write_csv(levels_, file.path(out_07, "subgroup_levels.csv"))

options(width = 160)
cat("Treatment effect (T - C, g C/kg) by subgroup; p_difference tests low vs high:\n\n")
print(as.data.frame(effects %>% select(variable, model, group, n_studies, estimate, ci_lb, ci_ub, true_effect, p_difference)),
      digits = 3, row.names = FALSE)
cat("\nControl SOC LEVEL (g C/kg) by subgroup, mixed models only:\n\n")
print(as.data.frame(levels_ %>% select(variable, model, group, level, ci_lb, ci_ub, true_level)),
      digits = 3, row.names = FALSE)

# ── Figure: effect by subgroup, per model, truth marked ──────────────────────
plot_df <- effects %>%
  mutate(variable = factor(sg_labels[variable], levels = sg_labels),
         group    = factor(group, levels = c("low", "high")),
         y        = match(model, rev(model_levels)) + ifelse(group == "high", 0.15, -0.15))

truth_df <- truth %>%
  mutate(variable = factor(sg_labels[variable], levels = sg_labels),
         group    = factor(group, levels = c("low", "high")))

fig_subgroups <- ggplot(plot_df, aes(colour = group)) +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_vline(data = truth_df, aes(xintercept = true_effect, colour = group), linetype = "dashed") +
  geom_linerange(aes(xmin = ci_lb, xmax = ci_ub, y = y), linewidth = 0.7) +
  geom_point(aes(x = estimate, y = y), size = 2.5) +
  facet_wrap(~ variable, ncol = 1) +
  scale_y_continuous(breaks = 1:4, labels = rev(model_levels), expand = expansion(add = 0.4)) +
  scale_colour_manual(values = c(low = "#E69F00", high = "#0072B2"), name = "Subgroup") +
  labs(x = expression(paste("Treatment effect, T - C (g C kg soil"^{-1}, "), 95% CI")), y = NULL,
       caption = "Dashed lines: true average effect in each subgroup (answer key).") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0))

fig_subgroups

ggsave(file.path(out_07, "fig_subgroups.tiff"),
       plot = fig_subgroups, width = 7.5, height = 8, dpi = 600, compression = "lzw")
