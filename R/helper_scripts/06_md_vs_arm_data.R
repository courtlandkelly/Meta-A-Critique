# =============================================================================
# 06_md_vs_arm_data.R
# Part 6 data: the toy studies used to compare a mean-difference (MD)
# meta-analysis with a mixed model on the reported treatment and control means.
#
# ONE depth only: 0-10 cm. A study is kept only if it reports an increment of
# exactly 0-10 cm. No increments are combined, cut or adjusted: every value is
# the study's reported 0-10 cm mean, SD and n.
#
# Input:  Output/05_toy_data/toy_depth_sim.rds   (made by 05_toy_data.R)
# Output: Output/06_md_vs_arm_data/
#           toy_0_10cm_studies.csv   one row per study  (for the MD meta-analysis)
#           toy_0_10cm_arms.csv      one row per arm    (for the mixed model)
#
# Columns (g C / kg soil):
#   study_id                     toy study
#   ctl_mean, ctl_sd, ctl_n      reported control mean, SD, replicates (0-10 cm)
#   trt_mean, trt_sd, trt_n      reported treatment mean, SD, replicates
#   true_ctl, true_trt, true_md  the answer key: TRUE 0-10 cm control and
#                                treatment SOC and their difference (no noise)
#   C0, amp, cv, scheme_label    generator settings for this study, for reference
#
# Called from the master Rmd; can also be run on its own.
# =============================================================================

library(dplyr)
library(tidyr)
library(readr)
library(here)

out_06 <- here("Output", "06_md_vs_arm_data")
dir.create(out_06, recursive = TRUE, showWarnings = FALSE)

toy <- readRDS(here("Output", "05_toy_data", "toy_depth_sim.rds"))

# Studies that report exactly 0-10 cm, one row per study
toy_0_10 <- toy$observed %>%
  filter(top == 0, bottom == 10) %>%
  select(study_id, treatment, mean = mean_conc, sd = sd_conc, n) %>%
  mutate(arm = recode(treatment, control = "ctl", treatment = "trt")) %>%
  select(-treatment) %>%
  pivot_wider(names_from = arm, values_from = c(mean, sd, n), names_glue = "{arm}_{.value}") %>%
  select(study_id, ctl_mean, ctl_sd, ctl_n, trt_mean, trt_sd, trt_n) %>%
  left_join(toy$truth_effects %>%
              filter(ref_depth == 10) %>%
              select(study_id, true_ctl = conc_ctl, true_trt = conc_trt, true_md = d_conc),
            by = "study_id") %>%
  left_join(toy$study_params %>% select(study_id, C0, amp, cv, scheme_label),
            by = "study_id") %>%
  arrange(study_id)

# Same studies, one row per arm (for the mixed model)
toy_0_10_arms <- bind_rows(
  toy_0_10 %>% transmute(study_id, arm = "control",   trt = 0L, mean = ctl_mean, sd = ctl_sd, n = ctl_n),
  toy_0_10 %>% transmute(study_id, arm = "treatment", trt = 1L, mean = trt_mean, sd = trt_sd, n = trt_n)
) %>%
  arrange(study_id, trt)

write_csv(toy_0_10,      file.path(out_06, "toy_0_10cm_studies.csv"))
write_csv(toy_0_10_arms, file.path(out_06, "toy_0_10cm_arms.csv"))

cat(sprintf("Toy studies in total: %d | reporting exactly 0-10 cm (kept): %d\n",
            nrow(toy$study_params), nrow(toy_0_10)))
cat(sprintf("Control SOC 0-10 cm (g C/kg): median %.1f, range %.1f-%.1f\n",
            median(toy_0_10$ctl_mean), min(toy_0_10$ctl_mean), max(toy_0_10$ctl_mean)))
cat(sprintf("True mean difference (answer key), averaged over kept studies: %.2f g C/kg\n",
            mean(toy_0_10$true_md)))
cat(sprintf("Observed mean difference, averaged over kept studies:          %.2f g C/kg\n",
            mean(toy_0_10$trt_mean - toy_0_10$ctl_mean)))
