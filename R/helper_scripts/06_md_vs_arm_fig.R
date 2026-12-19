# =============================================================================
# 06_md_vs_arm_fig.R
# Part 6 figure: does a mean-difference (MD) meta-analysis give the same answer
# as a mixed model on the reported treatment and control means?
# Toy data, 0-10 cm only (72 studies from 05_toy_data.R / 06_md_vs_arm_data.R).
#
# Four models, all fitted to the same studies, each weighted two ways:
#                        inverse-variance weighted          unweighted
#   mean difference      rma(yi, vi)                        lm(yi ~ 1)  (mean of T - C, t-interval)
#   mixed model (arms)   rma.mv(mean, vi, mods = ~ trt,     lmer(mean ~ trt + (1 | study_id))
#                          random = ~ arm | study_id)
#
# The dashed line is the TRUE average effect over these studies (answer key).
#
# TENTATIVE (Dec 19 2026): how to weight the mixed model on arm means is not
# settled. The inverse-variance version here (rma.mv, known arm variances,
# random = ~ arm | study_id, UN) is one reasonable choice by analogy to
# bivariate meta-analysis (van Houwelingen et al. 2002), not established
# practice. Also revisit random vs fixed study intercepts (White et al. 2019).
#
# Input:  Output/06_md_vs_arm_data/toy_0_10cm_studies.csv, toy_0_10cm_arms.csv
# Output: Output/06_md_vs_arm_fig/fig_md_vs_arm.tiff, estimates.csv
#
# Called from the master Rmd with source(..., print.eval = TRUE); can also be
# run on its own.
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(metafor)
library(lme4)
library(lmerTest)
library(here)

out_06f <- here("Output", "06_md_vs_arm_fig")
dir.create(out_06f, recursive = TRUE, showWarnings = FALSE)

studies <- read_csv(here("Output", "06_md_vs_arm_data", "toy_0_10cm_studies.csv"), show_col_types = FALSE)
arms    <- read_csv(here("Output", "06_md_vs_arm_data", "toy_0_10cm_arms.csv"),    show_col_types = FALSE)

true_effect <- mean(studies$true_md)

# ── Effect sizes: mean difference T - C and its sampling variance ────────────
# vi = trt_sd^2 / trt_n + ctl_sd^2 / ctl_n
es <- escalc(measure = "MD",
             m1i = trt_mean, sd1i = trt_sd, n1i = trt_n,
             m2i = ctl_mean, sd2i = ctl_sd, n2i = ctl_n,
             data = studies)

arms <- arms %>%
  mutate(study_id = factor(study_id),
         arm      = factor(arm, levels = c("control", "treatment")),
         vi       = sd^2 / n)

# ── 1. Mean difference, inverse-variance weighted (standard meta-analysis) ───
m_md_iv <- rma(yi, vi, data = es, method = "REML")

# ── 2. Mean difference, unweighted (average of T - C, t-interval) ────────────
m_md_unw <- lm(yi ~ 1, data = es)

# ── 3. Mixed model on arm means, inverse-variance weighted (known variances) ─
m_arm_iv <- rma.mv(mean, vi, mods = ~ trt,
                   random = ~ arm | study_id, struct = "UN",
                   data = arms, method = "REML")

# ── 4. Mixed model on arm means, unweighted ──────────────────────────────────
m_arm_unw <- lmerTest::lmer(mean ~ trt + (1 | study_id), data = arms, REML = TRUE)

# ── Collect estimates ─────────────────────────────────────────────────────────
ci_md_unw  <- confint(m_md_unw)
cf_arm_unw <- summary(m_arm_unw)$coefficients["trt", ]
t_arm_unw  <- qt(0.975, cf_arm_unw[["df"]])
i_trt      <- which(rownames(m_arm_iv$beta) == "trt")

est <- tibble(
  framework = c("Mean difference", "Mean difference", "Mixed model", "Mixed model"),
  weighting = c("Inverse-variance", "Unweighted", "Inverse-variance", "Unweighted"),
  estimate  = c(coef(m_md_iv)[[1]],
                coef(m_md_unw)[[1]],
                m_arm_iv$beta[i_trt, 1],
                cf_arm_unw[["Estimate"]]),
  ci_lb     = c(m_md_iv$ci.lb,
                ci_md_unw[1, 1],
                m_arm_iv$ci.lb[i_trt],
                cf_arm_unw[["Estimate"]] - t_arm_unw * cf_arm_unw[["Std. Error"]]),
  ci_ub     = c(m_md_iv$ci.ub,
                ci_md_unw[1, 2],
                m_arm_iv$ci.ub[i_trt],
                cf_arm_unw[["Estimate"]] + t_arm_unw * cf_arm_unw[["Std. Error"]])
) %>%
  mutate(label = factor(paste0(framework, ", ", tolower(weighting)),
                        levels = rev(paste0(framework, ", ", tolower(weighting)))))

write_csv(select(est, -label), file.path(out_06f, "estimates.csv"))

cat(sprintf("Studies: %d | true average effect (answer key): %.2f g C/kg\n\n",
            nrow(studies), true_effect))
print(as.data.frame(select(est, framework, weighting, estimate, ci_lb, ci_ub)), digits = 3)
cat(sprintf("\nCheck: unweighted MD vs unweighted mixed model, difference in estimate = %.2g g C/kg\n",
            est$estimate[2] - est$estimate[4]))

# ── Figure ────────────────────────────────────────────────────────────────────
fig_md_vs_arm <- ggplot(est, aes(x = estimate, y = label, colour = weighting)) +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_vline(xintercept = true_effect, linetype = "dashed") +
  annotate("text", x = true_effect, y = 4.45, hjust = -0.05, vjust = 0, size = 3.2,
           label = sprintf("True average effect: %.2f", true_effect)) +
  geom_linerange(aes(xmin = ci_lb, xmax = ci_ub), linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("Inverse-variance" = "#0072B2", "Unweighted" = "#E69F00")) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  labs(x = expression(paste("Treatment effect, T - C (g C kg soil"^{-1}, "), 95% CI")),
       y = NULL, colour = NULL) +
  theme_bw() +
  theme(panel.grid      = element_blank(),
        axis.text       = element_text(size = 10),
        legend.position = "bottom")

fig_md_vs_arm

ggsave(file.path(out_06f, "fig_md_vs_arm.tiff"),
       plot = fig_md_vs_arm, width = 6.5, height = 3.5, dpi = 600,
       compression = "lzw")
