# =============================================================================
# 01_pub_trend.R
# Figure 1: growth of soil publications and soil meta-analyses over time.
#
# Input:  Data/soil_meta_web_of_sci.csv  (Web of Science search, last updated 7 September 2026)
# Output: Output/01_pub_trend/fig1_pub_trend.tiff
#
# Called from the master Rmd; can also be run on its own.
# =============================================================================

library(ggplot2)
library(here)

out_01 <- here("Output", "01_pub_trend")
dir.create(out_01, recursive = TRUE, showWarnings = FALSE)

df.w <- readr::read_csv(here("Data", "soil_meta_web_of_sci.csv"), show_col_types = FALSE)

# search last updated: 7 September 2026
df.w <- subset(df.w, publication_years != "2027")

primary_max  <- max(df.w$soil, na.rm = TRUE)
scale_factor <- (primary_max * 0.7) / max(df.w$soil_meta, na.rm = TRUE)

fig.pub.n <- ggplot(df.w, aes(x = as.numeric(publication_years))) +
  geom_smooth(aes(y = soil, color = "All soil papers"),
              method = "loess", span = 0.5, se = FALSE, linewidth = 0.8) +
  geom_point(aes(y = soil, color = "All soil papers"),
             size = 1, shape = 1, stroke = 1) +
  geom_smooth(aes(y = soil_meta * scale_factor, color = "Soil meta-analyses"),
              method = "loess", span = 0.5, se = FALSE, linewidth = 0.8) +
  geom_point(aes(y = soil_meta * scale_factor, color = "Soil meta-analyses"),
             size = 1, shape = 1, stroke = 1) +
  scale_y_continuous(
    name   = "Total soil publications",
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08)),
    sec.axis = sec_axis(~ . / scale_factor, name = "Soil meta-analyses")
  ) +
  scale_x_continuous(breaks = seq(1900, 2025, by = 25)) +
  scale_color_manual(
    values = c("All soil papers"    = "#0072B2",
               "Soil meta-analyses" = "#E69F00")
  ) +
  labs(x = "Publication year", color = NULL) +
  theme_bw() +
  theme(
    panel.grid.minor        = element_blank(),
    panel.grid.major        = element_blank(),
    axis.text               = element_text(size = 11),
    axis.title              = element_text(size = 14),
    axis.title.y.left       = element_text(color = "#0072B2"),
    axis.text.y.left        = element_text(color = "#0072B2"),
    axis.title.y.right      = element_text(color = "#E69F00"),
    axis.text.y.right       = element_text(color = "#E69F00"),
    legend.position         = c(0.5, 0.85),
    legend.background       = element_rect(fill = "white", color = NA),
    legend.key              = element_rect(fill = "white")
  )

ggsave(
  file.path(out_01, "fig1_pub_trend.tiff"),
  plot   = fig.pub.n,
  width  = 4,
  height = 4,
  dpi    = 600,
  compression = "lzw"
)
