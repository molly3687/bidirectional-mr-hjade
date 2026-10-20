# Final main-paper forest plot for the real-data analysis
#
# This script uses the CSV written by realdata_all3_fast_final.R and creates
# the PDF/PNG used in the manuscript. It deliberately contains no statistical
# recomputation: only ordering, labels and figure styling are changed.
#
# Usage:
#   1. Set out_dir to the folder containing MAIN_realdata_forest_plot_input.csv.
#   2. source("realdata_forest_plot_final.R")
#
# The plotting block can also replace the original forest-plot block in
# Section 12 of realdata_all3_fast_final.R.

library(data.table)
library(ggplot2)
library(grid)

if (!exists("out_dir")) {
  out_dir <- file.path(getwd(), "outputs", "real_data", "main")
}

infile <- file.path(out_dir, "MAIN_realdata_forest_plot_input.csv")
if (!file.exists(infile)) {
  stop("Cannot find: ", infile)
}

plot_dat <- fread(infile)

method_levels <- c(
  "Weighted median",
  "MR-Egger",
  "IVW",
  "RAPS",
  "H-JADE"
)

direction_levels <- c(
  "BMI -> T2D",
  "T2D -> BMI",
  "Depression -> IBD",
  "IBD -> Depression",
  "T2D -> Hypertension",
  "Hypertension -> T2D"
)

direction_labels <- c(
  "BMI -> T2D"          = "BMI \u2192 T2D",
  "T2D -> BMI"          = "T2D \u2192 BMI",
  "Depression -> IBD"   = "Depression \u2192 IBD",
  "IBD -> Depression"   = "IBD \u2192 Depression",
  "T2D -> Hypertension" = "T2D \u2192 Hypertension",
  "Hypertension -> T2D" = "Hypertension \u2192 T2D"
)

plot_dat[, method_plot := factor(method, levels = method_levels)]
plot_dat[, direction_facet := factor(
  direction,
  levels = direction_levels,
  labels = direction_labels
)]

p_main <- ggplot(plot_dat, aes(x = estimate, y = method_plot)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    alpha = 0.65
  ) +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper),
    height = 0.16,
    linewidth = 0.45
  ) +
  geom_point(size = 1.9) +
  facet_wrap(~ direction_facet, ncol = 2, scales = "free_x") +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.08))) +
  labs(x = "Estimate (95% CI)", y = NULL) +
  theme_classic(base_size = 10.5) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "plain",
      size = 10.5,
      margin = margin(b = 4)
    ),
    axis.title.x = element_text(size = 10.5, margin = margin(t = 7)),
    axis.text.x = element_text(size = 9.0),
    axis.text.y = element_text(size = 9.5, margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing.x = unit(1.15, "lines"),
    panel.spacing.y = unit(1.35, "lines"),
    plot.margin = margin(5, 7, 4, 5)
  )

# cairo_pdf gives more reliable embedding of the Unicode arrow on Windows.
ggsave(
  filename = file.path(out_dir, "fig_realdata_forest.pdf"),
  plot = p_main,
  device = grDevices::cairo_pdf,
  width = 7.2,
  height = 7.5,
  units = "in"
)

ggsave(
  filename = file.path(out_dir, "fig_realdata_forest.png"),
  plot = p_main,
  width = 7.2,
  height = 7.5,
  units = "in",
  dpi = 400
)

cat("Saved:\n")
cat("  ", file.path(out_dir, "fig_realdata_forest.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "fig_realdata_forest.png"), "\n", sep = "")
