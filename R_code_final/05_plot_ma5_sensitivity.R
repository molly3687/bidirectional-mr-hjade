# ============================================================
# Publication-style boxplots for final MA(5) sensitivity
# Base R only; no additional plotting package required.
# ============================================================

source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined")
plot_path <- file.path(combined_dir, "MA5_PLOT_DATA.csv")
if (!file.exists(plot_path)) {
  stop("Run 04_combine_ma5_results.R first.")
}
dt <- fread(plot_path)

theta_levels <- c("(0.0, 0.0)", "(0.2, 0.5)", "(0.5, 0.5)", "(0.8, 0.5)")

make_one <- function(target_beta, truth, file_stub, ylab) {
  d <- dt[dt$beta_name == target_beta]
  d[, theta_label := factor(theta_label, levels = theta_levels)]

  # Pair N=2000 and N=5000 within each theta setting, matching the
  # manuscript display and making the increasing-N comparison immediate.
  group_levels <- as.vector(rbind(
    paste0("2000_", theta_levels),
    paste0("5000_", theta_levels)
  ))
  groups <- factor(
    paste0(d$N, "_", as.character(d$theta_label)),
    levels = group_levels
  )

  pdf(file.path(combined_dir, paste0(file_stub, ".pdf")), width = 9.2, height = 5.4)
  op <- par(mar = c(8, 4.5, 1.2, 1), las = 2)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)

  boxplot(
    d$estimate ~ groups,
    outline = TRUE,
    ylab = ylab,
    xlab = "",
    xaxt = "n"
  )
  abline(h = truth, lty = 2, lwd = 1.5)

  labs <- c(
    "(0,0)\nN=2000", "(0,0)\nN=5000",
    "(0.2,0.5)\nN=2000", "(0.2,0.5)\nN=5000",
    "(0.5,0.5)\nN=2000", "(0.5,0.5)\nN=5000",
    "(0.8,0.5)\nN=2000", "(0.8,0.5)\nN=5000"
  )
  axis(1, at = seq_along(labs), labels = labs, cex.axis = 0.82)

  invisible(NULL)
}

make_one("beta12", BETA12, "fig_local_dependence_beta12_final",
         expression(hat(beta)[12]))
make_one("beta21", BETA21, "fig_local_dependence_beta21_final",
         expression(hat(beta)[21]))

cat("MA(5) figures written to:\n", combined_dir, "\n", sep = "")
