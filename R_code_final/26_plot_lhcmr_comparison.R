# ============================================================
# Plot all five benchmark estimates for C1 and C3, separately by direction.
# Run after 25_summarise_lhcmr_comparison.R.
# ============================================================

suppressPackageStartupMessages(library(data.table))
source(file.path("R_code_final", "20_lhcmr_final_config.R"))

path <- file.path(OUT_ROOT, "LHCMR_COMPARISON_ESTIMATES_LONG.csv")
if (!file.exists(path)) stop("Missing ", path, ". Run 25_summarise_lhcmr_comparison.R first.")
dt <- fread(path)

scenario_levels <- SCENARIOS
scenario_labels <- c(C1_common = "Common model", C3_shared_U = "Shared U")[scenario_levels]
methods <- c("H-JADE full", "H-JADE LHC-matched", "LHC-MR")
method_labels <- c(sprintf("H-JADE (%d)", N_INPUT), "H-JADE (LHC-matched)", "LHC-MR")
method_pch <- c(16, 15, 17)
method_col <- c("#1f77b4", "#ff7f0e", "#2ca02c")
offsets <- c(-0.17, 0, 0.17)

make_plot <- function(target_beta, truth, stub, ylab_expr) {
  d <- dt[dt$beta_name == target_beta]
  if (!nrow(d)) stop("No rows for ", target_beta)

  draw <- function() {
    xr <- c(0.55, length(scenario_levels) + 0.45)
    yr <- range(c(d$estimate[is.finite(d$estimate)], truth), finite = TRUE)
    pad <- max(0.05, diff(yr) * 0.12)
    plot(NA, NA, xlim = xr, ylim = c(yr[1] - pad, yr[2] + pad),
         xaxt = "n", xlab = "", ylab = ylab_expr)
    axis(1, at = seq_along(scenario_levels), labels = scenario_labels)
    abline(h = truth, lty = 2, lwd = 1.4)

    for (ii in seq_along(methods)) {
      z <- d[method == methods[ii]]
      for (ss in seq_along(scenario_levels)) {
        zz <- z[scenario == scenario_levels[ss]][order(rep)]
        if (!nrow(zz)) next
        jitter_rep <- if (nrow(zz) == 1L) 0 else seq(-0.05, 0.05, length.out = nrow(zz))
        xx <- ss + offsets[ii] + jitter_rep
        points(xx, zz$estimate, pch = method_pch[ii], col = method_col[ii], cex = 1.0)

        # Explicitly flag a package-selected non-converged LHC point estimate.
        if (methods[ii] == "LHC-MR" && "primary_fit_converged" %in% names(zz)) {
          bad <- which(!is.na(zz$primary_fit_converged) & !zz$primary_fit_converged & is.finite(zz$estimate))
          if (length(bad)) points(xx[bad], zz$estimate[bad], pch = 4, cex = 1.4, lwd = 1.5)
        }
      }
    }

    legend("bottomleft", legend = c(method_labels, "Truth", "LHC non-converged selected fit"),
           pch = c(method_pch, NA, 4), col = c(method_col, "black", "black"),
           lty = c(NA, NA, NA, 2, NA), lwd = c(NA, NA, NA, 1.4, NA),
           bty = "n", cex = 0.9)
  }

  pdf(file.path(OUT_ROOT, paste0(stub, ".pdf")), width = 8.4, height = 5.2, useDingbats = FALSE)
  draw(); dev.off()
  png(file.path(OUT_ROOT, paste0(stub, ".png")), width = 1500, height = 900, res = 160)
  draw(); dev.off()
}

make_plot(
  "beta12", BETA12_TRUE, "lhcmr_focused_beta12_estimates_final",
  expression(hat(beta)[12]~" (Trait 2 -> Trait 1)")
)
make_plot(
  "beta21", BETA21_TRUE, "lhcmr_focused_beta21_estimates_final",
  expression(hat(beta)[21]~" (Trait 1 -> Trait 2)")
)

cat("LHC-MR comparison figures written to:\n  ", OUT_ROOT, "\n", sep = "")
