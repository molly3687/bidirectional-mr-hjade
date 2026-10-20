# ============================================================
# Rebuild the paper Li--Ye/H-JADE power figures after replacing Setting 2
# by the independent new-seed rerun. No simulation is performed here.
# ============================================================

source(file.path("R_code_final", "00_setting2_newseed_config.R"))
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined_setting2_newseed")
in_file <- file.path(combined_dir, "focusing_power_plot_data_REPLACE_S2_NEWSEED.csv")
if (!file.exists(in_file)) {
  message("Merged old+new focusing data not found; skipping whole-paper power figures.\n",
          "The new Setting-2 Li--Ye/H-JADE rows are still available in SETTING2_NEWSEED_FOCUSING_PAPER_ROWS.csv.")
} else {
  dat <- fread(in_file)
  methods <- c("H-JADE", "Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)")
  method_cols <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")
  method_pch <- c(16, 15, 17, 18)

  order_key <- data.table(
    setup = c(1L, 2L,2L, 3L,3L, 4L,4L, 5L,5L, 6L,6L),
    beta_name = c("beta21", rep(c("beta21", "beta12"), 5L))
  )
  order_key[, x := .I]
  order_key[, label := paste0("S", setup, " ", ifelse(beta_name == "beta21", "1\u21922", "2\u21921"))]

  dat <- merge(dat, order_key, by = c("setup", "beta_name"), all.x = TRUE)
  if (anyNA(dat$x)) stop("Unexpected setting/direction in merged focusing power data.")

  for (nn in N_VALUES) {
    dd <- dat[N == nn]
    expected <- nrow(order_key) * length(methods)
    if (nrow(dd) != expected) {
      stop("Expected ", expected, " power rows for N=", nn, "; found ", nrow(dd), ".")
    }

    png_file <- file.path(combined_dir, sprintf("power_comparison_N%d_REPLACE_S2_NEWSEED.png", nn))
    pdf_file <- file.path(combined_dir, sprintf("power_comparison_N%d_REPLACE_S2_NEWSEED.pdf", nn))

    draw_plot <- function() {
      par(mar = c(8.0, 4.8, 2.6, 1.2), xpd = NA)
      plot(
        NA, NA,
        xlim = c(0.5, nrow(order_key) + 0.5), ylim = c(0, 1.05),
        xaxt = "n", xlab = "", ylab = "Empirical power",
        cex.lab = 1.25, cex.axis = 1.05
      )
      axis(1, at = order_key$x, labels = order_key$label, las = 2, cex.axis = 0.95)
      mtext("Simulation setting and causal direction", side = 1, line = 6.2, cex = 1.15)

      for (ii in seq_along(methods)) {
        z <- dd[method == methods[ii]][order(x)]
        if (nrow(z) != nrow(order_key)) stop("Missing method rows for ", methods[ii], ", N=", nn)
        lines(z$x, z$power, type = "o", lwd = 2, pch = method_pch[ii],
              col = method_cols[ii], cex = 1.05)
      }
      legend(
        "top", inset = c(0, -0.12), horiz = TRUE, bty = "n",
        legend = methods, col = method_cols, pch = method_pch,
        lwd = 2, pt.cex = 1.05, cex = 1.05
      )
    }

    png(png_file, width = 1800, height = 800, res = 150)
    draw_plot()
    dev.off()

    pdf(pdf_file, width = 12, height = 5.4, useDingbats = FALSE)
    draw_plot()
    dev.off()
  }

  cat("Updated whole-paper power figures written to:\n", combined_dir, "\n", sep = "")
}
