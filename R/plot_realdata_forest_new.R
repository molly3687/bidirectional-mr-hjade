# Load with source("plot_realdata_forest_new.R"); then call real_hjade_plot()
.project_dir <- local({
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- Filter(function(x) is.character(x) && length(x) == 1L &&
                    !is.na(x) && nzchar(x) && file.exists(x), paths)
  if (!length(paths)) stop("Use source() to load this analysis script.")
  dirname(normalizePath(paths[[length(paths)]], winslash = "/", mustWork = TRUE))
})
if (!identical(normalizePath(getwd(), winslash = "/"), .project_dir)) {
  setwd(.project_dir)
}

real_hjade_plot <- function(envir = .GlobalEnv) {
  evalq({
# Forest plot of the three real-data trait pairs and five estimators.

output_dir <- file.path(dirname(.project_dir), "outputs", "real_data", "main")
hjade_csv <- file.path(dirname(.project_dir), "outputs", "real_data", "hjade",
                       "HJADE_scaled_MBB_results.csv")
mr_csv <- file.path(dirname(.project_dir), "outputs", "real_data", "directional_mr",
                    "MR_3pairs_all_methods_results.csv")
combined_csv <- file.path(output_dir, "REALDATA_three_pairs_results.csv")
# An existing combined CSV can be supplied when the GWAS analyses were run separately.
external_csv <- Sys.getenv("BIMR_REALDATA_RESULTS_CSV", unset = "")
if (nzchar(external_csv)) {
  if (!file.exists(external_csv)) stop("Missing combined results: ", external_csv)
  d <- read.csv(external_csv, stringsAsFactors=FALSE, check.names=FALSE)
} else {
  if (!file.exists(hjade_csv) || !file.exists(mr_csv))
    stop("Missing H-JADE or directional MR results; run the relevant analyses first, ",
         "or set BIMR_REALDATA_RESULTS_CSV to an existing combined CSV.")
  a <- read.csv(hjade_csv, stringsAsFactors=FALSE, check.names=FALSE)
  b <- read.csv(mr_csv, stringsAsFactors=FALSE, check.names=FALSE)
  a$method <- "H-JADE"
  a$nsnp <- a$n_snps
  a$status <- "ok"
  cols <- c("pair_id", "direction", "method", "estimate", "se",
            "ci_lower", "ci_upper", "nsnp", "status")
  if (length(setdiff(cols, names(a))) || length(setdiff(cols, names(b))))
    stop("H-JADE and MR results have incompatible column names.")
  d <- rbind(a[,cols,drop=FALSE], b[,cols,drop=FALSE])
}

if (!requireNamespace("ggplot2", quietly = TRUE))
  stop("The ggplot2 package is required.")
if (!all(c("pair_id", "direction", "method", "estimate", "se",
           "ci_lower", "ci_upper", "nsnp") %in% names(d)))
  stop("Missing required result columns.")
if ("status" %in% names(d) && any(!is.na(d$status) & d$status != "ok"))
  stop("Some results have non-OK status. Inspect the source analyses.")
pair_ids <- c("LDL_CHD", "APOB_CHD", "TG_T2D")
direction_levels <- c(
  "LDL-C -> CHD", "CHD -> LDL-C",
  "ApoB -> CHD", "CHD -> ApoB",
  "TG -> T2D", "T2D -> TG"
)
method_levels <- c("H-JADE", "IVW", "MR-Egger", "MR-RAPS", "Weighted median")
d <- d[d$pair_id %in% pair_ids, , drop = FALSE]
if (!setequal(unique(d$pair_id), pair_ids))
  stop("The result CSV must include all three requested trait pairs.")
if (!setequal(unique(d$direction), direction_levels))
  stop("Unexpected or missing directions: ",
       paste(setdiff(direction_levels, unique(d$direction)), collapse=", "))
if (!setequal(unique(d$method), method_levels))
  stop("Unexpected or missing methods.")
if (nrow(d) != 30L ||
    anyDuplicated(d[, c("pair_id", "direction", "method")]))
  stop("Expected exactly 30 unique rows (6 directions x 5 methods).")
# Check all six direction-method panels, including the expected pair identifier.
expected <- data.frame(
  pair_id = rep(pair_ids, each=2L),
  direction = direction_levels,
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(expected))) {
  x <- d[d$pair_id == expected$pair_id[i] &
         d$direction == expected$direction[i],,drop=FALSE]
  if (!setequal(x$method, method_levels) || nrow(x) != length(method_levels)) {
    stop("Incomplete method panel for: ", expected$direction[i])
  }
}
num_cols <- c("estimate", "se", "ci_lower", "ci_upper")
if (any(!is.finite(as.matrix(d[, num_cols]))))
  stop("One or more effect estimates, SEs, or CI bounds are not finite.")
if (any(d$se <= 0) || any(d$ci_lower > d$estimate) ||
    any(d$ci_upper < d$estimate))
  stop("Invalid SE or confidence interval in results CSV.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(d, combined_csv, row.names=FALSE)

# Main figure includes the estimated coefficients, NOT odds ratios:
# the panels mix lipid-to-log-odds and reverse directions, so do not exponentiate.
d$method_plot <- factor(d$method, levels = rev(method_levels))
d$direction_plot <- factor(
  d$direction, levels = direction_levels,
  labels = c("LDL-C  ->  CHD", "CHD  ->  LDL-C",
             "ApoB  ->  CHD", "CHD  ->  ApoB",
             "TG  ->  T2D", "T2D  ->  TG")
)
d$hjade <- d$method == "H-JADE"

library(ggplot2)
p <- ggplot(d, aes(x = estimate, y = method_plot)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.33,
             colour = "grey60") +
  geom_segment(aes(x = ci_lower, xend = ci_upper, yend = method_plot),
               linewidth = 0.50, colour = "grey35") +
  geom_point(data = d[!d$hjade, , drop = FALSE],
             shape = 21, fill = "white", colour = "black",
             size = 2.1, stroke = 0.5) +
  geom_point(data = d[d$hjade, , drop = FALSE],
             shape = 16, colour = "black", size = 2.5) +
  facet_wrap(~ direction_plot, ncol = 2L, scales = "free_x") +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(n.breaks = 5) +
  labs(x = "Estimated causal coefficient (95% CI)", y = NULL) +
  theme_bw(base_size = 10.5) +
  theme(
    strip.background = element_rect(fill = "grey93", colour = "grey75"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(0.8, "lines"),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 8.5),
    plot.margin = margin(6, 7, 6, 5)
  )

pdf_file <- file.path(output_dir, "fig_realdata_forest_new.pdf")
png_file <- file.path(output_dir, "fig_realdata_forest_new.png")
# ggsave uses base PDF device; no additional fonts or graphics packages needed.
ggsave(pdf_file, plot = p, width = 7.4, height = 7.9,
       units = "in", limitsize = FALSE)
ggsave(png_file, plot = p, width = 7.4, height = 7.9,
       units = "in", dpi = 300, bg = "white", limitsize = FALSE)
print(p)
cat("\nForest plot saved to:\n  ", pdf_file,
    "\n  ", png_file, "\n", sep = "")

  }, envir = envir)
}
