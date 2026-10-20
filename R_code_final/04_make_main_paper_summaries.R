# ============================================================
# Combine the 12 primary Setup 1--6 simulations into paper-ready tables.
# Run only after all 12 primary setup/N jobs are complete.
# ============================================================

source(file.path("R_code_final", "00_main_simulation_config.R"))
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined_main_results")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

primary_dirs <- unlist(lapply(1:6, function(s) {
  file.path(OUTPUT_ROOT, sprintf("setup%d_N%d", s, N_VALUES))
}))

required <- c(
  "mc_all_methods_estimates_long.csv",
  "mc_all_methods_summary_bias_sd_rmse.csv",
  "mc_all_methods_ci_summary.csv",
  "mc_se_vs_empirical_sd.csv",
  "method_runtime_summary.csv",
  "method_failure_summary.csv",
  "mc_diagnostics.csv",
  "mc_settings.csv"
)

missing <- unlist(lapply(primary_dirs, function(d) {
  p <- file.path(d, required)
  p[!file.exists(p)]
}))
if (length(missing)) {
  stop("Not all 12 primary simulations are complete. Missing:\n", paste(missing, collapse = "\n"))
}

read_bind <- function(fname) {
  rbindlist(lapply(primary_dirs, function(d) fread(file.path(d, fname))), fill = TRUE)
}

est <- read_bind("mc_all_methods_estimates_long.csv")
point <- read_bind("mc_all_methods_summary_bias_sd_rmse.csv")
ci <- read_bind("mc_all_methods_ci_summary.csv")
se_sd <- read_bind("mc_se_vs_empirical_sd.csv")
runtime <- read_bind("method_runtime_summary.csv")
diag <- read_bind("mc_diagnostics.csv")
settings <- read_bind("mc_settings.csv")

# Failure files can legitimately be empty but are always written by the final code.
fail <- read_bind("method_failure_summary.csv")

setorder(est, setup, N, beta_name, method, rep)
setorder(point, setup, N, beta_name, method)
setorder(ci, setup, N, beta_name, method)

fwrite(est, file.path(combined_dir, "MAIN_ESTIMATES_LONG.csv"))
fwrite(point, file.path(combined_dir, "MAIN_POINT_ESTIMATION_TABLE.csv"))
fwrite(ci, file.path(combined_dir, "MAIN_CI_TABLE.csv"))
fwrite(se_sd, file.path(combined_dir, "MAIN_SE_VS_SD_TABLE.csv"))
fwrite(fail, file.path(combined_dir, "MAIN_FAILURE_DETAILS.csv"))
fwrite(diag, file.path(combined_dir, "MAIN_MC_DIAGNOSTICS.csv"))
fwrite(settings, file.path(combined_dir, "MAIN_SETTINGS_SNAPSHOT.csv"))

# Merge the two scientific summaries into one table that is easiest to use when
# revising the manuscript/supplement.
merge_keys <- c("design_label", "setup", "N", "method", "direction", "beta_name", "beta_true")
paper <- merge(point, ci, by = merge_keys, all = TRUE)
setorder(paper, setup, N, beta_name, method)
fwrite(paper, file.path(combined_dir, "MAIN_PAPER_TABLE_ALL_METHODS.csv"))
fwrite(paper[method == "H-JADE"], file.path(combined_dir, "MAIN_HJADE_PAPER_TABLE.csv"))

# Compact global summaries used for prose such as median/max absolute bias and
# coverage ranges. These are descriptive across the 12 setup-direction cells.

safe_min <- function(x) if (any(is.finite(x))) min(x, na.rm = TRUE) else NA_real_
safe_max <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
safe_mean <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
safe_median <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA_real_
global <- paper[, .(
  n_design_directions = .N,
  median_abs_bias = safe_median(abs(mean_bias)),
  max_abs_bias = safe_max(abs(mean_bias)),
  mean_empirical_SD = safe_mean(sd_estimate),
  mean_CI_length = safe_mean(avg_ci_length),
  median_rmse = safe_median(rmse),
  max_rmse = safe_max(rmse),
  min_coverage = safe_min(coverage_probability),
  median_coverage = safe_median(coverage_probability),
  max_coverage = safe_max(coverage_probability),
  min_ci_success = safe_min(n_ci_success),
  max_fit_failure_rate = safe_max(fit_failure_rate),
  max_ci_failure_rate = safe_max(ci_failure_rate)
), by = .(N, method)]
setorder(global, N, method)
fwrite(global, file.path(combined_dir, "MAIN_METHOD_GLOBAL_SUMMARY.csv"))

# Runtime table needs setup/N identifiers, which the per-setting runtime files do
# not carry. Reconstruct them from the source directory while binding.
runtime_rows <- list()
kk <- 1L
for (s in 1:6) {
  for (nn in N_VALUES) {
    d <- file.path(OUTPUT_ROOT, sprintf("setup%d_N%d", s, nn))
    rr <- fread(file.path(d, "method_runtime_summary.csv"))
    rr[, `:=`(setup = s, N = nn)]
    runtime_rows[[kk]] <- rr
    kk <- kk + 1L
  }
}
runtime2 <- rbindlist(runtime_rows, fill = TRUE)
setorder(runtime2, setup, N, method, direction)
fwrite(runtime2, file.path(combined_dir, "MAIN_RUNTIME_TABLE.csv"))

# Data for the normal Q-Q diagnostics used in the supplement: H-JADE, Setups 3
# and 6, N=5000, centred by the Monte Carlo mean and scaled by the empirical SD.
qq <- est[
  method == "H-JADE" & setup %in% c(3L, 6L) & N == 5000L &
    fit_success & is.finite(estimate),
  {
    x <- estimate
    sx <- stats::sd(x)
    if (!is.finite(sx) || sx <= 0) {
      .(rep = rep, normal_quantile = NA_real_, standardized_estimate = NA_real_)
    } else {
      ord <- order(x)
      z <- (x[ord] - mean(x)) / sx
      .(rep = rep[ord], normal_quantile = stats::qnorm(stats::ppoints(length(x))),
        standardized_estimate = z)
    }
  },
  by = .(setup, beta_name, direction, beta_true)
]
setorder(qq, setup, beta_name, normal_quantile)
fwrite(qq, file.path(combined_dir, "MAIN_QQ_PLOT_DATA.csv"))

writeLines(c(
  "FINAL PRIMARY-SIMULATION COMBINED OUTPUTS",
  "========================================",
  "",
  "Use first when revising the paper:",
  "  MAIN_PAPER_TABLE_ALL_METHODS.csv",
  "  MAIN_HJADE_PAPER_TABLE.csv",
  "  MAIN_METHOD_GLOBAL_SUMMARY.csv",
  "  MAIN_SE_VS_SD_TABLE.csv",
  "  MAIN_FAILURE_DETAILS.csv",
  "  MAIN_QQ_PLOT_DATA.csv",
  "",
  "Li--Ye focusing summaries are written separately under:",
  "  _combined_main_focusing/",
  "",
  "All values are regenerated from the revised fixed-alpha-scale DGP."
), file.path(combined_dir, "READ_ME_FIRST_MAIN_RESULTS.txt"))

cat("Combined primary simulation tables written to:\n", combined_dir, "\n", sep = "")
