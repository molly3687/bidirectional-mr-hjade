# ============================================================
# Paper-ready post-processing for the independent Setting-2 rerun.
# This script never modifies ORIGINAL_OUTPUT_ROOT. It writes only under the
# new OUTPUT_ROOT defined in 00_setting2_newseed_config.R.
# ============================================================

source(file.path("R_code_final", "00_setting2_newseed_config.R"))
suppressPackageStartupMessages(library(data.table))

setting2_dirs <- file.path(OUTPUT_ROOT, sprintf("setup2_N%d", N_VALUES))
combined_dir <- file.path(OUTPUT_ROOT, "_combined_setting2_newseed")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

required <- c(
  "mc_all_methods_estimates_long.csv",
  "mc_all_methods_summary_bias_sd_rmse.csv",
  "mc_all_methods_ci_summary.csv",
  "mc_se_vs_empirical_sd.csv",
  "mc_diagnostics.csv",
  "directional_test_rejection_summary.csv",
  "li_ye_focusing_rejection_summary.csv",
  "mc_settings.csv"
)
missing <- unlist(lapply(setting2_dirs, function(d) {
  p <- file.path(d, required)
  p[!file.exists(p)]
}))
if (length(missing)) {
  stop("Setting-2 rerun is incomplete. Missing:\n", paste(missing, collapse = "\n"))
}

read_bind <- function(fname) {
  rbindlist(lapply(setting2_dirs, function(d) fread(file.path(d, fname))), fill = TRUE)
}

est <- read_bind("mc_all_methods_estimates_long.csv")
point <- read_bind("mc_all_methods_summary_bias_sd_rmse.csv")
ci <- read_bind("mc_all_methods_ci_summary.csv")
se_sd <- read_bind("mc_se_vs_empirical_sd.csv")
diag <- read_bind("mc_diagnostics.csv")
tests <- read_bind("directional_test_rejection_summary.csv")
liye <- read_bind("li_ye_focusing_rejection_summary.csv")
settings <- read_bind("mc_settings.csv")

keys <- c("design_label", "setup", "N", "method", "direction", "beta_name", "beta_true")
paper <- merge(point, ci, by = keys, all = TRUE)
setorder(paper, N, beta_name, method)
setorder(est, N, beta_name, method, rep)
setorder(tests, N, beta_name, method)
setorder(liye, N, beta_name, method)

fwrite(paper, file.path(combined_dir, "SETTING2_NEWSEED_PAPER_TABLE_ALL_METHODS.csv"))
fwrite(paper[method == "H-JADE"], file.path(combined_dir, "SETTING2_NEWSEED_HJADE_PAPER_TABLE.csv"))
fwrite(se_sd, file.path(combined_dir, "SETTING2_NEWSEED_SE_VS_SD.csv"))
fwrite(tests, file.path(combined_dir, "SETTING2_NEWSEED_DIRECTIONAL_TEST_TABLE.csv"))
fwrite(liye, file.path(combined_dir, "SETTING2_NEWSEED_LIYE_FOCUSING_TABLE.csv"))
fwrite(diag, file.path(combined_dir, "SETTING2_NEWSEED_MC_DIAGNOSTICS.csv"))
fwrite(settings, file.path(combined_dir, "SETTING2_NEWSEED_SETTINGS.csv"))
fwrite(est, file.path(combined_dir, "SETTING2_NEWSEED_ESTIMATES_LONG.csv"))

# ------------------------------------------------------------
# H-JADE diagnostics aimed specifically at the previous low-coverage question.
# ------------------------------------------------------------
hj <- est[
  method == "H-JADE" & fit_success & inference_success &
    is.finite(estimate) & is.finite(se) & se > 0
]
hj[, z_studentized := (estimate - beta_true) / se]

hj_diag <- hj[, {
  emp_sd <- sd(estimate)
  mean_se <- mean(se)
  cp <- mean(covered)
  qz <- quantile(z_studentized, probs = c(0.025, 0.975), names = FALSE, na.rm = TRUE)
  list(
    Q_valid = .N,
    mean_estimate = mean(estimate),
    mean_bias = mean(estimate - beta_true),
    empirical_sd = emp_sd,
    mean_bootstrap_se = mean_se,
    median_bootstrap_se = median(se),
    ratio_mean_se_to_empirical_sd = mean_se / emp_sd,
    coverage_probability = cp,
    coverage_mc_se = sqrt(cp * (1 - cp) / .N),
    mean_z = mean(z_studentized),
    sd_z = sd(z_studentized),
    z_q025 = qz[1],
    z_q975 = qz[2],
    mean_boot_success_rate = mean(boot_success_rate)
  )
}, by = .(N, beta_name, direction, beta_true)]
setorder(hj_diag, N, beta_name)
fwrite(hj_diag, file.path(combined_dir, "SETTING2_NEWSEED_HJADE_CP_SESD_Z_DIAGNOSTICS.csv"))

# A compact Li--Ye/H-JADE table directly usable when revising the power figure.
focusing_paper <- tests[, .(
  setup, N, direction, beta_name, beta_true, method,
  Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
  wilson_lower, wilson_upper
)]
setorder(focusing_paper, N, beta_name, method)
fwrite(focusing_paper, file.path(combined_dir, "SETTING2_NEWSEED_FOCUSING_PAPER_ROWS.csv"))

# ------------------------------------------------------------
# Optional merge with the existing final Batch-1 results.
# Old files are read only; merged files are written to this new folder.
# ------------------------------------------------------------
old_main <- file.path(ORIGINAL_OUTPUT_ROOT, "_combined_main_results", "MAIN_PAPER_TABLE_ALL_METHODS.csv")
old_sesd <- file.path(ORIGINAL_OUTPUT_ROOT, "_combined_main_results", "MAIN_SE_VS_SD_TABLE.csv")
old_focus_plot <- file.path(ORIGINAL_OUTPUT_ROOT, "_combined_main_focusing", "focusing_power_plot_data.csv")
old_focus_complete <- file.path(ORIGINAL_OUTPUT_ROOT, "_combined_main_focusing", "focusing_primary_complete_table.csv")

if (file.exists(old_main)) {
  old <- fread(old_main)
  merged <- rbindlist(list(old[setup != 2L], paper), fill = TRUE, use.names = TRUE)
  setorder(merged, setup, N, beta_name, method)
  fwrite(merged, file.path(combined_dir, "MAIN_PAPER_TABLE_ALL_METHODS_REPLACE_S2_NEWSEED.csv"))

  old_s2 <- old[setup == 2L]
  cmp_keys <- c("N", "method", "direction", "beta_name", "beta_true")
  cmp <- merge(
    old_s2[, c(cmp_keys, "mean_estimate", "mean_bias", "sd_estimate", "rmse", "avg_se", "coverage_probability"), with = FALSE],
    paper[, c(cmp_keys, "mean_estimate", "mean_bias", "sd_estimate", "rmse", "avg_se", "coverage_probability"), with = FALSE],
    by = cmp_keys, suffixes = c("_old", "_new"), all = TRUE
  )
  fwrite(cmp, file.path(combined_dir, "SETTING2_OLD_VS_NEW_ALL_METHODS.csv"))
}

if (file.exists(old_sesd)) {
  old <- fread(old_sesd)
  merged <- rbindlist(list(old[setup != 2L], se_sd), fill = TRUE, use.names = TRUE)
  setorder(merged, setup, N, beta_name, method)
  fwrite(merged, file.path(combined_dir, "MAIN_SE_VS_SD_TABLE_REPLACE_S2_NEWSEED.csv"))
}

if (file.exists(old_focus_plot)) {
  old <- fread(old_focus_plot)
  new_power <- tests[beta_true != 0, .(
    setup, N, direction, beta_name, beta_true, method,
    power = rejection_rate, mc_se, wilson_lower, wilson_upper
  )]
  new_power[, direction_short := ifelse(beta_name == "beta21", "1->2", "2->1")]
  new_power[, design_direction := paste0("S", setup, " ", direction_short)]

  merged <- rbindlist(list(old[setup != 2L], new_power), fill = TRUE, use.names = TRUE)
  setorder(merged, N, setup, beta_name, method)
  fwrite(merged, file.path(combined_dir, "focusing_power_plot_data_REPLACE_S2_NEWSEED.csv"))
}

if (file.exists(old_focus_complete)) {
  old <- fread(old_focus_complete)
  new_complete <- tests[, .(
    setup, N, direction, beta_name, beta_true, metric_role, method,
    Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
    wilson_lower, wilson_upper, median_total_runtime_sec
  )]
  merged <- rbindlist(list(old[setup != 2L], new_complete), fill = TRUE, use.names = TRUE)
  setorder(merged, setup, N, beta_name, method)
  fwrite(merged, file.path(combined_dir, "focusing_primary_complete_table_REPLACE_S2_NEWSEED.csv"))

  old_s2 <- old[setup == 2L]
  cmp_keys <- c("N", "method", "direction", "beta_name", "beta_true")
  cmp <- merge(
    old_s2[, c(cmp_keys, "rejection_rate", "mc_se", "Q_valid"), with = FALSE],
    new_complete[, c(cmp_keys, "rejection_rate", "mc_se", "Q_valid"), with = FALSE],
    by = cmp_keys, suffixes = c("_old", "_new"), all = TRUE
  )
  fwrite(cmp, file.path(combined_dir, "SETTING2_OLD_VS_NEW_DIRECTIONAL_TESTS.csv"))
}

writeLines(c(
  "Independent Setting-2 rerun: paper-ready outputs",
  paste0("Generated: ", Sys.time()),
  paste0("New Monte Carlo seed base: ", MC_SEED_BASE),
  paste0("New output root: ", OUTPUT_ROOT),
  paste0("Original output root (read-only merge source): ", ORIGINAL_OUTPUT_ROOT),
  "Both N=2000 and N=5000 use Q=200 and B=200, exactly as in the primary batch.",
  "The same new replication seed stream is used across N, preserving the original nested-prefix design.",
  "Li--Ye focusing is run on the same new GWAS realization in each replication.",
  "The original Batch-1 output is never overwritten."
), file.path(combined_dir, "READ_ME_FIRST_SETTING2_NEWSEED_RESULTS.txt"))

cat("Setting-2 new-seed summaries written to:\n", combined_dir, "\n", sep = "")
