# ============================================================
# Summarise the final C1 and C3 point-estimation benchmark
# ============================================================

suppressPackageStartupMessages(library(data.table))
source(file.path("R_code_final", "20_lhcmr_final_config.R"))

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

est_files <- list.files(OUT_ROOT, pattern = "^rep_estimates\\.csv$", recursive = TRUE, full.names = TRUE)
diag_files <- list.files(OUT_ROOT, pattern = "^rep_diagnostics\\.csv$", recursive = TRUE, full.names = TRUE)

if (!length(est_files)) stop("No rep_estimates.csv files found.")
all_est <- rbindlist(lapply(est_files, fread), fill = TRUE)
all_diag <- if (length(diag_files)) rbindlist(lapply(diag_files, fread), fill = TRUE) else data.table()

# The output root may contain development-era C2/V3/V4/V5 files. Only the current
# schema and the two frozen V6 scenarios are allowed into manuscript summaries.
if (!("code_schema_version" %in% names(all_est))) {
  stop("Combined estimate files do not contain code_schema_version.")
}
all_est <- all_est[as.character(all_est$code_schema_version) == as.character(CODE_SCHEMA_VERSION) &
                   all_est$scenario %in% SCENARIOS]
if (!nrow(all_est)) stop("No current-schema C1/C3 estimate rows found.")
if (nrow(all_diag)) {
  if (!("code_schema_version" %in% names(all_diag))) {
    stop("Combined diagnostic files do not contain code_schema_version.")
  }
  all_diag <- all_diag[as.character(all_diag$code_schema_version) == as.character(CODE_SCHEMA_VERSION) &
                       all_diag$scenario %in% SCENARIOS]
}

setorder(all_est, scenario, method, beta_name, rep)
fwrite(all_est, file.path(OUT_ROOT, "LHCMR_COMPARISON_ESTIMATES_LONG.csv"))
if (nrow(all_diag)) {
  setorder(all_diag, scenario, rep)
  fwrite(all_diag, file.path(OUT_ROOT, "LHCMR_COMPARISON_DIAGNOSTICS.csv"))
}

# Primary descriptive summaries use the actual package minimum-mLL point
# estimate. Convergence is reported separately rather than silently replacing
# it with another start. With Q=5, these are descriptive benchmark summaries.
point_summary <- all_est[, .(
  Q_requested = Q,
  Q_finite = sum(is.finite(estimate)),
  mean_estimate = mean(estimate, na.rm = TRUE),
  bias = mean(estimate - truth, na.rm = TRUE),
  empirical_SD = sd(estimate, na.rm = TRUE),
  RMSE = sqrt(mean((estimate - truth)^2, na.rm = TRUE)),
  mean_abs_error = mean(abs(estimate - truth), na.rm = TRUE),
  median_abs_error = median(abs(estimate - truth), na.rm = TRUE)
), by = .(scenario, method, beta_name, direction, truth, n_used)]
fwrite(point_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_POINT_SUMMARY.csv"))

# Full five-dataset table: preferred object for the paper/supplement because
# Q=5 is too small for strong Monte Carlo-efficiency claims.
five_dataset <- dcast(
  all_est,
  scenario + rep + beta_name + direction + truth ~ method,
  value.var = "estimate"
)
fwrite(five_dataset, file.path(OUT_ROOT, "LHCMR_COMPARISON_FIVE_DATASETS.csv"))

if (nrow(all_diag)) {
  failure_summary <- all_diag[, .(
    Q = .N,
    HJADE_full_failure_rate = mean(!is.na(HJADE_full_error) & nzchar(HJADE_full_error)),
    HJADE_matched_failure_rate = mean(!is.na(HJADE_matched_error) & nzchar(HJADE_matched_error)),
    LHC_preparation_failure_rate = mean(!is.na(LHC_preparation_error) & nzchar(LHC_preparation_error)),
    LHC_pair_failure_rate = mean(!is.na(LHC_pair_error) & nzchar(LHC_pair_error)),
    LHC_package_best_nonconvergence_rate = mean(!LHC_package_best_is_converged, na.rm = TRUE),
    mean_LHC_converged_starts = mean(LHC_n_converged, na.rm = TRUE),
    min_LHC_converged_starts = if (all(is.na(LHC_n_converged))) NA_real_ else min(LHC_n_converged, na.rm = TRUE)
  ), by = scenario]
  fwrite(failure_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_FAILURE_SUMMARY.csv"))

  runtime_summary <- all_diag[, .(
    Q = .N,
    median_HJADE_full_sec = median(runtime_HJADE_full_sec, na.rm = TRUE),
    median_HJADE_matched_sec = median(runtime_HJADE_matched_sec, na.rm = TRUE),
    median_LHC_merge_sec = median(runtime_merge_sec, na.rm = TRUE),
    median_LHC_calculateSP_sec = median(runtime_calculate_SP_sec, na.rm = TRUE),
    median_LHC_pair50_sec = median(runtime_LHC_pair_start_sec, na.rm = TRUE),
    median_LHC_end_to_end_point_sec = median(runtime_LHC_end_to_end_point_sec, na.rm = TRUE)
  ), by = scenario]
  fwrite(runtime_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_RUNTIME_SUMMARY.csv"))
}

writeLines(c(
  "FINAL H-JADE vs LHC-MR FOCUSED BENCHMARK",
  "========================================",
  "",
  "Primary scientific outputs:",
  "  LHCMR_COMPARISON_FIVE_DATASETS.csv",
  "  LHCMR_COMPARISON_POINT_SUMMARY.csv",
  "  LHCMR_COMPARISON_FAILURE_SUMMARY.csv",
  "  LHCMR_COMPARISON_RUNTIME_SUMMARY.csv",
  "",
  "Interpretation policy:",
  "  * Q=5 per scenario: show all five estimates; treat bias/RMSE as descriptive.",
  "  * No coverage or SE comparison is made in C1 and C3.",
  "  * LHC timing is point estimation only: merge_sumstats on all 5000 rows + calculate_SP with SNP_filter=10 + 50-start pair fit.",
  "  * H-JADE timing is point fit only and excludes MBB.",
  "  * H-JADE full uses all 5000 observations; H-JADE matched and LHC-MR use",
  "    exactly the same panel retained by official calculate_SP(SNP_filter=10)",
  "    (about 500 observations). merge_sumstats itself receives all 5000 rows.",
  "  * Package-selected non-converged LHC solutions are retained in raw output",
  "    but explicitly flagged; best-converged solutions are diagnostic only."
), file.path(OUT_ROOT, "READ_ME_FIRST_AFTER_RUN.txt"))

cat("Summary files written to:\n  ", OUT_ROOT, "\n", sep = "")
