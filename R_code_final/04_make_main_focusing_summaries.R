# ============================================================
# Aggregate the 12 primary simulation runs plus the two mirrored-null runs.
# Run this only after those per-setting simulations have completed.
# ============================================================

source(file.path("R_code_final", "00_main_simulation_config.R"))
suppressPackageStartupMessages(library(data.table))

# Set TRUE only for diagnostic aggregation while some runs are still pending.
# Paper tables/figures should be generated with the default FALSE.
ALLOW_PARTIAL_AGGREGATION <- FALSE

combined_dir <- file.path(OUTPUT_ROOT, "_combined_main_focusing")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

expected_dirs <- c(
  as.vector(outer(1:6, N_VALUES, function(s, n) sprintf("setup%d_N%d", s, n))),
  sprintf("setup1_mirrored_null_N%d", N_VALUES)
)

read_if_exists <- function(path) {
  if (!file.exists(path)) return(NULL)
  fread(path)
}

all_test_summaries <- list()
all_focus_summaries <- list()
missing_dirs <- character(0)
kk_test <- 1L
kk_focus <- 1L

for (dd in expected_dirs) {
  dpath <- file.path(OUTPUT_ROOT, dd)
  if (!dir.exists(dpath)) {
    missing_dirs <- c(missing_dirs, dd)
    next
  }

  tt <- read_if_exists(file.path(dpath, "directional_test_rejection_summary.csv"))
  if (!is.null(tt)) {
    tt[, source_dir := dd]
    all_test_summaries[[kk_test]] <- tt
    kk_test <- kk_test + 1L
  }

  ff <- read_if_exists(file.path(dpath, "li_ye_focusing_rejection_summary.csv"))
  if (!is.null(ff)) {
    ff[, source_dir := dd]
    all_focus_summaries[[kk_focus]] <- ff
    kk_focus <- kk_focus + 1L
  }
}

if (length(all_test_summaries) == 0L) {
  stop("No directional_test_rejection_summary.csv files were found under ", OUTPUT_ROOT)
}
if (length(missing_dirs) > 0L && !ALLOW_PARTIAL_AGGREGATION) {
  stop(
    "Aggregation is incomplete. Missing expected simulation directories: ",
    paste(missing_dirs, collapse = ", "),
    ". Run the missing simulations first, or set ALLOW_PARTIAL_AGGREGATION=TRUE for diagnostics only."
  )
}

tests <- rbindlist(all_test_summaries, fill = TRUE)
fwrite(tests, file.path(combined_dir, "ALL_directional_test_rejection_summaries.csv"))

if (length(all_focus_summaries) > 0L) {
  focus <- rbindlist(all_focus_summaries, fill = TRUE)
  fwrite(focus, file.path(combined_dir, "ALL_li_ye_focusing_summaries.csv"))
} else {
  focus <- data.table()
}

# ------------------------------------------------------------
# Manuscript-style compact summary:
# Setting-1 null, mirrored null, and median/range over the 11 non-null
# primary setting-direction combinations at each N.
# ------------------------------------------------------------
methods_expected <- c("H-JADE", "Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)")
rows <- list()
kk <- 1L

for (meth in methods_expected) {
  for (nn in N_VALUES) {
    null1 <- tests[
      design_label == "primary" & setup == 1L & N == nn &
        beta_true == 0 & method == meth,
      rejection_rate
    ]
    null2 <- tests[
      design_label == "mirrored_null" & setup == 1L & N == nn &
        beta_true == 0 & method == meth,
      rejection_rate
    ]
    alt <- tests[
      design_label == "primary" & N == nn & beta_true != 0 & method == meth,
      rejection_rate
    ]

    rows[[kk]] <- data.table(
      method = meth,
      N = nn,
      setting1_null = if (length(null1)) null1[1] else NA_real_,
      mirrored_null = if (length(null2)) null2[1] else NA_real_,
      n_nonnull_combinations = sum(is.finite(alt)),
      nonnull_median = if (any(is.finite(alt))) median(alt, na.rm = TRUE) else NA_real_,
      nonnull_min = if (any(is.finite(alt))) min(alt, na.rm = TRUE) else NA_real_,
      nonnull_max = if (any(is.finite(alt))) max(alt, na.rm = TRUE) else NA_real_
    )
    kk <- kk + 1L
  }
}

main_summary <- rbindlist(rows)
if (!ALLOW_PARTIAL_AGGREGATION) {
  bad_alt <- main_summary[n_nonnull_combinations != 11L]
  if (nrow(bad_alt) > 0L) {
    stop("Expected 11 non-null primary setting-direction combinations per method and N; aggregation check failed.")
  }
}
fwrite(main_summary, file.path(combined_dir, "focusing_main_table_summary.csv"))

# Complete primary setting-direction rejection table used for the supplement.
primary_table <- tests[design_label == "primary",
  .(setup, N, direction, beta_name, beta_true, metric_role, method,
    Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
    wilson_lower, wilson_upper, median_total_runtime_sec)
]
setorder(primary_table, setup, N, beta_name, method)
fwrite(primary_table, file.path(combined_dir, "focusing_primary_complete_table.csv"))

# Mirrored-null complete table.
mirror_table <- tests[design_label == "mirrored_null",
  .(setup, N, direction, beta_name, beta_true, metric_role, method,
    Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
    wilson_lower, wilson_upper, median_total_runtime_sec)
]
setorder(mirror_table, N, beta_name, method)
fwrite(mirror_table, file.path(combined_dir, "focusing_mirrored_null_complete_table.csv"))

# Plot-ready data: the 11 non-null primary combinations per N.
power_plot_data <- tests[
  design_label == "primary" & beta_true != 0,
  .(setup, N, direction, beta_name, beta_true, method,
    power = rejection_rate, mc_se, wilson_lower, wilson_upper)
]
power_plot_data[, direction_short := ifelse(beta_name == "beta21", "1->2", "2->1")]
power_plot_data[, design_direction := paste0("S", setup, " ", direction_short)]
setorder(power_plot_data, N, setup, beta_name, method)
fwrite(power_plot_data, file.path(combined_dir, "focusing_power_plot_data.csv"))

# Null calibration only, with Monte Carlo uncertainty explicit.
null_calibration <- tests[beta_true == 0,
  .(design_label, setup, N, direction, beta_name, method,
    Q_valid, rejection_rate, mc_se, wilson_lower, wilson_upper, Q_failed)
]
setorder(null_calibration, N, design_label, method)
fwrite(null_calibration, file.path(combined_dir, "focusing_null_calibration.csv"))

# Focusing panel and released small-set-rule diagnostics.
if (nrow(focus) > 0L) {
  focus_diag <- focus[, .(
    mean_candidate_p = mean(mean_candidate_p, na.rm = TRUE),
    min_candidate_p = min(min_candidate_p, na.rm = TRUE),
    max_candidate_p = max(max_candidate_p, na.rm = TRUE),
    mean_focused_n = mean(mean_focused_n, na.rm = TRUE),
    min_focused_n = min(min_focused_n, na.rm = TRUE),
    max_focused_n = max(max_focused_n, na.rm = TRUE),
    mean_small_rule_rate = mean(small_focused_rule_rate, na.rm = TRUE),
    max_small_rule_rate = max(small_focused_rule_rate, na.rm = TRUE),
    mean_empty_candidate_rate = mean(empty_candidate_panel_rate, na.rm = TRUE),
    median_total_runtime_sec = median(median_total_runtime_sec, na.rm = TRUE)
  ), by = .(design_label, N, method)]
  setorder(focus_diag, design_label, N, method)
  fwrite(focus_diag, file.path(combined_dir, "li_ye_panel_smallset_runtime_diagnostics.csv"))
}

# Like-for-like directional-test runtime summaries. For H-JADE this is point
# estimation plus its MBB inference because the comparison is based on a test;
# focusing runtime includes directional preprocessing and the released test.
runtime_summary <- tests[, .(
  median_across_design_directions_sec = median(median_total_runtime_sec, na.rm = TRUE),
  min_across_design_directions_sec = min(median_total_runtime_sec, na.rm = TRUE),
  max_across_design_directions_sec = max(median_total_runtime_sec, na.rm = TRUE)
), by = .(design_label, N, method)]
setorder(runtime_summary, design_label, N, method)
fwrite(runtime_summary, file.path(combined_dir, "directional_test_runtime_summary.csv"))

writeLines(c(
  "Combined main + Li--Ye focusing summary",
  paste0("Generated: ", Sys.time()),
  paste0("Output root: ", OUTPUT_ROOT),
  paste0("Missing expected directories at aggregation time: ",
         if (length(missing_dirs)) paste(missing_dirs, collapse = ", ") else "none"),
  "The compact main-table summary expects 11 non-null primary setting-direction combinations at each N.",
  "Do not treat power comparisons as calibrated until the null-calibration table has also been inspected."
), file.path(combined_dir, "aggregation_notes.txt"))

cat("Combined summaries written to:\n", combined_dir, "\n", sep = "")
if (length(missing_dirs)) {
  cat("Missing directories (aggregation was partial):\n  ",
      paste(missing_dirs, collapse = "\n  "), "\n", sep = "")
}
