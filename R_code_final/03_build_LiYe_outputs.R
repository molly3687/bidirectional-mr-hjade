# ============================================================
# Li--Ye focusing real-data comparison: FINAL output builder
# ============================================================
# This file ONLY organizes Li--Ye outputs. It does not read, rerun, or
# combine H-JADE, RAPS, IVW, MR-Egger, weighted-median, or other methods.
#
# Inputs:
#   01_exact_SNP_sensitivity/*
#   02_proxy_primary/*
#
# Outputs:
#   outputs/real_data/LiYe_realdata_final/00_FINAL_OUTPUTS_10000
# ============================================================

options(stringsAsFactors = FALSE)

config_file <- file.path(getwd(), "R_code_final", "00_LiYe_config.R")
if (!file.exists(config_file)) stop("Cannot find config file: ", config_file)
source(config_file)

manifest <- LIYE_ANALYSIS_MANIFEST
summary_root <- LIYE_SUMMARY_ROOT
dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)

exact_result_file <- file.path(
  LIYE_EXACT_ROOT, "REALDATA_LiYe_exact_for_paper_and_audit.csv"
)
exact_diag_file <- file.path(
  LIYE_EXACT_ROOT, "REALDATA_LiYe_preprocessing_diagnostics.csv"
)
proxy_result_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_REALDATA_LiYe_primary_for_paper_and_audit.csv"
)
proxy_diag_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_REALDATA_LiYe_preprocessing_diagnostics.csv"
)
comparison_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_vs_EXACT_results.csv"
)

required_files <- c(
  exact_result_file, exact_diag_file, proxy_result_file, proxy_diag_file,
  comparison_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Cannot build final Li--Ye outputs. Missing file(s):\n",
    paste(missing_files, collapse = "\n"),
    "\nRun 01_run_LiYe_exact_final.R and 02_run_LiYe_proxy_primary_final.R first."
  )
}

exact <- read.csv(exact_result_file, check.names = FALSE)
exact_diag <- read.csv(exact_diag_file, check.names = FALSE)
proxy <- read.csv(proxy_result_file, check.names = FALSE)
proxy_diag <- read.csv(proxy_diag_file, check.names = FALSE)
exact_proxy <- read.csv(comparison_file, check.names = FALSE)

expected_specs <- c("FoIVW_tau1.2", "FoIVW_tau1.5", "FoMedian_tau1.5")
expected_ids <- manifest$analysis_id

validate_result_table <- function(x, label) {
  req <- c(
    "analysis_id", "method", "tau_f", "tau_s", "candidate_p",
    "strong_exp_n", "focused_n", "statistic", "pval", "pval_display",
    "reject_5pct", "small_focused_rule_trigger",
    "published_logp_rule_trigger", "released_ivw_sd_recomputed",
    "released_ivw_pval_stable", "published_ivw_pval_same_set",
    "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs",
    "median_bootstrap_N", "median_bootstrap_seed", "spec_id"
  )
  miss <- setdiff(req, names(x))
  if (length(miss) > 0L) {
    stop(label, " is missing required column(s): ", paste(miss, collapse = ", "))
  }
  if (!all(expected_ids %in% unique(x$analysis_id))) {
    stop(label, " does not contain all six directional analyses.")
  }
  if (!all(expected_specs %in% unique(x$spec_id))) {
    stop(label, " does not contain all three reported Li--Ye specifications.")
  }
  key <- paste(x$analysis_id, x$spec_id, sep = "||")
  if (anyDuplicated(key)) stop(label, " contains duplicate analysis/spec rows.")
  expected_n <- length(expected_ids) * length(expected_specs)
  if (nrow(x) != expected_n) {
    stop(label, " should contain exactly ", expected_n, " rows; observed ", nrow(x), ".")
  }
  invisible(TRUE)
}

validate_result_table(exact, "Exact-SNP result table")
validate_result_table(proxy, "Proxy-primary result table")

# Add canonical pair/direction labels from the one authoritative manifest.
manifest_keep <- manifest[, c(
  "analysis_order", "pair_id", "pair", "analysis_id", "direction",
  "exposure_trait", "outcome_trait", "exposure_id", "outcome_id"
)]

attach_manifest <- function(x) {
  drop_dup <- intersect(
    c(
      "analysis_order", "pair_id", "pair", "direction", "exposure_trait",
      "outcome_trait", "exposure_id", "outcome_id"
    ),
    names(x)
  )
  if (length(drop_dup) > 0L) x[drop_dup] <- NULL
  y <- merge(manifest_keep, x, by = "analysis_id", all.x = TRUE, sort = FALSE)
  y <- y[order(y$analysis_order, match(y$spec_id, expected_specs)), , drop = FALSE]
  rownames(y) <- NULL
  y
}

primary_long <- attach_manifest(proxy)
exact_long <- attach_manifest(exact)

# For Focused IVW the released function computes 2*(1-pnorm(z)), which can
# underflow numerically to zero. The stable recomputation 2*pnorm(-|z|) uses
# the SAME released statistic and SAME x1.2 SD, so it changes no method or
# rejection decision. For Focused Median, retain the empirical bootstrap p.
primary_long$pval_for_reporting_numeric <- ifelse(
  primary_long$method == "Focused IVW" & is.finite(primary_long$released_ivw_pval_stable),
  primary_long$released_ivw_pval_stable,
  primary_long$pval
)
exact_long$pval_for_reporting_numeric <- ifelse(
  exact_long$method == "Focused IVW" & is.finite(exact_long$released_ivw_pval_stable),
  exact_long$released_ivw_pval_stable,
  exact_long$pval
)

primary_long$analysis_role <- "primary_proxy_enabled"
exact_long$analysis_role <- "sensitivity_exact_SNP_only"

write.csv(
  primary_long,
  file.path(summary_root, "LiYe_primary_results_long.csv"),
  row.names = FALSE
)
write.csv(
  exact_long,
  file.path(summary_root, "LiYe_exact_sensitivity_results_long.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Main-paper-ready compact p-value table: six directions x three specs
# ------------------------------------------------------------------
get_spec_value <- function(x, spec, field) {
  z <- x[x$spec_id == spec, c("analysis_id", field), drop = FALSE]
  names(z)[2] <- paste0(spec, "_", field)
  z
}

main_table <- manifest_keep
for (sp in expected_specs) {
  for (field in c(
    "pval", "pval_for_reporting_numeric", "pval_display", "reject_5pct", "focused_n"
  )) {
    main_table <- merge(
      main_table,
      get_spec_value(primary_long, sp, field),
      by = "analysis_id", all.x = TRUE, sort = FALSE
    )
  }
}
main_table <- main_table[order(main_table$analysis_order), , drop = FALSE]
rownames(main_table) <- NULL
write.csv(
  main_table,
  file.path(summary_root, "LiYe_MAIN_table_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Supplement-primary table with all useful test/audit fields.
# ------------------------------------------------------------------
supp_primary <- primary_long[, c(
  "analysis_order", "pair", "direction", "analysis_id",
  "method", "spec_id", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
  "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
  "pval", "pval_display", "reject_5pct", "median_bootstrap_N",
  "median_bootstrap_seed", "small_focused_rule_trigger",
  "published_logp_rule_trigger", "released_ivw_sd_recomputed",
  "released_ivw_pval_stable", "published_ivw_pval_same_set",
  "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs"
)]
write.csv(
  supp_primary,
  file.path(summary_root, "LiYe_SUPP_primary_results_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Exact-SNP sensitivity in the same compact format.
# ------------------------------------------------------------------
supp_exact <- exact_long[, c(
  "analysis_order", "pair", "direction", "analysis_id",
  "method", "spec_id", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
  "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
  "pval", "pval_display", "reject_5pct", "median_bootstrap_N",
  "median_bootstrap_seed", "small_focused_rule_trigger",
  "published_logp_rule_trigger", "released_ivw_sd_recomputed",
  "released_ivw_pval_stable", "published_ivw_pval_same_set",
  "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs"
)]
write.csv(
  supp_exact,
  file.path(summary_root, "LiYe_SUPP_exact_SNP_sensitivity_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Exact vs proxy comparison restricted to the three reported specs.
# ------------------------------------------------------------------
exact_proxy$spec_id <- ifelse(
  exact_proxy$method == "Focused IVW" & abs(exact_proxy$tau_f - 1.2) < 1e-12,
  "FoIVW_tau1.2",
  ifelse(
    exact_proxy$method == "Focused IVW" & abs(exact_proxy$tau_f - 1.5) < 1e-12,
    "FoIVW_tau1.5",
    ifelse(
      exact_proxy$method == "Focused Median" & abs(exact_proxy$tau_f - 1.5) < 1e-12,
      "FoMedian_tau1.5",
      NA_character_
    )
  )
)
exact_proxy <- exact_proxy[
  !is.na(exact_proxy$spec_id) & exact_proxy$spec_id %in% expected_specs,
  , drop = FALSE
]
exact_proxy <- merge(
  manifest_keep[, c("analysis_order", "pair", "direction", "analysis_id")],
  exact_proxy,
  by = "analysis_id", all.x = FALSE, all.y = TRUE, sort = FALSE
)
# Add numerically stable/reporting p-values derived from the same released
# implementation (see pval_for_reporting_numeric above).
exact_report <- exact_long[, c("analysis_id", "spec_id", "pval_for_reporting_numeric")]
names(exact_report)[3] <- "exact_pval_for_reporting_numeric"
proxy_report <- primary_long[, c("analysis_id", "spec_id", "pval_for_reporting_numeric")]
names(proxy_report)[3] <- "proxy_pval_for_reporting_numeric"
exact_proxy <- merge(
  exact_proxy, exact_report,
  by = c("analysis_id", "spec_id"), all.x = TRUE, sort = FALSE
)
exact_proxy <- merge(
  exact_proxy, proxy_report,
  by = c("analysis_id", "spec_id"), all.x = TRUE, sort = FALSE
)
exact_proxy <- exact_proxy[
  order(exact_proxy$analysis_order, match(exact_proxy$spec_id, expected_specs)),
  , drop = FALSE
]
rownames(exact_proxy) <- NULL
write.csv(
  exact_proxy,
  file.path(summary_root, "LiYe_SUPP_exact_vs_proxy_comparison.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Preprocessing diagnostics: one row per direction.
# ------------------------------------------------------------------
req_proxy_diag <- c(
  "analysis_id", "clumped_target_n", "exact_only_match_n",
  "exact_only_missing_n", "exact_only_harmonised_final_n",
  "api_returned_target_n", "api_direct_target_n", "api_proxy_target_n",
  "api_still_missing_n", "harmonised_full_n", "harmonised_final_n",
  "net_target_gain_vs_exact_match", "net_final_gain_vs_exact_harmonised",
  "proxy_rsq", "proxy_align_alleles", "proxy_palindromes",
  "proxy_maf_threshold", "harmonise_action"
)
miss_diag <- setdiff(req_proxy_diag, names(proxy_diag))
if (length(miss_diag) > 0L) {
  stop("Proxy diagnostics missing column(s): ", paste(miss_diag, collapse = ", "))
}

prep <- merge(
  manifest_keep[, c("analysis_order", "pair", "direction", "analysis_id")],
  proxy_diag[, req_proxy_diag],
  by = "analysis_id", all.x = TRUE, sort = FALSE
)
prep <- prep[order(prep$analysis_order), , drop = FALSE]
rownames(prep) <- NULL
write.csv(
  prep,
  file.path(summary_root, "LiYe_SUPP_preprocessing_diagnostics.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Small-focused-set rule audit. We do NOT alter the released implementation;
# this file merely makes the released <=2 trigger and the paper-scale log(p)
# diagnostic visible for later manuscript checking.
# ------------------------------------------------------------------
rule_audit <- rbind(
  transform(
    primary_long[, c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "small_focused_rule_trigger", "published_logp_rule_trigger"
    )],
    analysis_role = "primary_proxy_enabled"
  ),
  transform(
    exact_long[, c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "small_focused_rule_trigger", "published_logp_rule_trigger"
    )],
    analysis_role = "sensitivity_exact_SNP_only"
  )
)
rule_audit$released_vs_logp_trigger_differs <- with(
  rule_audit,
  !is.na(small_focused_rule_trigger) & !is.na(published_logp_rule_trigger) &
    small_focused_rule_trigger != published_logp_rule_trigger
)
rule_audit <- rule_audit[
  order(
    match(rule_audit$analysis_role, c("primary_proxy_enabled", "sensitivity_exact_SNP_only")),
    rule_audit$analysis_order,
    match(rule_audit$spec_id, expected_specs)
  ), , drop = FALSE
]
write.csv(
  rule_audit,
  file.path(summary_root, "LiYe_small_set_rule_audit.csv"),
  row.names = FALSE
)

# Focused-IVW source discrepancy audit: released code versus literal published
# Algorithm 1 on the same focused set. This is diagnostic only; the released
# authors' code remains the primary implementation used in the manuscript.
ivw_algorithm_audit <- rbind(
  transform(
    primary_long[primary_long$method == "Focused IVW", c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "pval", "released_ivw_pval_stable", "reject_5pct",
      "published_logp_rule_trigger", "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs"
    )],
    analysis_role = "primary_proxy_enabled"
  ),
  transform(
    exact_long[exact_long$method == "Focused IVW", c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "pval", "released_ivw_pval_stable", "reject_5pct",
      "published_logp_rule_trigger", "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs"
    )],
    analysis_role = "sensitivity_exact_SNP_only"
  )
)
ivw_algorithm_audit <- ivw_algorithm_audit[
  order(
    match(ivw_algorithm_audit$analysis_role, c("primary_proxy_enabled", "sensitivity_exact_SNP_only")),
    ivw_algorithm_audit$analysis_order,
    match(ivw_algorithm_audit$spec_id, c("FoIVW_tau1.2", "FoIVW_tau1.5"))
  ), , drop = FALSE
]
write.csv(
  ivw_algorithm_audit,
  file.path(summary_root, "LiYe_FoIVW_released_vs_published_algorithm_audit.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# A compact run-status file and exact settings snapshot.
# ------------------------------------------------------------------
run_status <- data.frame(
  component = c(
    "exact_SNP_sensitivity", "proxy_primary", "final_output_builder"
  ),
  status = c("completed", "completed", "completed"),
  output_root = c(LIYE_EXACT_ROOT, LIYE_PROXY_ROOT, LIYE_SUMMARY_ROOT),
  stringsAsFactors = FALSE
)
write.csv(
  run_status,
  file.path(summary_root, "LiYe_run_status.csv"),
  row.names = FALSE
)

settings <- c(
  "Li--Ye real-data final analysis settings",
  paste0("Generated: ", Sys.time()),
  "",
  "Primary analysis: proxy-enabled outcome extraction",
  "Sensitivity analysis: exact-SNP-only outcome lookup",
  paste0("Rough exposure screen p < ", LIYE_ROUGH_SCREEN_P),
  paste0("Clumping index p <= ", LIYE_CLUMP_P1),
  paste0("Clumping r2 = ", LIYE_CLUMP_R2),
  paste0("Clumping window kb = ", LIYE_CLUMP_KB),
  paste0("Proxy r2 >= ", LIYE_PROXY_R2),
  paste0("Harmonise action = ", LIYE_HARMONISE_ACTION),
  "Focused IVW tau_f = 1.2, 1.5",
  "Focused Median tau_f = 1.5",
  paste0("Focused Median Nbs = ", LIYE_MEDIAN_NBS),
  paste0("Focused-main.R expected MD5 = ", LIYE_FOCUSED_MAIN_MD5),
  "Focused-main.R is sourced unchanged.",
  "Focused-example.R is not sourced.",
  "Released <=2 focused-set automatic rejection rule is retained.",
  "Published Algorithm 1 (<=log(p), no released x1.2 SD multiplier) is recorded only as a Focused-IVW diagnostic.",
  "All tau_s values are recomputed direction-by-direction as qnorm(1 - 1/p)."
)
writeLines(settings, file.path(summary_root, "LiYe_analysis_settings.txt"))

files_to_send <- c(
  "When you want me to inspect the Li--Ye results, send these files:",
  "",
  "1. LiYe_primary_results_long.csv",
  "2. LiYe_MAIN_table_input.csv",
  "3. LiYe_SUPP_preprocessing_diagnostics.csv",
  "4. LiYe_SUPP_exact_vs_proxy_comparison.csv",
  "5. LiYe_small_set_rule_audit.csv",
  "6. LiYe_FoIVW_released_vs_published_algorithm_audit.csv",
  "",
  "If any analysis fails, also send the relevant ERROR.csv / LiYe error file.",
  "No output from RAPS, H-JADE, IVW, MR-Egger, or weighted median is needed for this Li--Ye step."
)
writeLines(files_to_send, file.path(summary_root, "FILES_TO_SEND_CHATGPT.txt"))

liye_write_session_info(file.path(summary_root, "LiYe_output_builder_sessionInfo.txt"))

cat("\n============================================================\n")
cat("LI--YE FINAL OUTPUT BUILD FINISHED\n")
cat("Output folder:\n", summary_root, "\n", sep = "")
cat("Primary rows: ", nrow(primary_long), " (expected 18)\n", sep = "")
cat("Exact-sensitivity rows: ", nrow(exact_long), " (expected 18)\n", sep = "")
cat("See FILES_TO_SEND_CHATGPT.txt for the compact handoff list.\n")
cat("============================================================\n")
