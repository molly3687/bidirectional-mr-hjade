# FINAL one-click LHC-MR comparison batch.
# Safe to rerun: current-schema validation and per-dataset results are checkpointed.
# Formal LHC-MR point fits use SP_pair=50; no 30->50 sensitivity stage exists.

source(file.path("R_code_final", "20_lhcmr_final_config.R"))

validation_marker <- file.path(
  OUT_ROOT, "_point_wrapper_validation", "VALIDATION_PASS.txt"
)
validation_current <- FALSE
if (file.exists(validation_marker)) {
  marker_lines <- tryCatch(readLines(validation_marker, warn = FALSE), error = function(e) character())
  validation_current <- any(grepl(
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    marker_lines, fixed = TRUE
  ))
}
if (!validation_current) {
  source(file.path("R_code_final", "23_validate_lhcmr_point_wrapper.R"))
} else {
  cat("Current-schema LHC point-wrapper validation marker found; skipping validation rerun.\n")
}

source(file.path("R_code_final", "24_run_lhcmr_comparison_final.R"))
source(file.path("R_code_final", "25_summarise_lhcmr_comparison.R"))
source(file.path("R_code_final", "26_plot_lhcmr_comparison.R"))
