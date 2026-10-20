# ============================================================
# Li--Ye real-data comparison: run the complete FINAL workflow
# ============================================================
# This master runner executes ONLY the Li--Ye focusing analyses:
#   1) exact-SNP-only sensitivity using local GWAS VCFs;
#   2) proxy-enabled PRIMARY analysis;
#   3) Li--Ye-only final output organization.
#
# It does NOT run or read RAPS, H-JADE, ordinary IVW, MR-Egger,
# weighted median, LHC-MR, or any other comparator.
# ============================================================

options(stringsAsFactors = FALSE)

code_dir <- file.path(getwd(), "R_code_final")

scripts <- c(
  "01_run_LiYe_exact_final.R",
  "02_run_LiYe_proxy_primary_final.R",
  "03_build_LiYe_outputs.R"
)

missing_scripts <- file.path(code_dir, scripts)[!file.exists(file.path(code_dir, scripts))]
if (length(missing_scripts) > 0L) {
  stop(
    "Missing Li--Ye runner file(s):\n",
    paste(missing_scripts, collapse = "\n")
  )
}

cat("============================================================\n")
cat("STARTING FINAL LI--YE REAL-DATA WORKFLOW\n")
cat("============================================================\n")

for (s in scripts) {
  cat("\n>>> Running ", s, "\n", sep = "")
  source(file.path(code_dir, s), local = new.env(parent = globalenv()))
  cat("<<< Completed ", s, "\n", sep = "")
}

cat("\n============================================================\n")
cat("FINAL LI--YE REAL-DATA WORKFLOW COMPLETED\n")
cat("Results: ", file.path(getwd(), "outputs", "real_data", "LiYe_realdata_final"), "\n", sep = "")
cat("Compact outputs: .../00_FINAL_OUTPUTS_10000\n")
cat("============================================================\n")
