# ============================================================
# Environment check for final MA(5) sensitivity batch
# ============================================================

source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))

required <- c("data.table", "Matrix", "parallel")
ok <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))

cat("R version: ", R.version.string, "\n", sep = "")
cat("Platform: ", R.version$platform, "\n", sep = "")
cat("Logical cores: ", parallel::detectCores(logical = TRUE), "\n", sep = "")
cat("Physical cores: ", parallel::detectCores(logical = FALSE), "\n", sep = "")
cat("\nRequired packages:\n")
print(data.frame(package = required, available = ok))

if (!all(ok)) {
  stop("Missing required package(s): ", paste(required[!ok], collapse = ", "))
}

needed_files <- c(
  "00_ma5_sensitivity_config.R",
  "01_h_jade_final.R",
  "02_ma5_sensitivity_functions.R",
  "03_run_ma5_sensitivity.R",
  "04_combine_ma5_results.R",
  "05_plot_ma5_sensitivity.R",
  "06_compare_theta0_with_main_setup6.R",
  "99_run_all_ma5_sensitivity.R"
)
paths <- file.path(CODE_DIR, needed_files)
cat("\nRequired code files:\n")
print(data.frame(file = needed_files, exists = file.exists(paths)))
if (!all(file.exists(paths))) stop("One or more MA(5) batch files are missing.")

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
test_file <- file.path(OUTPUT_ROOT, ".__write_test__")
writeLines("ok", test_file)
unlink(test_file)

cat("\nMA(5) environment check passed.\n")
