# ============================================================
# One-time environment and provenance check
# ============================================================
source(file.path("R_code_final", "00_main_simulation_config.R"))

needed_files <- c(
  "00_main_simulation_config.R", "01_h_jade_final.R",
  "02_main_simulation_functions.R", "02_li_ye_focusing_wrapper.R",
  "03_run_main_simulation.R", "04_make_main_paper_summaries.R",
  "04_make_main_focusing_summaries.R",
  "05_plot_focusing_power.R", "99_run_complete_main_simulation_suite.R"
)
missing_code <- needed_files[!file.exists(file.path(CODE_DIR, needed_files))]
if (length(missing_code)) {
  stop("Missing final main-simulation code file(s): ", paste(missing_code, collapse = ", "))
}

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
test_file <- file.path(OUTPUT_ROOT, ".__main_write_test__")
writeLines("ok", test_file); unlink(test_file)

required <- c("data.table", "TwoSampleMR", "mr.raps", "Matrix", "foreach", "doParallel")
installed <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))

cat("Required packages:\n")
print(data.frame(package = required, installed = installed, row.names = NULL))

if (!installed["mr.raps"]) {
  cat("\nInstall mr.raps with:\n")
  cat("install.packages('mr.raps', repos=c('https://mrcieu.r-universe.dev','https://cloud.r-project.org'))\n")
}

focused_file <- file.path(CODE_DIR, "Focused-main.R")
if (!file.exists(focused_file)) {
  stop("Missing Li--Ye authors' Focused-main.R at: ", focused_file)
}
focused_md5 <- unname(tools::md5sum(focused_file))
cat("\nLi--Ye Focused-main.R provenance:\n")
cat("  path:     ", focused_file, "\n", sep = "")
cat("  expected: ", FOCUSED_MAIN_EXPECTED_MD5, "\n", sep = "")
cat("  observed: ", focused_md5, "\n", sep = "")
if (!identical(focused_md5, FOCUSED_MAIN_EXPECTED_MD5)) {
  stop("Focused-main.R has changed. Restore the exact file supplied in the final-code archive.")
}

if (all(installed)) {
  cat("\nTwoSampleMR methods containing RAPS:\n")
  raps_methods <- subset(TwoSampleMR::mr_method_list(), grepl("raps", obj, ignore.case = TRUE))
  print(raps_methods)
  if (!any(raps_methods$obj == "mr_raps")) {
    stop("This TwoSampleMR installation does not expose method id 'mr_raps'.")
  }
  cat("\nEnvironment and comparator-provenance checks passed.\n")
} else {
  stop("Install the missing package(s) above before running the simulations.")
}
