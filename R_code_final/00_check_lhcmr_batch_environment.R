source(file.path("R_code_final", "20_lhcmr_final_config.R"))

required_pkgs <- c("data.table", "parallel", "lhcMR")
missing <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

required_files <- c(
  H_JADE_PATH,
  file.path(CODE_ROOT, "21_lhcmr_point_only_wrapper.R"),
  file.path(CODE_ROOT, "22_lhcmr_comparison_functions.R"),
  file.path(CODE_ROOT, "23_validate_lhcmr_point_wrapper.R"),
  file.path(CODE_ROOT, "24_run_lhcmr_comparison_final.R"),
  file.path(CODE_ROOT, "25_summarise_lhcmr_comparison.R"),
  file.path(CODE_ROOT, "26_plot_lhcmr_comparison.R"),
  file.path(CODE_ROOT, "99_run_lhcmr_comparison_batch.R"),
  RHO_PATH,
  FULL_BIM_PATH
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Missing file(s):\n", paste(missing_files, collapse = "\n"))

source(file.path(CODE_ROOT, "21_lhcmr_point_only_wrapper.R"))
sha <- assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

cat("Environment check passed.\n")
cat("R: ", R.version.string, "\n", sep = "")
cat("lhcMR: ", as.character(packageVersion("lhcMR")), "\n", sep = "")
cat("RemoteSha: ", sha, "\n", sep = "")
cat("Logical cores: ", parallel::detectCores(logical = TRUE), "\n", sep = "")
cat("Physical cores: ", parallel::detectCores(logical = FALSE), "\n", sep = "")
cat("Configured outer workers: ", MC_WORKERS, "\n", sep = "")
cat("Causal truths: beta12=", BETA12_TRUE, ", beta21=", BETA21_TRUE, "\n", sep = "")
cat("LHC official flow: merge N=", N_INPUT, "; calculate_SP SNP_filter=", SNP_FILTER,
    " (retained ~", ceiling(N_INPUT / SNP_FILTER), "); SP_single=", SP_SINGLE,
    "; SP_pair=", SP_PAIR, "\n", sep = "")
