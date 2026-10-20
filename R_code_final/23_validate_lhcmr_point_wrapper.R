# ============================================================
# Lightweight one-time validation of the point-only wrapper.
# Uses the actual C1/rep1 preparation cache, but validates only the first
# VALIDATION_STARTS pair starts. This is sufficient to verify that the
# wrapper reproduces lhcMR::lhc_mr() full-data optimisation, without paying
# for a full 50-start official+JK validation run.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lhcMR)
})

source(file.path("R_code_final", "20_lhcmr_final_config.R"))
source(file.path(CODE_ROOT, "21_lhcmr_point_only_wrapper.R"))
source(file.path(CODE_ROOT, "22_lhcmr_comparison_functions.R"))
assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
validation_root <- file.path(OUT_ROOT, "_point_wrapper_validation")
dir.create(validation_root, recursive = TRUE, showWarnings = FALSE)
marker <- file.path(validation_root, "VALIDATION_PASS.txt")

marker_current <- FALSE
if (file.exists(marker)) {
  marker_lines <- tryCatch(readLines(marker, warn = FALSE), error = function(e) character())
  marker_current <- any(grepl(paste0("Code schema: ", CODE_SCHEMA_VERSION), marker_lines, fixed = TRUE))
}

if (marker_current) {
  cat("LHC-MR point-only validation already passed for current code schema.\n")
} else {
  if (dir.exists(validation_root)) unlink(validation_root, recursive = TRUE, force = TRUE)
  dir.create(validation_root, recursive = TRUE, showWarnings = FALSE)

  base_rho <- fread(RHO_PATH)
  M_full <- nrow(fread(FULL_BIM_PATH))

  # Use the actual C1/rep1 run directory so merge_sumstats/calculate_SP are
  # computed only once and reused by the formal benchmark.
  run_dir <- file.path(OUT_ROOT, VALIDATION_SCENARIO, sprintf("rep_%03d", VALIDATION_REP))
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
  schema_ok <- FALSE
  if (file.exists(schema_marker)) {
    z <- tryCatch(readLines(schema_marker, warn = FALSE), error = function(e) character())
    schema_ok <- length(z) >= 1L && identical(z[1], CODE_SCHEMA_VERSION)
  }
  if (!schema_ok) {
    unlink(run_dir, recursive = TRUE, force = TRUE)
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    writeLines(CODE_SCHEMA_VERSION, file.path(run_dir, "CODE_SCHEMA.txt"))
  }

  dat_path <- file.path(run_dir, "dataset.rds")
  if (file.exists(dat_path)) {
    dat <- readRDS(dat_path)
  } else {
    dat <- generate_lhcmr_dataset(VALIDATION_REP, VALIDATION_SCENARIO, base_rho, M_full)
    saveRDS(dat, dat_path, compress = TRUE)
  }

  cat("Preparing actual C1/rep1 LHC inputs (this cache will be reused by the final batch).\n")
  prep <- prepare_lhc_sp_list(dat, run_dir, M_full, VALIDATION_SCENARIO, VALIDATION_REP)
  SP_full <- prep$SP_list
  if (nrow(SP_full$sp_mat) < VALIDATION_STARTS) stop("Not enough starts for validation.")

  SP_small <- SP_full
  SP_small$sp_mat <- SP_small$sp_mat[seq_len(VALIDATION_STARTS), , drop = FALSE]

  point_dir <- file.path(validation_root, "point_only")
  dir.create(point_dir, recursive = TRUE, showWarnings = FALSE)
  point_path <- file.path(point_dir, "FullRes_Trait1-Trait2.csv")
  cat(sprintf("Validating wrapper with only %d starts.\n", VALIDATION_STARTS))
  point <- lhcmr_point_only_twostep(
    SP_list = SP_small, trait.names = c("Trait1", "Trait2"), M = M_full,
    write_fullres = TRUE, fullres_path = point_path
  )

  official_dir <- file.path(validation_root, "official_nBlock2")
  dir.create(official_dir, recursive = TRUE, showWarnings = FALSE)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(official_dir)
  set.seed(MASTER_SEED + 900000L)
  # lhc_mr() necessarily continues to a minimal block-JK stage after writing
  # FullRes. The JK is irrelevant for this validation and may print mixture-fit
  # warnings with nBlock=2, so capture all console chatter to a provenance log.
  official_console <- capture.output(
    suppressWarnings(suppressMessages(lhcMR::lhc_mr(
      SP_list = SP_small,
      trait.names = c("Trait1", "Trait2"),
      param = "comp", paral_method = "lapply", nCores = 1L,
      nBlock = VALIDATION_NBLOCK, M = M_full
    ))),
    type = "output"
  )
  writeLines(official_console, file.path(validation_root, "OFFICIAL_VALIDATION_CONSOLE.txt"))
  setwd(old_wd)

  official_path <- file.path(official_dir, "FullRes_Trait1-Trait2.csv")
  if (!file.exists(official_path)) stop("Official validation FullRes was not produced.")
  official <- fread(official_path)
  point_df <- fread(point_path)
  cmp <- compare_fullres_tables(point_df, official, VALIDATION_TOL)

  validation_table <- data.table(
    pass = cmp$pass, tolerance = VALIDATION_TOL,
    max_abs_diff = cmp$max_abs_diff, details = cmp$details,
    validation_starts = VALIDATION_STARTS,
    lhcMR_version = as.character(packageVersion("lhcMR")),
    RemoteSha = utils::packageDescription("lhcMR")$RemoteSha
  )
  fwrite(validation_table, file.path(validation_root, "VALIDATION_COMPARISON.csv"))

  if (!isTRUE(cmp$pass)) stop("Point-only wrapper validation failed: ", cmp$details)

  writeLines(c(
    "LHC-MR POINT-ONLY WRAPPER VALIDATION PASSED",
    "==========================================",
    paste0("Validation starts: ", VALIDATION_STARTS),
    paste0("Tolerance: ", VALIDATION_TOL),
    paste0("Maximum absolute difference: ", format(cmp$max_abs_diff, digits = 10)),
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    "",
    "The validation used only a small subset of starts because equivalence of",
    "the optimisation wrapper does not depend on the number of starts.",
    "The formal benchmark uses 50 starts (SP_PAIR=50) and no jackknife."
  ), marker)
  cat("\nVALIDATION PASSED. Formal batch may now run.\n")
}
