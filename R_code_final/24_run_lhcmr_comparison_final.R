# ============================================================
# Final C1/C3 focused H-JADE vs LHC-MR benchmark
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
  library(lhcMR)
})

source(file.path("R_code_final", "20_lhcmr_final_config.R"))
source(file.path(CODE_ROOT, "01_h_jade_final.R"))
source(file.path(CODE_ROOT, "21_lhcmr_point_only_wrapper.R"))
source(file.path(CODE_ROOT, "22_lhcmr_comparison_functions.R"))

assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
validation_marker <- file.path(OUT_ROOT, "_point_wrapper_validation", "VALIDATION_PASS.txt")
validation_current <- FALSE
if (file.exists(validation_marker)) {
  marker_lines <- tryCatch(readLines(validation_marker, warn = FALSE), error = function(e) character())
  validation_current <- any(grepl(
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    marker_lines, fixed = TRUE
  ))
}
if (REQUIRE_VALIDATION_MARKER && !validation_current) {
  stop(
    "Point-only wrapper validation has not been passed for the current code schema. Run first:\n  ",
    file.path(CODE_ROOT, "23_validate_lhcmr_point_wrapper.R")
  )
}

base_rho <- fread(RHO_PATH)
full_bim <- fread(FULL_BIM_PATH)
M_FULL <- nrow(full_bim)

scenario_spec <- data.table(
  scenario = c("C1_common", "C3_shared_U"),
  direct_slab = c("Gaussian", "Gaussian"),
  shared_U = c(FALSE, TRUE),
  HJADE_model_status = c("Compatible", "Violated: shared heritable source U"),
  LHCMR_model_status = c("Compatible", "Compatible full model"),
  scientific_role = c("Common intersection", "LHC-MR-favourable sensitivity")
)
fwrite(scenario_spec, file.path(OUT_ROOT, "SCENARIO_SPECIFICATION.csv"))

run_one_lhcmr_task <- function(task_row) {
  scenario <- as.character(task_row$scenario)
  rep_id <- as.integer(task_row$rep)
  run_dir <- file.path(OUT_ROOT, scenario, sprintf("rep_%03d", rep_id))
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)

  schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
  schema_current <- FALSE
  if (file.exists(schema_marker)) {
    old_schema <- tryCatch(readLines(schema_marker, warn = FALSE), error = function(e) character())
    schema_current <- length(old_schema) >= 1L && identical(old_schema[1], CODE_SCHEMA_VERSION)
  }
  if (!schema_current) {
    # Invalidate every cached dataset/SP/point result from an older code schema.
    unlink(run_dir, recursive = TRUE, force = TRUE)
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)
    schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
    writeLines(CODE_SCHEMA_VERSION, schema_marker)
  }

  est_checkpoint <- file.path(run_dir, "rep_estimates.csv")
  diag_checkpoint <- file.path(run_dir, "rep_diagnostics.csv")
  if (file.exists(est_checkpoint) && file.exists(diag_checkpoint)) {
    old_est <- tryCatch(fread(est_checkpoint), error = function(e) NULL)
    old_diag <- tryCatch(fread(diag_checkpoint), error = function(e) NULL)
    current <- !is.null(old_est) && !is.null(old_diag) &&
      "code_schema_version" %in% names(old_est) &&
      "code_schema_version" %in% names(old_diag) &&
      all(as.character(old_est$code_schema_version) == as.character(CODE_SCHEMA_VERSION)) &&
      all(as.character(old_diag$code_schema_version) == as.character(CODE_SCHEMA_VERSION))
    if (current) return(invisible(TRUE))
    unlink(c(est_checkpoint, diag_checkpoint))
  }

  source(H_JADE_PATH, local = .GlobalEnv)
  source(file.path(CODE_ROOT, "21_lhcmr_point_only_wrapper.R"), local = .GlobalEnv)
  source(file.path(CODE_ROOT, "22_lhcmr_comparison_functions.R"), local = .GlobalEnv)

  dat_path <- file.path(run_dir, "dataset.rds")
  if (file.exists(dat_path)) {
    dat <- readRDS(dat_path)
  } else {
    dat <- generate_lhcmr_dataset(rep_id, scenario, base_rho, M_FULL)
    saveRDS(dat, dat_path, compress = FALSE)
  }

  # H-JADE full point estimate on all N_INPUT observations.
  t0 <- proc.time()[[3]]
  hj_full_error <- ""
  hj_full <- tryCatch(
    run_hjade_point_final(dat, seq_len(N_INPUT)),
    error = function(e) {
      hj_full_error <<- conditionMessage(e)
      NULL
    }
  )
  t_hj_full <- proc.time()[[3]] - t0

  # Prepare the official LHC input and exactly pair starting points.
  prep_error <- ""
  prep <- tryCatch(
    prepare_lhc_sp_list(dat, run_dir, M_FULL, scenario, rep_id),
    error = function(e) {
      prep_error <<- conditionMessage(e)
      NULL
    }
  )

  idx_lhc <- dat$idx_lhc_expected
  hj_match <- NULL
  hj_match_error <- ""
  t_hj_match <- NA_real_
  lhc_point <- NULL
  lhc_error <- ""
  t_pair <- NA_real_
  t_merge <- if (!is.null(prep)) prep$merge_sec else NA_real_
  t_sp <- if (!is.null(prep)) prep$sp_sec else NA_real_

  if (!is.null(prep)) {
    idx_lhc <- extract_lhc_indices(prep$SP_list, dat)

    t0 <- proc.time()[[3]]
    hj_match <- tryCatch(
      run_hjade_point_final(dat, idx_lhc),
      error = function(e) {
        hj_match_error <<- conditionMessage(e)
        NULL
      }
    )
    t_hj_match <- proc.time()[[3]] - t0

    point_path <- file.path(run_dir, "FullRes_point_only_Trait1-Trait2.csv")
    point_rds <- file.path(run_dir, "point_only_pair_start_result.rds")
    if (file.exists(point_rds)) {
      lhc_point <- tryCatch(readRDS(point_rds), error = function(e) NULL)
      if (!is.null(lhc_point)) t_pair <- as.numeric(lhc_point$total_pair_point_sec)
    }
    if (is.null(lhc_point)) {
      lhc_point <- tryCatch(
        lhcmr_point_only_twostep(
          prep$SP_list, c("Trait1", "Trait2"), M = M_FULL,
          write_fullres = TRUE, fullres_path = point_path
        ),
        error = function(e) {
          lhc_error <<- conditionMessage(e)
          NULL
        }
      )
      if (!is.null(lhc_point)) {
        t_pair <- lhc_point$total_pair_point_sec
        saveRDS(lhc_point, point_rds, compress = FALSE)
      }
    }
  }

  # Helper for H-JADE rows.
  hj_row <- function(method, fit, runtime, n_used, beta_name, truth) {
    val <- if (is.null(fit)) NA_real_ else as.numeric(fit[[beta_name]])
    data.table(
      scenario = scenario, rep = rep_id, method = method,
      n_used = n_used, beta_name = beta_name,
      direction = ifelse(beta_name == "beta21", "Trait1 -> Trait2", "Trait2 -> Trait1"),
      truth = truth, estimate = val, error = val - truth,
      abs_error = abs(val - truth), runtime_point_sec = runtime
    )
  }

  estimates <- rbindlist(list(
    hj_row("H-JADE full", hj_full, t_hj_full, N_INPUT, "beta21", BETA21_TRUE),
    hj_row("H-JADE full", hj_full, t_hj_full, N_INPUT, "beta12", BETA12_TRUE),
    hj_row("H-JADE LHC-matched", hj_match, t_hj_match, length(idx_lhc), "beta21", BETA21_TRUE),
    hj_row("H-JADE LHC-matched", hj_match, t_hj_match, length(idx_lhc), "beta12", BETA12_TRUE)
  ), fill = TRUE)

  package_best <- if (!is.null(lhc_point)) lhc_point$package_best else NULL
  best_conv <- if (!is.null(lhc_point)) lhc_point$best_converged else NULL

  if (is.null(package_best)) {
    lhc_beta21 <- lhc_beta12 <- NA_real_
    package_conv <- NA_integer_
    package_mll <- NA_real_
  } else {
    lhc_beta21 <- as.numeric(package_best$axy)
    lhc_beta12 <- as.numeric(package_best$ayx)
    package_conv <- as.integer(package_best$conv)
    package_mll <- as.numeric(package_best$mLL)
  }

  primary_ok <- !is.null(package_best) && is.finite(package_mll) &&
    (!MISSING_CONVERGENCE_IS_FAILURE || (!is.na(package_conv) && package_conv == 0L))

  estimates <- rbindlist(list(
    estimates,
    data.table(
      scenario = scenario, rep = rep_id, method = "LHC-MR",
      n_used = length(idx_lhc), beta_name = c("beta21", "beta12"),
      direction = c("Trait1 -> Trait2", "Trait2 -> Trait1"),
      truth = c(BETA21_TRUE, BETA12_TRUE),
      estimate = c(lhc_beta21, lhc_beta12),
      error = c(lhc_beta21 - BETA21_TRUE, lhc_beta12 - BETA12_TRUE),
      abs_error = abs(c(lhc_beta21 - BETA21_TRUE, lhc_beta12 - BETA12_TRUE)),
      runtime_point_sec = t_pair,
      primary_fit_converged = primary_ok
    )
  ), fill = TRUE)

  # Total LHC point-estimation time. If a checkpoint caused merge/SP timing to
  # be NA on a resumed run, total timing is left NA rather than inventing time.
  total_lhc <- if (all(is.finite(c(t_merge, t_sp, t_pair)))) t_merge + t_sp + t_pair else NA_real_
  estimates[method == "LHC-MR", runtime_end_to_end_sec := total_lhc]

  estimates[, code_schema_version := CODE_SCHEMA_VERSION]
  fwrite(estimates, est_checkpoint)

  diagnostics <- data.table(
    scenario = scenario, rep = rep_id,
    N_input = N_INPUT, LHC_filtered_n = length(idx_lhc),
    SP_single = SP_SINGLE, SP_pair = SP_PAIR,
    LHC_merge_input_n = N_INPUT, SNP_filter_inside_calculateSP = SNP_FILTER,
    runtime_HJADE_full_sec = t_hj_full,
    runtime_HJADE_matched_sec = t_hj_match,
    runtime_merge_sec = t_merge,
    runtime_calculate_SP_sec = t_sp,
    runtime_LHC_pair_start_sec = t_pair,
    runtime_LHC_end_to_end_point_sec = total_lhc,
    HJADE_full_error = hj_full_error,
    HJADE_matched_error = hj_match_error,
    LHC_preparation_error = prep_error,
    LHC_pair_error = lhc_error,
    LHC_n_starts = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_starts,
    LHC_n_finite = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_finite,
    LHC_n_converged = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_converged,
    LHC_package_best_mLL = package_mll,
    LHC_package_best_conv = package_conv,
    LHC_package_best_is_converged = primary_ok,
    LHC_start_axy_ivw = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_real_ else as.numeric(prep$SP_list$synthetic_start_diagnostics$axy_ivw),
    LHC_start_axy_n = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_integer_ else as.integer(prep$SP_list$synthetic_start_diagnostics$axy_n),
    LHC_start_ayx_ivw = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_real_ else as.numeric(prep$SP_list$synthetic_start_diagnostics$ayx_ivw),
    LHC_start_ayx_n = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_integer_ else as.integer(prep$SP_list$synthetic_start_diagnostics$ayx_n),
    LHC_start_iXY = 0,
    LHC_best_converged_mLL = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$mLL),
    LHC_best_converged_beta21 = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$axy),
    LHC_best_converged_beta12 = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$ayx),
    HJADE_full_stability_product = if (is.null(hj_full)) NA_real_ else hj_full$stability_product,
    HJADE_match_stability_product = if (is.null(hj_match)) NA_real_ else hj_match$stability_product
  )
  diagnostics[, code_schema_version := CODE_SCHEMA_VERSION]
  fwrite(diagnostics, diag_checkpoint)

  invisible(TRUE)
}

task_grid <- CJ(scenario = SCENARIOS, rep = seq_len(Q), sorted = FALSE)
task_grid[, scenario_order := match(scenario, SCENARIOS)]
setorder(task_grid, scenario_order, rep)
task_grid[, scenario_order := NULL]
fwrite(task_grid, file.path(OUT_ROOT, "TASK_GRID.csv"))

cat("\nFinal LHC-MR comparison batch\n")
cat("Scenarios: ", paste(SCENARIOS, collapse = ", "), "\n", sep = "")
cat("Q per scenario: ", Q, "\n", sep = "")
cat("LHC pair starts: ", SP_PAIR, "\n", sep = "")
cat("Configured outer PSOCK worker cap: ", ifelse(RUN_PARALLEL, MC_WORKERS, 1L), "\n", sep = "")

cat("Lightweight wrapper validation passed; launching formal tasks directly.\n")

if (RUN_PARALLEL && MC_WORKERS > 1L) {
  logical_cores <- parallel::detectCores(logical = TRUE)
  physical_cores <- parallel::detectCores(logical = FALSE)
  physical_cap <- if (is.finite(physical_cores)) max(1L, physical_cores - 2L) else MC_WORKERS
  logical_cap <- if (is.finite(logical_cores)) max(1L, logical_cores - 1L) else MC_WORKERS
  workers <- max(1L, min(as.integer(MC_WORKERS), physical_cap, logical_cap, nrow(task_grid)))
  cl <- makeCluster(workers, outfile = "")
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)

  clusterEvalQ(cl, {
    suppressPackageStartupMessages({library(data.table); library(lhcMR)})
    Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    NULL
  })

  export_names <- c(
    "CODE_ROOT", "REFERENCE_ROOT", "OUT_ROOT", "H_JADE_PATH", "MASTER_SEED", "CODE_SCHEMA_VERSION",
    "Q", "N_INPUT", "N_X", "N_Y", "PI_X", "PI_Y", "H2_X", "H2_Y",
    "BETA21_TRUE", "BETA12_TRUE", "PI_U", "TX_TRUE", "TY_TRUE", "SCENARIOS",
    "SP_SINGLE", "SP_PAIR", "SNP_FILTER", "N_BINS", "MISSING_CONVERGENCE_IS_FAILURE",
    "HJADE_MAX_ITER", "HJADE_WHITENING_REL_TOL", "HJADE_DIAG_REL_TOL", "HJADE_STABILITY_TOL",
    "M_FULL", "base_rho",
    "package_bin_local_ld", "generate_compound_source",
    "generate_U_source", "make_rep_reference", "generate_lhcmr_dataset",
    "compute_synthetic_ivw_start", "recenter_lhcmr_pair_starts",
    "make_lhc_sumstats", "write_lhc_reference_files", "run_hjade_point_final",
    "prepare_lhc_sp_list", "extract_lhc_indices", "lhcmr_point_only_twostep",
    "run_one_lhcmr_task"
  )
  clusterExport(cl, export_names, envir = environment())
  task_list <- split(task_grid, seq_len(nrow(task_grid)))
  invisible(parLapplyLB(cl, task_list, run_one_lhcmr_task))
  stopCluster(cl)
} else {
  for (ii in seq_len(nrow(task_grid))) {
    cat("Running ", task_grid$scenario[ii], " rep ", task_grid$rep[ii], "\n", sep = "")
    run_one_lhcmr_task(task_grid[ii])
  }
}

cat("\nBatch run complete. Run 25_summarise_lhcmr_comparison.R next.\n")
