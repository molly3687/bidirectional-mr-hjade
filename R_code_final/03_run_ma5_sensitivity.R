# ============================================================
# Run one final MA(5) sensitivity setting
#
# This file expects three objects to be set before sourcing:
#   THETA1_RUN, THETA2_RUN, N_RUN
# ============================================================

source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))
source(file.path("R_code_final", "01_h_jade_final.R"))
source(file.path("R_code_final", "02_ma5_sensitivity_functions.R"))

if (!exists("THETA1_RUN") || !exists("THETA2_RUN") || !exists("N_RUN")) {
  stop("Set THETA1_RUN, THETA2_RUN and N_RUN before sourcing this runner.")
}

theta1 <- as.numeric(THETA1_RUN)
theta2 <- as.numeric(THETA2_RUN)
N <- as.integer(N_RUN)

if (!(N %in% N_VALUES)) stop("N_RUN must be one of: ", paste(N_VALUES, collapse = ", "))

valid_pair <- any(
  abs(MA5_SETTINGS$theta1 - theta1) < 1e-12 &
    abs(MA5_SETTINGS$theta2 - theta2) < 1e-12
)
if (!valid_pair) stop("Requested theta pair is not in MA5_SETTINGS.")

theta_tag <- function(x) gsub("\\.", "p", format(x, trim = TRUE, scientific = FALSE))
out_dir <- file.path(
  OUTPUT_ROOT,
  sprintf(
    "N%d_theta1_%s_theta2_%s_Q%d_B%d",
    N, theta_tag(theta1), theta_tag(theta2), Q_MC, B_BOOT
  )
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_dir <- file.path(out_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- list(
  N = N,
  N_values = N_VALUES,
  Q = Q_MC,
  B_boot = B_BOOT,
  beta12 = BETA12,
  beta21 = BETA21,
  n1 = GWAS_N1,
  n2 = GWAS_N2,
  pi_large = PI_LARGE,
  sd_small_1 = SD_SMALL_1,
  sd_large_1 = SD_LARGE_1,
  sd_small_2 = SD_SMALL_2,
  sd_large_2 = SD_LARGE_2,
  ld_scenario = LD_SCENARIO,
  rho_ld = 0.8,
  block_size = LD_BLOCK_SIZE,
  ld_seed = LD_SEED,
  use_banded_ld = USE_BANDED_LD,
  m_lag = LD_BAND_LAG,
  max_iter_hjade = HJADE_MAX_ITER,
  whitening_rel_tol = HJADE_WHITENING_REL_TOL,
  diag_rel_tol = HJADE_DIAG_REL_TOL,
  stability_tol = HJADE_STABILITY_TOL,
  boot_block_length_multiplier = BOOT_BLOCK_LENGTH_MULTIPLIER,
  boot_block_length = max(
    1L,
    round(BOOT_BLOCK_LENGTH_MULTIPLIER * N^(1 / 3))
  ),
  min_boot_success_rate = MIN_BOOT_SUCCESS_RATE,
  theta1 = theta1,
  theta2 = theta2,
  checkpoint_schema_version = CHECKPOINT_SCHEMA_VERSION
)

stopifnot(abs(cfg$beta12 * cfg$beta21) < 1)

FIXED_LD <- initialize_fixed_ld_environment(N, cfg)

# Fixed LD and deterministic dependence diagnostics.
fwrite(
  data.table(
    block = seq_len(FIXED_LD$n_blocks),
    rho_block = FIXED_LD$rho_blocks,
    block_size_actual = vapply(FIXED_LD$R_blocks, nrow, integer(1))
  ),
  file.path(out_dir, "fixed_ld_block_summary.csv")
)

fwrite(
  data.table(
    N = N,
    theta1 = theta1,
    theta2 = theta2,
    mean_ld_score = mean(FIXED_LD$ld_score),
    cv_ld_score = sd(FIXED_LD$ld_score) / mean(FIXED_LD$ld_score),
    min_ld_score = min(FIXED_LD$ld_score),
    max_ld_score = max(FIXED_LD$ld_score)
  ),
  file.path(out_dir, "fixed_ld_diagnostics.csv")
)

dep <- make_dependence_diagnostics(N, cfg, FIXED_LD, theta1, theta2)
fwrite(dep$by_snp, file.path(out_dir, "ma5_dependence_diagnostics_by_snp.csv"))
fwrite(dep$summary, file.path(out_dir, "ma5_dependence_diagnostics_summary.csv"))

run_one_checkpointed <- function(rep_id) {
  cp <- file.path(checkpoint_dir, sprintf("rep_%04d.rds", rep_id))

  if (file.exists(cp)) {
    old <- tryCatch(readRDS(cp), error = function(e) NULL)
    is_current <- !is.null(old) &&
      !is.null(old$checkpoint_schema_version) &&
      identical(as.character(old$checkpoint_schema_version),
                as.character(cfg$checkpoint_schema_version))
    if (is_current) return(old)
    unlink(cp)
  }

  ans <- tryCatch(
    simulate_one_ma5_rep(
      rep_id = rep_id,
      cfg = cfg,
      FIXED_LD = FIXED_LD,
      theta1 = theta1,
      theta2 = theta2,
      return_boot_estimates = STORE_BOOT_DRAWS
    ),
    error = function(e) {
      list(
        result = data.table(
          rep = rep_id,
          theta1 = theta1,
          theta2 = theta2,
          N = N,
          beta_name = c("beta12", "beta21"),
          direction = c("Trait2 -> Trait1", "Trait1 -> Trait2"),
          truth = c(cfg$beta12, cfg$beta21),
          estimate = NA_real_,
          se = NA_real_,
          ci_lower = NA_real_,
          ci_upper = NA_real_,
          fit_success = FALSE,
          inference_success = FALSE,
          failure_reason = paste0("replication-level error: ", conditionMessage(e)),
          boot_success = 0L,
          boot_failure = cfg$B_boot,
          boot_success_rate = 0,
          point_runtime_sec = NA_real_,
          bootstrap_runtime_sec = NA_real_,
          total_runtime_sec = NA_real_,
          error = NA_real_,
          abs_error = NA_real_,
          covered = NA_integer_,
          ci_length = NA_real_,
          sign_reversal = NA_integer_
        ),
        diagnostics = data.table(
          rep = rep_id,
          theta1 = theta1,
          theta2 = theta2,
          N = N,
          mean_alpha1 = NA_real_,
          mean_alpha2 = NA_real_,
          var_alpha1 = NA_real_,
          var_alpha2 = NA_real_,
          cor_alpha12 = NA_real_,
          excess_kurt_alpha1 = NA_real_,
          excess_kurt_alpha2 = NA_real_,
          empirical_alpha1_lag1 = NA_real_,
          empirical_alpha1_lag5 = NA_real_,
          empirical_alpha2_lag1 = NA_real_,
          empirical_alpha2_lag5 = NA_real_,
          var_ldnorm_source1 = NA_real_,
          var_ldnorm_source2 = NA_real_,
          cor_ldnorm_sources = NA_real_,
          excess_kurt_ldnorm_source1 = NA_real_,
          excess_kurt_ldnorm_source2 = NA_real_,
          mean_se_trait1 = NA_real_,
          mean_se_trait2 = NA_real_,
          hjade_point_success = FALSE,
          hjade_boot_success_rate = 0,
          hjade_point_runtime_sec = NA_real_,
          hjade_bootstrap_runtime_sec = NA_real_,
          whitening_eig_min = NA_real_,
          whitening_eig_max = NA_real_,
          whitening_condition = NA_real_,
          jd_iterations = NA_integer_,
          max_imaginary_mixing = NA_real_,
          stability_product = NA_real_,
          recovery_permutation = NA_character_,
          replication_error = conditionMessage(e)
        ),
        bootstrap_failures = data.table(
          rep = rep_id, theta1 = theta1, theta2 = theta2, sample_N = N,
          reason = paste0("replication-level error: ", conditionMessage(e)),
          count = cfg$B_boot
        )
      )
    }
  )

  ans$checkpoint_schema_version <- cfg$checkpoint_schema_version

  tmp_cp <- paste0(cp, ".tmp_", Sys.getpid())
  saveRDS(ans, tmp_cp, compress = TRUE)
  if (!file.rename(tmp_cp, cp)) {
    unlink(tmp_cp)
    stop("Could not atomically write checkpoint: ", cp)
  }

  ans
}

log_file <- file.path(out_dir, "progress.log")
cat(
  sprintf(
    "MA(5) theta=(%.2f, %.2f), N=%d, Q=%d, B=%d started at %s\n",
    theta1, theta2, N, cfg$Q, cfg$B_boot, Sys.time()
  ),
  file = log_file,
  append = FALSE
)

t_start <- Sys.time()

# Sequential preflight at the full paper specification. The result becomes
# replication 1's normal checkpoint and is reused by the parallel run.
if (VERBOSE) cat("Running sequential MA(5) preflight replication 1 ...\n")
preflight <- run_one_checkpointed(1L)
preflight_bad <- any(
  grepl("replication-level error:", preflight$result$failure_reason, fixed = TRUE),
  na.rm = TRUE
)
if (preflight_bad) {
  msg <- unique(na.omit(preflight$result$failure_reason))
  stop(
    "MA(5) preflight failed: ", paste(msg, collapse = " | "),
    "\nFix this deterministic pipeline error before launching PSOCK workers."
  )
}
if (VERBOSE) cat("MA(5) preflight replication 1 passed; launching/resuming full batch.\n")

if (RUN_PARALLEL) {
  logical_cores <- parallel::detectCores(logical = TRUE)
  physical_cores <- parallel::detectCores(logical = FALSE)
  physical_cap <- if (is.finite(physical_cores)) max(1L, physical_cores - 2L) else MAX_WORKERS
  workers <- max(
    1L,
    min(as.integer(MAX_WORKERS), as.integer(physical_cap),
        as.integer(logical_cores - 1L), cfg$Q)
  )

  if (VERBOSE) {
    cat(sprintf(
      "Running %d MC replications on %d PSOCK workers.\n",
      cfg$Q, workers
    ))
  }

  cl <- parallel::makeCluster(workers)

  results <- tryCatch(
    {
      parallel::clusterEvalQ(cl, {
        suppressPackageStartupMessages({
          library(data.table)
          library(Matrix)
        })
        Sys.setenv(
          OMP_NUM_THREADS = "1",
          OPENBLAS_NUM_THREADS = "1",
          MKL_NUM_THREADS = "1",
          VECLIB_MAXIMUM_THREADS = "1",
          NUMEXPR_NUM_THREADS = "1"
        )
        NULL
      })

      export_names <- c(
        "cfg", "FIXED_LD", "theta1", "theta2", "N",
        "checkpoint_dir", "STORE_BOOT_DRAWS",
        "rmixture_norm_nested", "runif_nested", "rnorm_nested",
        "ma5_coefficients", "ma5_lag_correlations",
        "generate_one_ma5_column", "generate_alpha_blockwise_ma5_nested",
        "within_block_lag_cor", "sample_excess_kurtosis",
        "run_HJADE", "make_ld_moving_block_boot_indices", "bootstrap_HJADE",
        "simulate_one_ma5_rep", "run_one_checkpointed",
        "cjade_hetero", "normalize_A"
      )
      parallel::clusterExport(cl, export_names, envir = environment())

      parallel::parLapply(
        cl,
        as.list(seq_len(cfg$Q)),
        run_one_checkpointed
      )
    },
    finally = {
      try(parallel::stopCluster(cl), silent = TRUE)
    }
  )
} else {
  results <- vector("list", cfg$Q)
  for (q in seq_len(cfg$Q)) {
    results[[q]] <- run_one_checkpointed(q)
    if (VERBOSE && (q %% PRINT_EVERY == 0L || q == cfg$Q)) {
      cat(sprintf("Finished rep %d / %d\n", q, cfg$Q))
    }
  }
}

elapsed_min <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))

res_dt <- rbindlist(lapply(results, `[[`, "result"), fill = TRUE)
diag_dt <- rbindlist(lapply(results, `[[`, "diagnostics"), fill = TRUE)
fail_dt <- rbindlist(lapply(results, `[[`, "bootstrap_failures"), fill = TRUE)

if (STORE_BOOT_DRAWS) {
  boot_dt <- rbindlist(lapply(results, function(x) x$bootstrap_estimates), fill = TRUE)
  fwrite(boot_dt, file.path(out_dir, "ma5_bootstrap_estimates_long.csv"))
}

ans <- summarise_ma5_setting(
  results_dt = res_dt,
  diag_dt = diag_dt,
  fail_dt = fail_dt,
  cfg = cfg,
  dep_summary = dep$summary,
  elapsed_min = elapsed_min,
  out_dir = out_dir
)

cat(
  sprintf("Finished at %s; elapsed %.2f min\n", Sys.time(), elapsed_min),
  file = log_file, append = TRUE
)

# Reproducibility snapshot.
writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)

if (VERBOSE) {
  cat("\nMA(5) inference summary:\n")
  print(ans$summary)
  cat("\nOutputs: ", out_dir, "\n", sep = "")
}
