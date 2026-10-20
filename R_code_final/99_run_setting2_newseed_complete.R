# ============================================================
# ONE-CLICK RUNNER: independent new-seed rerun of primary Setting 2 only.
# Runs N=2000 and N=5000, Q=200, H-JADE B=200, all conventional MR/RAPS
# comparators, and the Li--Ye focusing procedures on the same new datasets.
# Then creates paper-ready Setting-2 summaries and, if the original final Batch-1
# outputs are present, whole-paper power-plot data/figures with Setting 2 replaced.
# ============================================================

source(file.path("R_code_final", "00_setting2_newseed_config.R"))
source(file.path(CODE_DIR, "01_h_jade_final.R"))
source(file.path(CODE_DIR, "02_main_simulation_functions_newseed.R"))
source(file.path(CODE_DIR, "02_li_ye_focusing_wrapper.R"))

cat("============================================================\n")
cat("Independent Setting-2 new-seed rerun\n")
cat("MC seed base: ", MC_SEED_BASE, "\n", sep = "")
cat("Output root: ", OUTPUT_ROOT, "\n", sep = "")
cat("Q = ", Q_MC, ", H-JADE B = ", B_BOOT, "\n", sep = "")
cat("Li--Ye focusing: ", if (RUN_LIYE_FOCUSING) "ON" else "OFF", "\n", sep = "")
cat("============================================================\n\n")

for (N in N_VALUES) {
  run_main_simulation(
    setup_id = 2L,
    N = N,
    design_label = "primary",
    store_all_boot_draws = FALSE,
    run_parallel = RUN_PARALLEL
  )
  gc()
}

source(file.path(CODE_DIR, "04_make_setting2_newseed_outputs.R"))
source(file.path(CODE_DIR, "05_plot_focusing_power_with_new_setting2.R"))

cat("\nDONE. Inspect first:\n")
cat(file.path(OUTPUT_ROOT, "_combined_setting2_newseed", "SETTING2_NEWSEED_HJADE_CP_SESD_Z_DIAGNOSTICS.csv"), "\n")
cat(file.path(OUTPUT_ROOT, "_combined_setting2_newseed", "SETTING2_OLD_VS_NEW_ALL_METHODS.csv"), "\n")
cat(file.path(OUTPUT_ROOT, "_combined_setting2_newseed", "SETTING2_OLD_VS_NEW_DIRECTIONAL_TESTS.csv"), "\n")
