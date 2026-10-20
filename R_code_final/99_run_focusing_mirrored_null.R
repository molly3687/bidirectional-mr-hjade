# Run the two mirrored-null calibration designs used in the focusing comparison.
source(file.path("R_code_final", "00_main_simulation_config.R"))
source(file.path("R_code_final", "01_h_jade_final.R"))
source(file.path("R_code_final", "02_main_simulation_functions.R"))
source(file.path("R_code_final", "02_li_ye_focusing_wrapper.R"))

for (N in N_VALUES) {
  run_main_simulation(
    setup_id = 1L,
    N = N,
    design_label = "mirrored_null",
    beta12_override = 0.50,
    beta21_override = 0.00,
    store_all_boot_draws = FALSE,
    run_parallel = RUN_PARALLEL
  )
  gc()
}
