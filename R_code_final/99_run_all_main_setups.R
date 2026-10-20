# Run all 12 primary setup/N combinations sequentially at the outer level.
# Each individual simulation can still parallelise over Monte Carlo replications.
source(file.path("R_code_final", "00_main_simulation_config.R"))
source(file.path("R_code_final", "01_h_jade_final.R"))
source(file.path("R_code_final", "02_main_simulation_functions.R"))
source(file.path("R_code_final", "02_li_ye_focusing_wrapper.R"))

for (setup_id in 1:6) {
  for (N in N_VALUES) {
    run_main_simulation(
      setup_id = setup_id,
      N = N,
      design_label = "primary",
      store_all_boot_draws = FALSE,
      run_parallel = RUN_PARALLEL
    )
    gc()
  }
}
