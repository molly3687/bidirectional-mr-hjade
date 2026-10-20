source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))

# ============================================================
# FINAL one-click MA(5) sensitivity batch.
# Runs all eight theta/N jobs sequentially at the outer level; each job uses
# PSOCK parallelism over Monte Carlo replications and per-rep checkpoints.
# The final cross-batch validation requires primary Setup 6 to have been run.
# ============================================================

jobs <- expand.grid(
  idx = seq_len(nrow(MA5_SETTINGS)),
  N = N_VALUES,
  KEEP.OUT.ATTRS = FALSE
)

for (jj in seq_len(nrow(jobs))) {
  ii <- jobs$idx[jj]
  THETA1_RUN <- MA5_SETTINGS$theta1[ii]
  THETA2_RUN <- MA5_SETTINGS$theta2[ii]
  N_RUN <- jobs$N[jj]

  cat(
    "\n============================================================\n",
    sprintf(
      "Starting MA(5) theta=(%.2f, %.2f), N=%d\n",
      THETA1_RUN, THETA2_RUN, N_RUN
    ),
    "============================================================\n",
    sep = ""
  )

  source(file.path("R_code_final", "03_run_ma5_sensitivity.R"))
}

source(file.path("R_code_final", "04_combine_ma5_results.R"))
source(file.path("R_code_final", "05_plot_ma5_sensitivity.R"))
source(file.path("R_code_final", "06_compare_theta0_with_main_setup6.R"))
