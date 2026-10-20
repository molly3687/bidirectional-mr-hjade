# ============================================================
# FINALIZE ONLY: no Monte Carlo simulation is run by this script.
# Use after all primary + mirrored-null runs have completed, or after
# a post-processing/plotting error. It rebuilds paper summaries/figures
# exclusively from already-written setting outputs.
# ============================================================

cat("Finalizing existing main-simulation outputs only; no simulation will be rerun.\n")
source(file.path("R_code_final", "04_make_main_paper_summaries.R"))
source(file.path("R_code_final", "04_make_main_focusing_summaries.R"))
source(file.path("R_code_final", "05_plot_focusing_power.R"))
cat("Main-simulation post-processing completed.\n")
