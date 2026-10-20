# ============================================================
# FINAL one-click runner for the entire primary simulation batch.
# Expensive: 12 primary Setup/N runs + 2 mirrored-null focusing calibrations.
# Each individual run uses per-replication checkpoints and PSOCK parallelism.
# ============================================================

source(file.path("R_code_final", "99_run_all_main_setups.R"))
source(file.path("R_code_final", "99_run_focusing_mirrored_null.R"))

# Paper-ready point-estimation/inference summaries.
source(file.path("R_code_final", "04_make_main_paper_summaries.R"))

# H-JADE vs Li--Ye directional-test summaries and power figures.
source(file.path("R_code_final", "04_make_main_focusing_summaries.R"))
source(file.path("R_code_final", "05_plot_focusing_power.R"))
