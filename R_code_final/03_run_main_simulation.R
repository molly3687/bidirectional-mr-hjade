# ============================================================
# Entry point. Wrapper scripts define SETUP_ID and N_SNP, and may optionally
# define DESIGN_LABEL / BETA12_OVERRIDE / BETA21_OVERRIDE.
# ============================================================

if (!exists("SETUP_ID") || !exists("N_SNP")) {
  stop("Define SETUP_ID and N_SNP before sourcing 03_run_main_simulation.R")
}

source(file.path("R_code_final", "00_main_simulation_config.R"))
source(file.path("R_code_final", "01_h_jade_final.R"))
source(file.path("R_code_final", "02_main_simulation_functions.R"))
source(file.path("R_code_final", "02_li_ye_focusing_wrapper.R"))

if (!exists("DESIGN_LABEL")) DESIGN_LABEL <- "primary"
if (!exists("BETA12_OVERRIDE")) BETA12_OVERRIDE <- NULL
if (!exists("BETA21_OVERRIDE")) BETA21_OVERRIDE <- NULL

run_main_simulation(
  setup_id = SETUP_ID,
  N = N_SNP,
  design_label = DESIGN_LABEL,
  beta12_override = BETA12_OVERRIDE,
  beta21_override = BETA21_OVERRIDE,
  store_all_boot_draws = FALSE,
  run_parallel = RUN_PARALLEL
)
