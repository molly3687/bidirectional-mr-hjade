# Mirrored-null calibration for Li--Ye/H-JADE directional testing.
# Same Setup-1 source/noise/LD streams; only causal effects are changed.
SETUP_ID <- 1L
N_SNP <- 2000L
DESIGN_LABEL <- "mirrored_null"
BETA12_OVERRIDE <- 0.50
BETA21_OVERRIDE <- 0.00
source(file.path("R_code_final", "03_run_main_simulation.R"))
