# ============================================================
# Final MA(5) local-dependence sensitivity configuration
# Bi-directional MR manuscript
# ============================================================

CODE_DIR <- file.path(getwd(), "R_code_final")

# This is a separate simulation batch from the primary Setup 1--6 runs
# and the focused LHC-MR comparison.
OUTPUT_ROOT <- file.path(getwd(), "outputs", "simulations", "ma5")

# Paper design
Q_MC <- 200L
B_BOOT <- 200L
N_VALUES <- c(2000L, 5000L)

# Windows laptop: parallelise across independent Monte Carlo replications.
# Six PSOCK workers is a conservative default for an 8-physical-core machine.
RUN_PARALLEL <- TRUE
MAX_WORKERS <- 6L
VERBOSE <- TRUE
PRINT_EVERY <- 10L

# Checkpoint schema. Any older checkpoint is automatically discarded.
CHECKPOINT_SCHEMA_VERSION <- "ma5-v3-datatable-fix-20260908"

# Baseline = final revised Setup 6
GWAS_N1 <- 30000L
GWAS_N2 <- 30000L
BETA12 <- -0.40
BETA21 <- 0.50

PI_LARGE <- 0.05
SD_SMALL_1 <- 0.003
SD_LARGE_1 <- 0.030
SD_SMALL_2 <- 0.003
SD_LARGE_2 <- 0.025

# Hotspot LD, fixed 250-SNP blocks across N.
LD_SCENARIO <- "hotspot"
LD_BLOCK_SIZE <- 250L
LD_SEED <- 20260523L
USE_BANDED_LD <- FALSE
LD_BAND_LAG <- 50L

# Four sensitivity configurations used in the manuscript.
MA5_SETTINGS <- data.frame(
  theta1 = c(0.00, 0.20, 0.50, 0.80),
  theta2 = c(0.00, 0.50, 0.50, 0.50),
  stringsAsFactors = FALSE
)

# H-JADE numerical settings: identical to the revised primary simulation.
HJADE_MAX_ITER <- 500L
HJADE_WHITENING_REL_TOL <- 1e-10
HJADE_DIAG_REL_TOL <- 1e-10
HJADE_STABILITY_TOL <- 1e-8

# LD-block-stratified moving-block bootstrap.
# l_N = round(2 N^(1/3)); this exceeds the MA(5) dependence horizon and
# satisfies the rate conditions used in the manuscript.
BOOT_BLOCK_LENGTH_MULTIPLIER <- 2
MIN_BOOT_SUCCESS_RATE <- 0.90

# Save all 200 bootstrap draws for every MC replication only if needed.
# FALSE keeps the final batch much smaller; SE/CI/failure diagnostics are
# always saved.
STORE_BOOT_DRAWS <- FALSE

# IMPORTANT FINAL-DESIGN DECISIONS
# 1) No target-h2 or any N-dependent rescaling of alpha.
# 2) GWAS associations are on the standardized-genotype scale:
#       SE_jk = 1 / sqrt(n_eff_jk * information_j).
#    EAF/2p(1-p) does not enter the DGP.
# 3) N=2000 is a true prefix of N=5000 under the same LD law, primitive
#    innovations, heteroscedasticity draws and GWAS-noise streams.
# 4) For a fixed rep/N, all theta settings use the same innovations and
#    GWAS noise. Only the MA(5) filter changes. Thus the sensitivity
#    configurations are paired at the Monte Carlo level.
# 5) theta=(0,0) reproduces the revised Setup-6 H-JADE DGP exactly.
