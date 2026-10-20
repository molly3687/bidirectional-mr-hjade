# ============================================================
# Main simulation configuration for the bi-directional MR paper
# Round 2: Setups 1--6 + H-JADE + directional MR/RAPS + Li--Ye focusing
# ============================================================

# Put all files from the supplied archive in this directory on Windows.
CODE_DIR <- file.path(getwd(), "R_code_final")

# Each setup/N combination is written to its own subdirectory here.
OUTPUT_ROOT <- file.path(getwd(), "outputs", "simulations", "setting2_newseed")

# Existing final Batch-1 output, used only by the post-processing script to
# build paper-ready files in which the old Setting 2 rows are replaced.
# Nothing under this directory is modified.
ORIGINAL_OUTPUT_ROOT <- file.path(getwd(), "outputs", "simulations", "main")

# Monte Carlo and H-JADE bootstrap repetitions used in the paper.
Q_MC <- 200L
B_BOOT <- 200L

# Independent Monte Carlo seed stream for this rerun. The original Batch 1 used
# a hard-coded base of 100000000. This rerun uses a disjoint stream. The same
# replication seed is used for N=2000 and N=5000, preserving the original nested
# prefix design across N while making the whole Monte Carlo batch independent of
# the previous run.
MC_SEED_BASE <- 910000000L

# Parallelisation is over Monte Carlo replications.
# On the target 8-physical-core/16-thread Windows laptop, cap PSOCK workers at 6
# and leave two physical cores free to reduce oversubscription/thermal throttling.
RUN_PARALLEL <- TRUE
MAX_CORES <- 6L
VERBOSE <- TRUE
PRINT_EVERY <- 10L

# Checkpoint schema. Any older checkpoint is automatically discarded.
CHECKPOINT_SCHEMA_VERSION <- "setting2-newseed-independent-v1-20260912"

# Main simulation dimensions.
N_VALUES <- c(2000L, 5000L)
GWAS_N1 <- 30000L
GWAS_N2 <- 30000L

# Synthetic LD blocks.
# FINAL-DESIGN DECISION: keep the LD block size fixed across N and across the
# six primary setups. This removes the old setup-by-N block-size changes and
# makes N=2000 a genuine prefix experiment of N=5000 under the same LD law.
LD_BLOCK_SIZE <- 250L
LD_SEED <- 20260523L
USE_BANDED_LD <- FALSE
LD_BAND_LAG <- 50L

# Direction-specific conventional-MR/RAPS instrument selection.
P_THRESHOLD <- 1e-5
CLUMP_R2 <- 0.001

# H-JADE numerical settings.
HJADE_MAX_ITER <- 500L
HJADE_WHITENING_REL_TOL <- 1e-10
HJADE_DIAG_REL_TOL <- 1e-10
HJADE_STABILITY_TOL <- 1e-8

# Moving block bootstrap.
# l_N = round(c * N^(1/3)); c=2 is the value used in the existing simulations.
BOOT_BLOCK_LENGTH_MULTIPLIER <- 2
MIN_BOOT_SUCCESS_RATE <- 0.90

# The direct-effect distribution is deliberately NOT rescaled with N.
# This matches the asymptotic theory: alpha_j are iid from a fixed distribution.
# There is therefore no target-h2 calibration in the revised simulation.

# MR-RAPS uses the current TwoSampleMR robust default specification explicitly.
RAPS_OVER_DISPERSION <- TRUE
RAPS_LOSS_FUNCTION <- "huber"
RAPS_SHRINKAGE <- FALSE

# Li--Ye focusing comparison.
# The authors' released Focused-main.R is included in this folder and is sourced
# unchanged. The primary comparison uses the three procedures previously used
# in the manuscript.
RUN_LIYE_FOCUSING <- TRUE
FOCUS_ROUGH_SCREEN_P <- 0.05
FOCUS_CLUMP_P1 <- 1e-5
FOCUS_CLUMP_R2 <- 0.001
FOCUS_CONFIDENCE_LEVEL <- 0.95
FOCUS_MEDIAN_NBS <- 300L
# MD5 of the exact Focused-main.R supplied with the user's Li--Ye archive.
# The wrapper stops if this file has been modified, so the comparator is not
# inadvertently reimplemented or patched.
FOCUSED_MAIN_EXPECTED_MD5 <- "7218a4f0638a53ea419ada73099e03d5"
FOCUS_METHOD_SPECS <- data.frame(
  method = c("Focused IVW", "Focused IVW", "Focused Median"),
  method_label = c("Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)"),
  tau_f = c(1.2, 1.5, 1.5),
  stringsAsFactors = FALSE
)

# Six designs reported in the manuscript.
MAIN_SETUP_TABLE <- data.frame(
  setup = 1:6,
  ld_scenario = c("homogeneous", "homogeneous", "homogeneous", "hotspot", "hotspot", "hotspot"),
  rho_ld = c(0.70, 0.40, 0.80, 0.80, 0.80, 0.80),
  beta12 = c(0.00, -0.40, -0.40, -0.40, -0.40, -0.40),
  beta21 = c(0.50, 0.50, 0.50, 0.50, 0.50, 0.50),
  pi_large = c(0.09, 0.09, 0.09, 0.09, 0.05, 0.05),
  sd_small_1 = c(0.000, 0.000, 0.000, 0.000, 0.000, 0.003),
  sd_large_1 = c(0.060, 0.060, 0.060, 0.060, 0.030, 0.030),
  sd_small_2 = c(0.000, 0.000, 0.000, 0.000, 0.000, 0.003),
  sd_large_2 = c(0.050, 0.050, 0.050, 0.050, 0.025, 0.025),
  stringsAsFactors = FALSE
)
