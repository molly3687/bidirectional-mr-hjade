# ============================================================
# Final focused H-JADE vs LHC-MR comparison: configuration (V6)
# ============================================================

CODE_ROOT <- file.path(getwd(), "R_code_final")
REFERENCE_ROOT <- file.path(getwd(), "data", "lhcmr_reference")
OUT_ROOT <- file.path(getwd(), "outputs", "simulations", "lhcmr")

H_JADE_PATH <- file.path(CODE_ROOT, "01_h_jade_final.R")
RHO_PATH <- file.path(REFERENCE_ROOT, "LHC_native_RHO.csv")
FULL_BIM_PATH <- file.path(REFERENCE_ROOT, "full_universe_bim.csv")

MASTER_SEED <- 20260908L

# Any change that can affect a fitted result must change this string.
# Per-dataset caches from older versions are automatically invalidated.
CODE_SCHEMA_VERSION <- "lhcmr-v6-50starts-official-thinning-20260909"

Q <- 5L
N_INPUT <- 5000L
N_X <- 50000L
N_Y <- 50000L

# Fixed-N LHC-MR-compatible direct-effect architecture.
PI_X <- 5e-3
PI_Y <- 1e-2
H2_X <- 0.25
H2_Y <- 0.20

# Direction convention used throughout the bi-MR manuscript:
# beta21 = Trait1 -> Trait2; beta12 = Trait2 -> Trait1.
# These truths now match the primary simulation.
BETA21_TRUE <- 0.50
BETA12_TRUE <- -0.40

# C3 shared-heritable-source parameters.
PI_U <- 0.10
TX_TRUE <- 0.16
TY_TRUE <- 0.11

# Focused benchmark only: common model and an LHC-MR-favourable violation
# of H-JADE's cross-trait source-independence assumption.
SCENARIOS <- c("C1_common", "C3_shared_U")

# Official LHC-MR settings. The locked calculate_SP() implementation documents
# SP_single=3--5 and SP_pair=50--100 as the recommended ranges.
SP_SINGLE <- 3L
SP_PAIR <- 50L
SNP_FILTER <- 10L
N_BINS <- 10L
MISSING_CONVERGENCE_IS_FAILURE <- TRUE

# H-JADE numerical settings identical to the primary and MA(5) batches.
HJADE_MAX_ITER <- 500L
HJADE_WHITENING_REL_TOL <- 1e-10
HJADE_DIAG_REL_TOL <- 1e-10
HJADE_STABILITY_TOL <- 1e-8

# Public-package commit used for the comparison and validation.
EXPECTED_REMOTE_SHA <- "aee7f348744dc7be8b4e7cd52d645ee225cd8b95"
STOP_IF_SHA_DIFF <- TRUE

# Windows strategy: each LHC-MR point fit is single-process; independent
# scenario x replication datasets are parallelised with PSOCK.
RUN_PARALLEL <- TRUE
MC_WORKERS <- 6L

# Avoid nested BLAS/OpenMP oversubscription inside PSOCK workers.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

# One-start implementation validation is enough to verify that the point-only
# wrapper reproduces the official full-data optimisation for a fixed start.
# The official validation call necessarily proceeds to nBlock=2 JK afterwards;
# those JK outputs are ignored and their console output is captured to a log.
VALIDATION_SCENARIO <- "C1_common"
VALIDATION_REP <- 1L
VALIDATION_NBLOCK <- 2L
VALIDATION_STARTS <- 1L
VALIDATION_TOL <- 1e-8
REQUIRE_VALIDATION_MARKER <- TRUE

# Timing policy: point estimation only.
# LHC end-to-end point time = merge_sumstats on all N_INPUT rows
#                           + calculate_SP (official SNP_filter=10)
#                           + 50-start pair likelihood fit.
# H-JADE times exclude MBB. No CI/SE/coverage comparison is made in this batch.

invisible(TRUE)
