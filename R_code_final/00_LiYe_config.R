# ============================================================
# Li--Ye focusing real-data comparison: FINAL configuration
# ============================================================
# Put this file and the other Li--Ye runner files in:
#   R_code_final
#
# Required author files already present there:
#   Focused-main.R
#   Focused-example.R   # retained for provenance only; never sourced here
#
# Required local resources:
#   data/raw_data/*.vcf.gz
#   data/ref/        # 1000 Genomes EUR PLINK reference
#   tools/plink.exe   # genetics PLINK, not PuTTY plink
#
# All Li--Ye outputs are written under:
#   outputs/real_data/LiYe_realdata_final
# ============================================================

options(stringsAsFactors = FALSE)

# ---------- fixed paths ----------
LIYE_CODE_DIR <- file.path(getwd(), "R_code_final")
LIYE_RAW_DIR  <- file.path(getwd(), "data", "raw_data")
LIYE_REF_DIR  <- file.path(getwd(), "data", "ref")
LIYE_PLINK_BIN <- Sys.getenv("PLINK_BIN", unset = "")
if (!nzchar(LIYE_PLINK_BIN)) {
  local_plink <- file.path(getwd(), "tools", "plink.exe")
  LIYE_PLINK_BIN <- if (file.exists(local_plink)) local_plink else NULL
}

LIYE_RESULT_ROOT <- file.path(getwd(), "outputs", "real_data", "LiYe_realdata_final")
LIYE_EXACT_ROOT <- file.path(LIYE_RESULT_ROOT, "01_exact_SNP_sensitivity")
LIYE_PROXY_ROOT <- file.path(LIYE_RESULT_ROOT, "02_proxy_primary")
LIYE_SUMMARY_ROOT <- file.path(LIYE_RESULT_ROOT, "00_FINAL_OUTPUTS_10000")

dir.create(LIYE_RESULT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(LIYE_SUMMARY_ROOT, recursive = TRUE, showWarnings = FALSE)

# ---------- authors' released code ----------
LIYE_FOCUSED_MAIN <- file.path(LIYE_CODE_DIR, "Focused-main.R")
LIYE_FOCUSED_EXAMPLE <- file.path(LIYE_CODE_DIR, "Focused-example.R")
LIYE_FOCUSED_MAIN_MD5 <- "7218a4f0638a53ea419ada73099e03d5"
LIYE_CACHE_SCHEMA_VERSION <- "LiYe-realdata-final-2026-09-09-v2"

# Focused-example.R is deliberately not sourced. In the released example,
# p is not recomputed after loading the reverse-direction BMI/T2D data, so
# tau_s can inherit p from the forward-direction example. Every final runner
# below recomputes p and tau_s separately for each direction.

# ---------- six GWAS datasets ----------
LIYE_GWAS_MANIFEST <- data.frame(
  trait = c(
    "BMI", "T2D_FinnGen_strict", "Depression", "IBD",
    "T2D_Xue", "Hypertension"
  ),
  gwas_id = c(
    "ukb-b-2303",
    "finn-b-E4_DM2_STRICT",
    "finn-b-F5_DEPRESSIO",
    "ieu-a-31",
    "ebi-a-GCST006867",
    "finn-b-I9_HYPTENS"
  ),
  filename = c(
    "ukb-b-2303.vcf.gz",
    "finn-b-E4_DM2_STRICT.vcf.gz",
    "finn-b-F5_DEPRESSIO.vcf.gz",
    "ieu-a-31.vcf.gz",
    "ebi-a-GCST006867.vcf.gz",
    "finn-b-I9_HYPTENS.vcf.gz"
  ),
  stringsAsFactors = FALSE
)
LIYE_GWAS_MANIFEST$path <- file.path(LIYE_RAW_DIR, LIYE_GWAS_MANIFEST$filename)

LIYE_ANALYSIS_MANIFEST <- data.frame(
  analysis_order = 1:6,
  pair_id = c(
    "BMI_T2D", "BMI_T2D",
    "Depression_IBD", "Depression_IBD",
    "T2D_Hypertension", "T2D_Hypertension"
  ),
  analysis_id = c(
    "BMI_to_T2D",
    "T2D_to_BMI",
    "Depression_to_IBD",
    "IBD_to_Depression",
    "T2D_to_Hypertension",
    "Hypertension_to_T2D"
  ),
  pair = c(
    "BMI--T2D", "BMI--T2D",
    "Depression--IBD", "Depression--IBD",
    "T2D--hypertension", "T2D--hypertension"
  ),
  direction = c(
    "BMI -> T2D",
    "T2D -> BMI",
    "Depression -> IBD",
    "IBD -> depression",
    "T2D -> hypertension",
    "Hypertension -> T2D"
  ),
  exposure_trait = c(
    "BMI", "T2D", "Depression", "IBD", "T2D", "Hypertension"
  ),
  outcome_trait = c(
    "T2D", "BMI", "IBD", "Depression", "Hypertension", "T2D"
  ),
  exposure_id = c(
    "ukb-b-2303",
    "finn-b-E4_DM2_STRICT",
    "finn-b-F5_DEPRESSIO",
    "ieu-a-31",
    "ebi-a-GCST006867",
    "finn-b-I9_HYPTENS"
  ),
  outcome_id = c(
    "finn-b-E4_DM2_STRICT",
    "ukb-b-2303",
    "ieu-a-31",
    "finn-b-F5_DEPRESSIO",
    "finn-b-I9_HYPTENS",
    "ebi-a-GCST006867"
  ),
  stringsAsFactors = FALSE
)

# ---------- final Li--Ye preprocessing ----------
# This follows the practical real-data workflow used for the current manuscript:
# exposure rough screen p < .05; index-eligible p <= 1e-5; EUR LD clumping;
# direction-specific outcome extraction and harmonisation.
LIYE_ROUGH_SCREEN_P <- 0.05
LIYE_CLUMP_P1 <- 1e-5
LIYE_CLUMP_R2 <- 0.001
LIYE_CLUMP_KB <- 10000L
LIYE_HARMONISE_ACTION <- 2L

# Primary outcome extraction is proxy-enabled using the documented
# TwoSampleMR settings; exact-SNP-only is retained as sensitivity analysis.
LIYE_PROXY_R2 <- 0.8
LIYE_PROXY_ALIGN_ALLELES <- 1L
LIYE_PROXY_PALINDROMES <- 1L
LIYE_PROXY_MAF_THRESHOLD <- 0.3
LIYE_API_SPLITSIZE <- 10000L
LIYE_API_PROXY_SPLITSIZE <- 500L

# ---------- reported focusing specifications ----------
# Current manuscript display:
#   Focused IVW:    tau_f = 1.2 and 1.5
#   Focused Median: tau_f = 1.5
LIYE_FIVW_TAU <- c(1.2, 1.5)
LIYE_FMED_TAU <- c(1.5)
LIYE_CONFIDENCE_LEVEL <- 0.95

# Keep the authors' released default. This is intentionally not changed to 200:
# Nbs is the internal Monte Carlo bootstrap in Focused.med.test(), not the
# moving-block bootstrap used by H-JADE.
LIYE_MEDIAN_NBS <- 10000L
LIYE_SEED_BASE <- 20260821L

# ---------- helpers for reproducibility-safe caches ----------
liye_hash_object <- function(x) {
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(x, tf, version = 2)
  unname(as.character(tools::md5sum(tf)))
}

liye_file_stamp <- function(path) {
  if (!file.exists(path)) return(list(path = path, exists = FALSE))
  fi <- file.info(path)
  list(
    path = normalizePath(path, winslash = "/", mustWork = FALSE),
    exists = TRUE,
    size = unname(fi$size),
    mtime = as.character(fi$mtime)
  )
}

liye_cache_valid <- function(cache_file, signature) {
  sig_file <- paste0(cache_file, ".signature.txt")
  if (!file.exists(cache_file) || !file.exists(sig_file)) return(FALSE)
  old <- tryCatch(readLines(sig_file, warn = FALSE), error = function(e) character(0))
  length(old) >= 1L && identical(trimws(old[1]), signature)
}

liye_write_cache_signature <- function(cache_file, signature) {
  writeLines(signature, paste0(cache_file, ".signature.txt"))
}

liye_focus_seed <- function(analysis_order, tau_f, method) {
  as.integer(
    LIYE_SEED_BASE + 1000L * as.integer(analysis_order) +
      round(100 * tau_f) + ifelse(method == "Focused Median", 1L, 0L)
  )
}

liye_focus_grid <- function() {
  rbind(
    data.frame(method = "Focused IVW", tau_f = LIYE_FIVW_TAU),
    data.frame(method = "Focused Median", tau_f = LIYE_FMED_TAU)
  )
}

liye_write_session_info <- function(path) {
  capture.output(sessionInfo(), file = path)
}
