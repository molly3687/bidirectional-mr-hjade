# Li--Ye focusing procedures for GWAS data.
# Load from run.R; tasks are selected with bimr_run().

liye_config <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Li--Ye focusing real-data configuration
# ============================================================
# Source run.R from the project root to access this analysis.
# The released Li--Ye functions are embedded in focusing.R;
# the original example script is not required.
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
LIYE_CODE_DIR <- getwd()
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
LIYE_FOCUSED_MAIN <- file.path(LIYE_CODE_DIR, "focusing.R")
LIYE_CACHE_SCHEMA_VERSION <- "LiYe-realdata-final-2026-09-09-v2"

# Focused-example.R is not sourced. Its reverse-direction example reuses p
# from the forward analysis. The analyses below compute p and tau_s
# separately for each direction.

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
# Real-data preprocessing settings:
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
# Reporting conventions:
#   Focused IVW:    tau_f = 1.2 and 1.5
#   Focused Median: tau_f = 1.5
LIYE_FIVW_TAU <- c(1.2, 1.5)
LIYE_FMED_TAU <- c(1.5)
LIYE_CONFIDENCE_LEVEL <- 0.95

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
  }, envir = envir)
}

liye_exact <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Li--Ye focusing with exact SNP matches from local GWAS VCFs
# ============================================================
#
# This runner avoids the OpenGWAS top-hit API restriction p <= 0.01.
# It uses complete local GWAS-VCF files to implement the
# published Supplement-G rough screen p < 0.05 exactly, and uses the
# local 1000 Genomes EUR PLINK reference for LD clumping.
#
# No OpenGWAS JWT is required by this runner.
#
# Data directory:
#   data/raw_data
#
# Local LD reference directory:
#   data/ref
#
# Li--Ye author code:
#   focusing.R (embedded original Li--Ye code)
#
# Analysis protocol
# 1) Load the Li--Ye reference functions from focusing.R.
# 2) For EACH direction separately:
#       local exposure GWAS
#       -> rough screen p < 0.05
#       -> PLINK clumping with p1 = 1e-5, r2 = 0.001, 10,000 kb
#       -> exact lookup of retained rsids in local outcome GWAS
#       -> TwoSampleMR harmonisation
#       -> Focusing.
# 3) The published rough screen p<0.05 is implemented and audited exactly.
#    The PLINK call uses only p<=1e-5 index-eligible SNPs.
#    This is computationally equivalent for the retained index-SNP set:
#    PLINK index variants must satisfy --clump-p1, and variants above p1
#    cannot become retained index variants or displace a p<=p1 index.
#    This avoids passing ~10^6 irrelevant p>1e-5 rows to PLINK.
# 4) Exact outcome SNP matches are used. The Supplement does not document
#    a proxy rule, so this runner does not silently introduce one. Missing
#    outcome rsids are recorded and dropped before harmonisation.
# 5) Report exactly the configurations used in the current manuscript:
#       Focused IVW: tau_f = 1.2 and 1.5
#       Focused Median: tau_f = 1.5
#    The Li--Ye reference implementation is retained in focusing.R.
#
# The VCF parser is streaming/chunked. It does NOT load the complete VCF
# into memory and does NOT require .tbi files.
# ============================================================

options(stringsAsFactors = FALSE)

LIYE_CODE_DIR <- getwd()
liye_config()

# ------------------------------------------------------------
# 0. Analysis settings
# ------------------------------------------------------------

raw_dir <- LIYE_RAW_DIR
ref_dir <- LIYE_REF_DIR
li_ye_repo_dir <- LIYE_CODE_DIR

focused_main <- LIYE_FOCUSED_MAIN

out_root <- LIYE_EXACT_ROOT

# If auto-detection does not find the desired EUR reference prefix,
# set this manually to the path WITHOUT .bed/.bim/.fam, e.g.
# eur_bfile_manual <- "data/ref/EUR"
eur_bfile_manual <- NULL

# If PLINK is not on PATH and not found under <repository-root>, either set:
# plink_bin_manual <- "C:/path/to/plink.exe"
# or install genetics.binaRies.
plink_bin_manual <- LIYE_PLINK_BIN

rough_screen_p <- LIYE_ROUGH_SCREEN_P
clump_index_p <- LIYE_CLUMP_P1
clump_r2 <- LIYE_CLUMP_R2
clump_kb <- LIYE_CLUMP_KB

fivw_tau_values <- LIYE_FIVW_TAU
fmed_tau_values <- LIYE_FMED_TAU
median_Nbs <- LIYE_MEDIAN_NBS
confidence_level <- LIYE_CONFIDENCE_LEVEL
harmonise_action <- LIYE_HARMONISE_ACTION

# Streaming parser: 50,000 VCF records per chunk is deliberately conservative
# for Windows memory use. Increase to 100000 if desired.
vcf_chunk_size <- 50000L

# Exact outcome lookup is much cheaper per row than the full p-value parser,
# so use larger chunks for materially faster sequential scans.
outcome_lookup_chunk_size <- 250000L

# Progress message every this many outcome VCF records.
outcome_progress_every <- 1000000L

# Cache behavior
force_reparse_rough <- FALSE
force_rescan_outcome <- FALSE
force_reclump <- FALSE
force_rerun_focusing <- TRUE

# Stop immediately after the first directional error during a formal run.
stop_on_analysis_error <- TRUE

dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_root, "cache_gwas"), showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 1. Required packages / authors' code
# ------------------------------------------------------------

required_packages <- c("data.table", "TwoSampleMR", "ieugwasr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this script."
  )
}

if (!file.exists(file.path(.project_dir, "focusing.R"))) {
  stop("Cannot find focusing.R at: ", focused_main)
}
observed_focused_md5 <- code_checksum("focusing.R")

if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function")) {
  stop("The required Li--Ye focusing functions are unavailable.")
}

# ------------------------------------------------------------
# 2. Analysis manifest and local VCF audit
# ------------------------------------------------------------

GWAS_MANIFEST <- LIYE_GWAS_MANIFEST

missing_vcf <- GWAS_MANIFEST$path[!file.exists(GWAS_MANIFEST$path)]
if (length(missing_vcf) > 0L) {
  stop(
    "Missing required local GWAS-VCF file(s):\n",
    paste(missing_vcf, collapse = "\n")
  )
}

ANALYSIS_MANIFEST <- LIYE_ANALYSIS_MANIFEST

path_for_id <- function(id) {
  z <- GWAS_MANIFEST$path[GWAS_MANIFEST$gwas_id == id]
  if (length(z) != 1L) stop("Could not resolve exactly one local VCF for ", id)
  z
}
ANALYSIS_MANIFEST$exposure_file <- vapply(
  ANALYSIS_MANIFEST$exposure_id, path_for_id, character(1)
)
ANALYSIS_MANIFEST$outcome_file <- vapply(
  ANALYSIS_MANIFEST$outcome_id, path_for_id, character(1)
)

write.csv(GWAS_MANIFEST, file.path(out_root, "LOCAL_GWAS_manifest.csv"), row.names = FALSE)
write.csv(ANALYSIS_MANIFEST, file.path(out_root, "REALDATA_analysis_manifest.csv"), row.names = FALSE)

vcf_audit <- data.frame(
  gwas_id = GWAS_MANIFEST$gwas_id,
  path = GWAS_MANIFEST$path,
  size_bytes = file.info(GWAS_MANIFEST$path)$size,
  modified = as.character(file.info(GWAS_MANIFEST$path)$mtime),
  stringsAsFactors = FALSE
)
write.csv(vcf_audit, file.path(out_root, "LOCAL_GWAS_file_audit.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 3. Auto-detect local EUR PLINK reference and PLINK executable
# ------------------------------------------------------------

has_bfile_triplet <- function(prefix) {
  all(file.exists(paste0(prefix, c(".bed", ".bim", ".fam"))))
}

detect_eur_bfile <- function(ref_dir, manual = NULL) {
  if (!is.null(manual)) {
    if (!has_bfile_triplet(manual)) {
      stop("eur_bfile_manual does not have a complete .bed/.bim/.fam triplet: ", manual)
    }
    return(normalizePath(manual, winslash = "/", mustWork = FALSE))
  }

  beds <- list.files(
    ref_dir,
    pattern = "\\.bed$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  if (length(beds) == 0L) stop("No .bed files found under ", ref_dir)

  prefixes <- sub("\\.bed$", "", beds, ignore.case = TRUE)
  complete <- prefixes[vapply(prefixes, has_bfile_triplet, logical(1))]
  if (length(complete) == 0L) {
    stop("No complete bed/bim/fam reference triplet found under ", ref_dir)
  }

  base <- basename(complete)
  exact_eur <- complete[tolower(base) == "eur"]
  if (length(exact_eur) == 1L) {
    return(normalizePath(exact_eur, winslash = "/", mustWork = FALSE))
  }

  eur_like <- complete[grepl("eur", base, ignore.case = TRUE)]
  if (length(eur_like) == 1L) {
    return(normalizePath(eur_like, winslash = "/", mustWork = FALSE))
  }

  stop(
    "Could not uniquely auto-detect the EUR bfile prefix.\nCandidates:\n",
    paste(complete, collapse = "\n"),
    "\nSet eur_bfile_manual at the top of the script."
  )
}

detect_plink <- function(manual = NULL) {
  if (!is.null(manual)) {
    if (!file.exists(manual)) stop("plink_bin_manual does not exist: ", manual)
    return(normalizePath(manual, winslash = "/", mustWork = TRUE))
  }

  p <- Sys.which("plink")
  if (length(p) == 1L && nzchar(p) && file.exists(p)) {
    return(normalizePath(p, winslash = "/", mustWork = TRUE))
  }

  candidates <- list.files(
    getwd(),
    pattern = "^plink(\\.exe)?$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  if (length(candidates) == 1L) {
    return(normalizePath(candidates, winslash = "/", mustWork = TRUE))
  }
  if (length(candidates) > 1L) {
    # Prefer an exact plink.exe basename, then the shortest path.
    exact <- candidates[tolower(basename(candidates)) == "plink.exe"]
    if (length(exact) > 0L) candidates <- exact
    candidates <- candidates[order(nchar(candidates))]
    return(normalizePath(candidates[1], winslash = "/", mustWork = TRUE))
  }

  if (requireNamespace("genetics.binaRies", quietly = TRUE)) {
    q <- genetics.binaRies::get_plink_binary()
    if (file.exists(q)) {
      return(normalizePath(q, winslash = "/", mustWork = TRUE))
    }
  }

  stop(
    "PLINK executable was not found.\n",
    "Either set plink_bin_manual at the top of this script, put plink.exe on PATH,\n",
    "or install genetics.binaRies and rerun:\n",
    '  remotes::install_github("MRCIEU/genetics.binaRies")'
  )
}

eur_bfile <- detect_eur_bfile(ref_dir, eur_bfile_manual)
plink_bin <- detect_plink(plink_bin_manual)

verify_genetics_plink <- function(plink_bin) {
  out <- tryCatch(
    system2(plink_bin, args = "--version", stdout = TRUE, stderr = TRUE),
    error = function(e) conditionMessage(e)
  )
  txt <- paste(out, collapse = " ")
  if (!grepl("\\bPLINK\\b.*v?1\\.|\\bPLINK\\b.*v?2\\.", txt, ignore.case = TRUE)) {
    stop(
      "The selected executable does not appear to be genetics PLINK.\n",
      "Selected path: ", plink_bin, "\n",
      "Version output: ", txt, "\n",
      "Set plink_bin_manual to the genetics PLINK executable, e.g. ",
      "tools/plink.exe. PuTTY's plink.exe is NOT the correct program."
    )
  }
  out
}

plink_version <- verify_genetics_plink(plink_bin)

cat("Local EUR LD reference: ", eur_bfile, "\n", sep = "")
cat("Genetics PLINK binary: ", plink_bin, "\n", sep = "")
cat("PLINK version: ", paste(plink_version, collapse = " "), "\n", sep = "")

writeLines(plink_version, file.path(out_root, "plink_version.txt"))

ref_audit <- data.frame(
  bfile_prefix = eur_bfile,
  bed_size = file.info(paste0(eur_bfile, ".bed"))$size,
  bim_size = file.info(paste0(eur_bfile, ".bim"))$size,
  fam_size = file.info(paste0(eur_bfile, ".fam"))$size,
  plink_bin = plink_bin,
  stringsAsFactors = FALSE
)
write.csv(ref_audit, file.path(out_root, "LOCAL_LD_reference_audit.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 3b. Validate the ACTUAL local GWAS-VCF headers
# ------------------------------------------------------------

read_gwas_vcf_header <- function(vcf_file, max_header_lines = 5000L) {
  con <- gzfile(vcf_file, open = "rt")
  on.exit(close(con), add = TRUE)

  out <- character(0)
  repeat {
    z <- readLines(con, n = 200L, warn = FALSE)
    if (length(z) == 0L) break
    out <- c(out, z)

    if (any(startsWith(z, "#CHROM"))) break
    if (length(out) > max_header_lines) {
      stop(
        "VCF header exceeded ", max_header_lines,
        " lines without a #CHROM line: ", vcf_file
      )
    }
  }

  if (!any(startsWith(out, "#CHROM"))) {
    stop("Could not find #CHROM header line in: ", vcf_file)
  }
  out
}

audit_one_gwas_vcf_header <- function(vcf_file, gwas_id) {
  h <- read_gwas_vcf_header(vcf_file)

  gwasformat_line <- grep("^##gwasformat=", h, value = TRUE)
  lp_line <- grep("^##FORMAT=<ID=LP,", h, value = TRUE)
  es_line <- grep("^##FORMAT=<ID=ES,", h, value = TRUE)
  se_line <- grep("^##FORMAT=<ID=SE,", h, value = TRUE)
  chrom_line <- grep("^#CHROM", h, value = TRUE)

  if (length(lp_line) != 1L) {
    stop(
      "Expected exactly one FORMAT/LP definition in ", gwas_id,
      " but found ", length(lp_line), "."
    )
  }

  # Official OpenGWAS GWAS-VCF semantics: LP is -log10(p).
  # Validate the VCF field definition in each local input file.
  lp_declares_neglog10 <- grepl(
    "-log10.*p[- ]?value|-log10.*pvalue",
    lp_line,
    ignore.case = TRUE,
    perl = TRUE
  )
  if (!isTRUE(lp_declares_neglog10)) {
    stop(
      "The local file does not explicitly declare FORMAT/LP as -log10(p):\n",
      vcf_file, "\n",
      "Header line:\n", lp_line, "\n",
      "Stop rather than guessing the p-value scale."
    )
  }

  if (length(es_line) != 1L || length(se_line) != 1L) {
    stop(
      "Required ES/SE FORMAT definitions are missing or duplicated in ",
      gwas_id, "."
    )
  }

  cols <- strsplit(chrom_line[1], "\t", fixed = TRUE)[[1]]
  if (length(cols) < 10L) {
    stop(
      "Expected at least one GWAS sample column after FORMAT in ",
      gwas_id, "; found only ", length(cols), " VCF columns."
    )
  }

  data.frame(
    gwas_id = gwas_id,
    file = vcf_file,
    gwasformat = if (length(gwasformat_line) > 0L) {
      sub("^##gwasformat=", "", gwasformat_line[1])
    } else {
      NA_character_
    },
    LP_header = lp_line[1],
    LP_semantics_verified_neglog10p = TRUE,
    ES_header = es_line[1],
    SE_header = se_line[1],
    n_study_sample_columns = length(cols) - 9L,
    study_sample_names = paste(cols[10:length(cols)], collapse = ";"),
    stringsAsFactors = FALSE
  )
}

cat("\nValidating local GWAS-VCF header semantics...\n")
header_audit_list <- vector("list", nrow(GWAS_MANIFEST))
for (jj in seq_len(nrow(GWAS_MANIFEST))) {
  header_audit_list[[jj]] <- audit_one_gwas_vcf_header(
    GWAS_MANIFEST$path[jj],
    GWAS_MANIFEST$gwas_id[jj]
  )
  cat(
    "  ", GWAS_MANIFEST$gwas_id[jj],
    ": LP verified as -log10(p)",
    if (!is.na(header_audit_list[[jj]]$gwasformat)) {
      paste0("; ", header_audit_list[[jj]]$gwasformat)
    } else {
      ""
    },
    "\n",
    sep = ""
  )
}
header_audit <- do.call(rbind, header_audit_list)
write.csv(
  header_audit,
  file.path(out_root, "LOCAL_GWAS_VCF_header_audit.csv"),
  row.names = FALSE
)

# The two p-value operations used below are therefore:
#   raw p-value = 10^(-LP)
#   p < c  <=>  LP > -log10(c)
stopifnot(
  isTRUE(all.equal(10^(-5), 1e-5)),
  (-log10(0.05)) > 1.30,
  (-log10(0.05)) < 1.31
)


# ------------------------------------------------------------
# 4. Streaming GWAS-VCF parser
# ------------------------------------------------------------

num_or_na <- function(x) {
  x[x %in% c("", ".", "NA", "NaN")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

extract_info_rsid <- function(info) {
  info <- as.character(info)
  has <- !is.na(info) & grepl("(^|;)RSID=", info, perl = TRUE)
  out <- rep(NA_character_, length(info))
  if (any(has)) {
    out[has] <- sub(
      "^.*(?:^|;)RSID=([^;]+).*$",
      "\\1",
      info[has],
      perl = TRUE
    )
  }
  out
}

extract_format_id <- function(format_vec, sample_vec) {
  format_vec <- as.character(format_vec)
  sample_vec <- as.character(sample_vec)
  out <- rep(NA_character_, length(format_vec))

  for (fmt in unique(format_vec)) {
    ii <- which(format_vec == fmt)
    fields <- strsplit(fmt, ":", fixed = TRUE)[[1]]
    id_pos <- match("ID", fields)

    if (!is.na(id_pos)) {
      vals <- data.table::tstrsplit(sample_vec[ii], ":", fixed = TRUE)
      if (id_pos <= length(vals)) {
        out[ii] <- as.character(vals[[id_pos]])
      }
    }
  }
  out
}

resolve_gwas_vcf_rsid <- function(vcf_id, info, format_vec, sample_vec) {
  vcf_id <- as.character(vcf_id)
  snp <- rep(NA_character_, length(vcf_id))

  ok_vcf <- !is.na(vcf_id) & grepl("^rs[0-9]+$", vcf_id)
  snp[ok_vcf] <- vcf_id[ok_vcf]

  need <- is.na(snp)
  if (any(need)) {
    info_rsid <- extract_info_rsid(info)
    ok_info <- need & !is.na(info_rsid) & grepl("^rs[0-9]+$", info_rsid)
    snp[ok_info] <- info_rsid[ok_info]
  }

  need <- is.na(snp)
  if (any(need)) {
    fmt_id <- extract_format_id(format_vec, sample_vec)
    ok_fmt <- need & !is.na(fmt_id) & grepl("^rs[0-9]+$", fmt_id)
    snp[ok_fmt] <- fmt_id[ok_fmt]
  }

  snp
}

parse_gwas_vcf_rows <- function(lines, need_lp = TRUE) {
  if (length(lines) == 0L) return(data.table::data.table())

  x <- data.table::fread(
    text = paste(lines, collapse = "\n"),
    sep = "\t",
    header = FALSE,
    quote = "",
    select = c(1, 2, 3, 4, 5, 8, 9, 10),
    showProgress = FALSE,
    data.table = TRUE
  )
  data.table::setnames(
    x,
    c("CHR", "POS", "VCF_ID", "REF", "ALT", "INFO", "FORMAT", "SAMPLE")
  )

  resolved_snp <- resolve_gwas_vcf_rsid(
    x$VCF_ID, x$INFO, x$FORMAT, x$SAMPLE
  )

  out_list <- vector("list", length(unique(x$FORMAT)))
  kk <- 1L

  for (fmt in unique(x$FORMAT)) {
    ii <- which(x$FORMAT == fmt)
    fields <- strsplit(fmt, ":", fixed = TRUE)[[1]]
    vals <- data.table::tstrsplit(x$SAMPLE[ii], ":", fixed = TRUE)

    get_field <- function(name) {
      j <- match(name, fields)
      if (is.na(j) || j > length(vals)) {
        return(rep(NA_character_, length(ii)))
      }
      vals[[j]]
    }

    get_field_any <- function(names) {
      for (nm in names) {
        j <- match(nm, fields)
        if (!is.na(j) && j <= length(vals)) {
          return(vals[[j]])
        }
      }
      rep(NA_character_, length(ii))
    }

    if (!all(c("ES", "SE", "LP") %in% fields)) {
      stop(
        "A GWAS-VCF row block is missing required ES/SE/LP FORMAT fields. ",
        "Observed FORMAT: ", fmt
      )
    }

    dt <- data.table::data.table(
      SNP = resolved_snp[ii],
      chr = as.character(x$CHR[ii]),
      pos = as.integer(x$POS[ii]),
      other_allele = as.character(x$REF[ii]),
      effect_allele = as.character(x$ALT[ii]),
      beta = num_or_na(get_field("ES")),
      se = num_or_na(get_field("SE")),
      LP = num_or_na(get_field("LP")),
      eaf = num_or_na(get_field("AF")),
      samplesize = num_or_na(get_field_any(c("SS", "NS"))),
      ncase = num_or_na(get_field("NC"))
    )
    out_list[[kk]] <- dt
    kk <- kk + 1L
  }

  ans <- data.table::rbindlist(out_list, use.names = TRUE, fill = TRUE)

  # FORMAT/LP is verified from the actual file header to be -log10(p).
  # Hence reconstruct the ordinary p-value as p = 10^(-LP).
  ans[, pval := data.table::fifelse(
    is.finite(LP) & LP >= 0,
    10^(-LP),
    NA_real_
  )]
  ans
}

# Self-test both rsID layouts before scanning large files.
selftest_v10 <- resolve_gwas_vcf_rsid(
  vcf_id = ".",
  info = ".",
  format_vec = "ES:SE:LP:AF:SS:NC:ID",
  sample_vec = "0.1:0.01:5:0.2:10000:1000:rs123"
)
selftest_v12 <- resolve_gwas_vcf_rsid(
  vcf_id = ".",
  info = "RSID=rs456",
  format_vec = "ES:SE:LP:AF",
  sample_vec = "0.1:0.01:5:0.2"
)
if (!identical(selftest_v10, "rs123") || !identical(selftest_v12, "rs456")) {
  stop("Internal GWAS-VCF rsID parser self-test failed. No large file was scanned.")
}

stream_vcf_p_lt <- function(vcf_file, p_threshold, chunk_size = vcf_chunk_size) {
  lp_threshold <- -log10(p_threshold)
  con <- gzfile(vcf_file, open = "rt")
  on.exit(close(con), add = TRUE)

  ans <- list()
  kk <- 1L
  total_data_lines <- 0L
  kept_lines <- 0L

  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (length(lines) == 0L) break

    lines <- lines[!startsWith(lines, "#")]
    if (length(lines) == 0L) next

    total_data_lines <- total_data_lines + length(lines)
    dt <- parse_gwas_vcf_rows(lines)

    keep <- is.finite(dt$LP) &
      dt$LP > lp_threshold &
      !is.na(dt$SNP) &
      nzchar(dt$SNP)

    if (any(keep)) {
      ans[[kk]] <- dt[keep]
      kept_lines <- kept_lines + sum(keep)
      kk <- kk + 1L
    }

    if (total_data_lines %% (chunk_size * 20L) < chunk_size) {
      cat(
        "  scanned ", format(total_data_lines, big.mark = ","),
        " records; retained ", format(kept_lines, big.mark = ","),
        " with p<", p_threshold, "\n", sep = ""
      )
    }
  }

  if (length(ans) == 0L) return(data.table::data.table())

  out <- data.table::rbindlist(ans, use.names = TRUE, fill = TRUE)

  # Keep one record per rsid, preferring the smallest p-value.
  data.table::setorder(out, SNP, pval)
  out <- out[!duplicated(SNP)]
  data.table::setorder(out, pval)

  attr(out, "total_vcf_records_scanned") <- total_data_lines
  out
}

stream_vcf_rsids <- function(
  vcf_file,
  target_rsids,
  chunk_size = outcome_lookup_chunk_size,
  progress_every = outcome_progress_every
) {
  target_rsids <- unique(as.character(target_rsids))
  target_rsids <- target_rsids[!is.na(target_rsids) & nzchar(target_rsids)]

  if (length(target_rsids) == 0L) return(data.table::data.table())

  con <- gzfile(vcf_file, open = "rt")
  on.exit(close(con), add = TRUE)

  ans <- list()
  kk <- 1L
  total_data_lines <- 0L
  found <- character(0)
  next_progress <- progress_every

  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (length(lines) == 0L) break

    lines <- lines[!startsWith(lines, "#")]
    if (length(lines) == 0L) next
    total_data_lines <- total_data_lines + length(lines)

    id_dt <- data.table::fread(
      text = paste(lines, collapse = "\n"),
      sep = "\t",
      header = FALSE,
      quote = "",
      select = c(3, 8, 9, 10),
      showProgress = FALSE,
      data.table = TRUE
    )
    data.table::setnames(id_dt, c("VCF_ID", "INFO", "FORMAT", "SAMPLE"))

    row_rsids <- resolve_gwas_vcf_rsid(
      id_dt$VCF_ID,
      id_dt$INFO,
      id_dt$FORMAT,
      id_dt$SAMPLE
    )

    hit <- !is.na(row_rsids) &
      match(row_rsids, target_rsids, nomatch = 0L) > 0L

    if (any(hit)) {
      dt <- parse_gwas_vcf_rows(lines[hit])
      dt <- dt[
        !is.na(SNP) &
          match(SNP, target_rsids, nomatch = 0L) > 0L
      ]

      if (nrow(dt) > 0L) {
        ans[[kk]] <- dt
        found <- union(found, dt$SNP)
        kk <- kk + 1L
      }
    }

    if (total_data_lines >= next_progress) {
      cat(
        "  outcome scan: ",
        format(total_data_lines, big.mark = ","),
        " records; found ",
        length(found), " / ", length(target_rsids),
        " target rsids\n",
        sep = ""
      )
      while (next_progress <= total_data_lines) {
        next_progress <- next_progress + progress_every
      }
    }

    if (length(found) == length(target_rsids)) {
      cat(
        "  all ", length(target_rsids),
        " target rsids found after scanning ",
        format(total_data_lines, big.mark = ","),
        " records\n",
        sep = ""
      )
      break
    }
  }

  if (length(found) < length(target_rsids)) {
    cat(
      "  outcome scan completed: found ",
      length(found), " / ", length(target_rsids),
      " target rsids; ",
      length(setdiff(target_rsids, found)),
      " exact rsids absent from the outcome VCF\n",
      sep = ""
    )
  }

  if (length(ans) == 0L) return(data.table::data.table())

  out <- data.table::rbindlist(ans, use.names = TRUE, fill = TRUE)
  data.table::setorder(out, SNP, pval)
  out <- out[!duplicated(SNP)]
  attr(out, "total_vcf_records_scanned") <- total_data_lines
  attr(out, "target_n") <- length(target_rsids)
  attr(out, "found_n") <- length(unique(out$SNP))
  out
}

# ------------------------------------------------------------
# 5. TwoSampleMR conversion / Focusing helpers
# ------------------------------------------------------------

to_tsmr <- function(dt, type, trait, gwas_id) {
  stopifnot(type %in% c("exposure", "outcome"))

  d <- as.data.frame(dt)
  d$trait_name <- trait

  out <- TwoSampleMR::format_data(
    d,
    type = type,
    phenotype_col = "trait_name",
    snp_col = "SNP",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col = "other_allele",
    eaf_col = "eaf",
    pval_col = "pval",
    chr_col = "chr",
    pos_col = "pos",
    samplesize_col = "samplesize"
  )

  if (type == "exposure") {
    out$id.exposure <- gwas_id
    out$exposure <- trait
  } else {
    out$id.outcome <- gwas_id
    out$outcome <- trait
  }
  out
}

clean_harmonised <- function(dat) {
  if (!is.data.frame(dat) || nrow(dat) == 0L) return(dat)

  keep <- rep(TRUE, nrow(dat))
  if ("mr_keep" %in% names(dat)) keep <- keep & (dat$mr_keep %in% TRUE)

  keep <- keep &
    is.finite(dat$beta.exposure) &
    is.finite(dat$se.exposure) & dat$se.exposure > 0 &
    is.finite(dat$beta.outcome) &
    is.finite(dat$se.outcome) & dat$se.outcome > 0 &
    !is.na(dat$SNP) & nzchar(dat$SNP)

  out <- dat[keep, , drop = FALSE]
  if (anyDuplicated(out$SNP)) out <- out[!duplicated(out$SNP), , drop = FALSE]
  rownames(out) <- NULL
  out
}

pval_display <- function(p, method, auto_reject) {
  if (is.na(p)) return(NA_character_)
  if (isTRUE(auto_reject) && p == 0) return("0 (released <=2 rule)")
  if (method == "Focused Median" && p == 0) {
    return(paste0("0 (released code; 0/", median_Nbs, " bootstrap exceedances)"))
  }
  format(p, digits = 6, scientific = TRUE)
}

run_focusing <- function(dat, a, tau_f, method, seed_now) {
  p <- nrow(dat)
  if (p == 0L) stop("No harmonised candidate SNPs.")

  tau_s <- qnorm(1 - 1 / p)
  strong_n <- sum(abs(dat$beta.exposure) / dat$se.exposure >= tau_s, na.rm = TRUE)

  fit <- tryCatch(
    {
      if (method == "Focused IVW") {
        Focused.ivw.test(
          beta.out = dat$beta.outcome,
          beta.exp = dat$beta.exposure,
          se.out = dat$se.outcome,
          se.exp = dat$se.exposure,
          tau.f = tau_f,
          tau.s = tau_s,
          alpha = confidence_level
        )
      } else {
        set.seed(seed_now)
        Focused.med.test(
          beta.out = dat$beta.outcome,
          beta.exp = dat$beta.exposure,
          se.out = dat$se.outcome,
          se.exp = dat$se.exposure,
          tau.f = tau_f,
          tau.s = tau_s,
          alpha = confidence_level,
          Nbs = median_Nbs
        )
      }
    },
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(list(
      result = data.frame(
        pair_id = a$pair_id,
        analysis_id = a$analysis_id,
        exposure_trait = a$exposure_trait,
        outcome_trait = a$outcome_trait,
        exposure_id = a$exposure_id,
        outcome_id = a$outcome_id,
        method = method,
        tau_f = tau_f,
        tau_s = tau_s,
        candidate_p = p,
        strong_exp_n = strong_n,
        focused_n = NA_integer_,
        small_focused_rule_trigger = NA,
        published_logp_rule_trigger = NA,
        released_ivw_sd_recomputed = NA_real_,
        released_ivw_pval_stable = NA_real_,
        published_ivw_pval_same_set = NA_real_,
        published_ivw_reject_same_set = NA,
        released_vs_published_ivw_reject_differs = NA,
        statistic = NA_real_,
        rejection_region_lower = NA_real_,
        rejection_region_upper = NA_real_,
        pval = NA_real_,
        pval_display = NA_character_,
        reject_5pct = NA,
        median_bootstrap_N = if (method == "Focused Median") median_Nbs else NA_integer_,
        median_bootstrap_seed = if (method == "Focused Median") seed_now else NA_integer_,
        focusing_error = conditionMessage(fit),
        stringsAsFactors = FALSE
      ),
      focused = dat[FALSE, , drop = FALSE]
    ))
  }

  Vtau <- fit$Vtau
  nf <- length(Vtau)
  auto <- nf <= 2L

  stat <- NA_real_
  if (method == "Focused IVW" && !is.null(fit$IVW.focus)) {
    stat <- as.numeric(fit$IVW.focus)
  }
  if (method == "Focused Median" && !is.null(fit$Med.focus)) {
    stat <- as.numeric(fit$Med.focus)
  }

  rej_region <- c(NA_real_, NA_real_)
  if (!is.null(fit$rej.region) && length(fit$rej.region) >= 2L) {
    rej_region <- as.numeric(fit$rej.region[1:2])
  }

  pp <- if (!is.null(fit$pval)) as.numeric(fit$pval) else NA_real_
  released_reject <- if (!is.null(fit$rej)) isTRUE(fit$rej) else NA

  # Diagnostic only: the published Algorithm 1 differs from the released
  # Focused-main.R for Focused IVW. The paper directly rejects when
  # |F| <= log(p), and its displayed asymptotic SD does not include the
  # released code's empirical x1.2 multiplier. The reference
  # implementation is used as PRIMARY; the literal paper-algorithm result
  # is also recorded on the same focused set to document the discrepancy.
  released_ivw_sd <- NA_real_
  released_ivw_p_stable <- NA_real_
  published_ivw_p <- NA_real_
  published_ivw_reject <- NA
  if (method == "Focused IVW") {
    if (nf > 0L) {
      wts0_released <- (dat$beta.exposure[Vtau] / dat$se.outcome[Vtau])^2
      Vtrunc_released <- 1 - 2 * tau_f * dnorm(tau_f) /
        (pnorm(tau_f) - pnorm(-tau_f))
      released_ivw_sd <- sqrt(Vtrunc_released) / sqrt(sum(wts0_released)) * 1.2
      if (is.finite(stat) && is.finite(released_ivw_sd) && released_ivw_sd > 0) {
        released_ivw_p_stable <- 2 * pnorm(-abs(stat) / released_ivw_sd)
      }
    }

    if (nf <= log(p)) {
      published_ivw_p <- 0
      published_ivw_reject <- TRUE
    } else if (nf > 0L) {
      wts0_paper <- (dat$beta.exposure[Vtau] / dat$se.outcome[Vtau])^2
      Vtrunc_paper <- 1 - 2 * tau_f * dnorm(tau_f) /
        (pnorm(tau_f) - pnorm(-tau_f))
      sd_paper <- sqrt(Vtrunc_paper) / sqrt(sum(wts0_paper))
      if (is.finite(stat) && is.finite(sd_paper) && sd_paper > 0) {
        published_ivw_p <- 2 * pnorm(-abs(stat) / sd_paper)
        published_ivw_reject <- published_ivw_p <= (1 - confidence_level)
      }
    }
  }

  list(
    result = data.frame(
      pair_id = a$pair_id,
      analysis_id = a$analysis_id,
      exposure_trait = a$exposure_trait,
      outcome_trait = a$outcome_trait,
      exposure_id = a$exposure_id,
      outcome_id = a$outcome_id,
      method = method,
      tau_f = tau_f,
      tau_s = tau_s,
      candidate_p = p,
      strong_exp_n = strong_n,
      focused_n = nf,
      small_focused_rule_trigger = auto,
      published_logp_rule_trigger = (nf <= log(p)),
      released_ivw_sd_recomputed = released_ivw_sd,
      released_ivw_pval_stable = released_ivw_p_stable,
      published_ivw_pval_same_set = published_ivw_p,
      published_ivw_reject_same_set = published_ivw_reject,
      released_vs_published_ivw_reject_differs = if (
        method == "Focused IVW" && !is.na(released_reject) && !is.na(published_ivw_reject)
      ) released_reject != published_ivw_reject else NA,
      statistic = stat,
      rejection_region_lower = rej_region[1],
      rejection_region_upper = rej_region[2],
      pval = pp,
      pval_display = pval_display(pp, method, auto),
      reject_5pct = released_reject,
      median_bootstrap_N = if (method == "Focused Median") median_Nbs else NA_integer_,
      median_bootstrap_seed = if (method == "Focused Median") seed_now else NA_integer_,
      focusing_error = NA_character_,
      stringsAsFactors = FALSE
    ),
    focused = if (nf > 0L) dat[Vtau, , drop = FALSE] else dat[FALSE, , drop = FALSE]
  )
}

# ------------------------------------------------------------
# 6. Main six-direction run
# ------------------------------------------------------------

all_results <- list()
all_diag <- list()
all_errors <- list()

for (ii in seq_len(nrow(ANALYSIS_MANIFEST))) {
  a <- ANALYSIS_MANIFEST[ii, , drop = FALSE]
  analysis_dir <- file.path(out_root, a$analysis_id)
  cache_dir <- file.path(analysis_dir, "cache")
  dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  # Remove stale Fo-Median tau_f=1.2 output; this specification is not run.
  obsolete_fmed12 <- file.path(analysis_dir, "05_focused_snps_FoMedian_tauf_1p2.csv")
  if (file.exists(obsolete_fmed12)) unlink(obsolete_fmed12)

  cat("\n============================================================\n")
  cat("[", ii, "/6] ", a$analysis_id, "\n", sep = "")
  cat("Exposure: ", a$exposure_file, "\n", sep = "")
  cat("Outcome:  ", a$outcome_file, "\n", sep = "")
  cat("============================================================\n")

  err_this <- NULL

  one_analysis <- tryCatch(
    {
      # Stage 1: local full-GWAS p<.05 rough screen
      rough_cache <- file.path(
        out_root, "cache_gwas",
        paste0(a$exposure_id, "_rough_p005.rds")
      )

      rough_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "rough_screen_v2",
        exposure_file = liye_file_stamp(a$exposure_file),
        rough_screen_p = rough_screen_p,
        vcf_chunk_size = vcf_chunk_size
      ))
      if (liye_cache_valid(rough_cache, rough_signature) && !force_reparse_rough) {
        cat("[CACHE] rough p<0.05 exposure screen (signature matched)\n")
        rough <- readRDS(rough_cache)
      } else {
        cat("[LOCAL VCF] streaming exposure GWAS for p<0.05...\n")
        rough <- stream_vcf_p_lt(
          a$exposure_file,
          p_threshold = rough_screen_p
        )
        if (nrow(rough) == 0L) stop("No exposure variants with p<0.05.")
        saveRDS(rough, rough_cache, compress = TRUE)
        liye_write_cache_signature(rough_cache, rough_signature)
      }

      rough <- rough[
        is.finite(pval) & pval < rough_screen_p &
          !is.na(SNP) & grepl("^rs[0-9]+$", SNP)
      ]
      data.table::setorder(rough, pval)
      rough <- rough[!duplicated(SNP)]

      if (nrow(rough) == 0L) {
        stop("No rsID variants remain in the p<0.05 rough screen.")
      }

      index_eligible_n <- sum(rough$pval <= clump_index_p, na.rm = TRUE)
      if (index_eligible_n == 0L) {
        stop("No exposure SNP has p<=1e-5.")
      }

      write.csv(
        as.data.frame(rough[seq_len(min(nrow(rough), 5000L))]),
        file.path(analysis_dir, "01_rough_p005_first5000.csv"),
        row.names = FALSE
      )

      # Stage 2: local PLINK clumping
      #
      # Clumping input restriction:
      # The p<0.05 rough screen is retained for diagnostics.
      # PLINK's retained index variants must satisfy --clump-p1 = 1e-5.
      # A variant with p>1e-5 cannot become an index variant and cannot
      # displace a lower-p index variant. Therefore the retained index-SNP set
      # is unchanged if PLINK is given only the p<=1e-5 index-eligible subset.
      # This avoids passing ~millions of p>1e-5 rows to PLINK.
      eligible <- rough[
        is.finite(pval) & pval <= clump_index_p
      ]
      data.table::setorder(eligible, pval)

      if (nrow(eligible) == 0L) {
        stop("No p<=1e-5 index-eligible exposure SNPs are available for clumping.")
      }

      write.csv(
        as.data.frame(eligible),
        file.path(analysis_dir, "01b_index_eligible_p1e5.csv"),
        row.names = FALSE
      )

      clump_cache <- file.path(cache_dir, "02_clumped_rsids.rds")
      clump_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "local_clump_v2",
        eligible = as.data.frame(eligible[, c("SNP", "pval"), with = FALSE]),
        clump_p1 = clump_index_p,
        clump_r2 = clump_r2,
        clump_kb = clump_kb,
        bfile_bed = liye_file_stamp(paste0(eur_bfile, ".bed")),
        bfile_bim = liye_file_stamp(paste0(eur_bfile, ".bim")),
        bfile_fam = liye_file_stamp(paste0(eur_bfile, ".fam")),
        plink = liye_file_stamp(plink_bin)
      ))
      if (liye_cache_valid(clump_cache, clump_signature) && !force_reclump) {
        cat("[CACHE] local PLINK clumping (signature matched)\n")
        clumped <- readRDS(clump_cache)
      } else {
        cat(
          "[LOCAL PLINK] rough-screen n=", format(nrow(rough), big.mark = ","),
          "; index-eligible p<=1e-5 n=", format(nrow(eligible), big.mark = ","),
          "; clumping eligible SNPs with r2=", clump_r2,
          ", kb=", clump_kb, "...\n", sep = ""
        )

        clump_input <- data.frame(
          rsid = eligible$SNP,
          pval = eligible$pval,
          id = a$analysis_id,
          stringsAsFactors = FALSE
        )

        clumped <- ieugwasr::ld_clump(
          dat = clump_input,
          clump_kb = clump_kb,
          clump_r2 = clump_r2,
          clump_p = clump_index_p,
          bfile = eur_bfile,
          plink_bin = plink_bin
        )

        if (!is.data.frame(clumped) || nrow(clumped) == 0L) {
          stop("Local PLINK clumping returned no retained SNPs.")
        }
        saveRDS(clumped, clump_cache)
        liye_write_cache_signature(clump_cache, clump_signature)
      }

      retained_rsids <- unique(clumped$rsid)
      exp_clumped <- rough[SNP %in% retained_rsids]
      data.table::setorder(exp_clumped, pval)

      # Integrity check: retained PLINK index SNPs should satisfy p<=1e-5.
      if (any(exp_clumped$pval > clump_index_p, na.rm = TRUE)) {
        stop(
          "PLINK returned retained SNP(s) with p>1e-5. ",
          "Stop for audit rather than silently changing preprocessing."
        )
      }

      write.csv(
        as.data.frame(exp_clumped),
        file.path(analysis_dir, "02_exposure_clumped.csv"),
        row.names = FALSE
      )

      # Stage 3: exact local outcome lookup
      outcome_cache <- file.path(cache_dir, "03_outcome_exact_rsids.rds")
      outcome_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "exact_outcome_lookup_v2",
        outcome_file = liye_file_stamp(a$outcome_file),
        retained_rsids = sort(retained_rsids),
        outcome_lookup_chunk_size = outcome_lookup_chunk_size
      ))
      if (liye_cache_valid(outcome_cache, outcome_signature) && !force_rescan_outcome) {
        cat("[CACHE] exact outcome rsid lookup (signature matched)\n")
        out_exact <- readRDS(outcome_cache)
      } else {
        cat(
          "[LOCAL VCF] scanning outcome GWAS for ",
          length(retained_rsids), " retained rsids...\n", sep = ""
        )
        out_exact <- stream_vcf_rsids(
          a$outcome_file,
          target_rsids = retained_rsids
        )
        saveRDS(out_exact, outcome_cache, compress = TRUE)
        liye_write_cache_signature(outcome_cache, outcome_signature)
      }

      found_rsids <- unique(out_exact$SNP)
      missing_outcome_rsids <- setdiff(retained_rsids, found_rsids)

      write.csv(
        data.frame(SNP = missing_outcome_rsids),
        file.path(analysis_dir, "03_missing_outcome_rsids.csv"),
        row.names = FALSE
      )
      write.csv(
        as.data.frame(out_exact),
        file.path(analysis_dir, "03_outcome_exact_matches.csv"),
        row.names = FALSE
      )

      common_rsids <- intersect(exp_clumped$SNP, out_exact$SNP)
      exp_common <- exp_clumped[SNP %in% common_rsids]
      out_common <- out_exact[SNP %in% common_rsids]

      if (length(common_rsids) == 0L) {
        stop("No exact candidate rsids are shared by exposure and outcome GWAS.")
      }

      # Stage 4: TwoSampleMR conversion and harmonisation
      exp_tsmr <- to_tsmr(
        exp_common, "exposure", a$exposure_trait, a$exposure_id
      )
      out_tsmr <- to_tsmr(
        out_common, "outcome", a$outcome_trait, a$outcome_id
      )

      harm_full <- TwoSampleMR::harmonise_data(
        exposure_dat = exp_tsmr,
        outcome_dat = out_tsmr,
        action = harmonise_action
      )
      write.csv(
        harm_full,
        file.path(analysis_dir, "04_harmonised_full.csv"),
        row.names = FALSE
      )

      harm <- clean_harmonised(harm_full)
      if (nrow(harm) == 0L) {
        stop("No SNPs remain after harmonisation.")
      }
      saveRDS(harm, file.path(cache_dir, "04_harmonised_keep.rds"))
      write.csv(
        harm,
        file.path(analysis_dir, "04_harmonised_keep.csv"),
        row.names = FALSE
      )

      # Stage 5: authors' Focusing implementation
      focus_cache <- file.path(cache_dir, "05_focusing_bundle.rds")
      focus_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "focusing_v3",
        focused_main_md5 = observed_focused_md5,
        analysis_id = a$analysis_id,
        harmonised = harm[, c(
          "SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome"
        ), drop = FALSE],
        focus_grid = liye_focus_grid(),
        median_Nbs = median_Nbs,
        confidence_level = confidence_level,
        seed_base = LIYE_SEED_BASE
      ))
      if (liye_cache_valid(focus_cache, focus_signature) && !force_rerun_focusing) {
        cat("[CACHE] Focusing results (signature matched)\n")
        bundle <- readRDS(focus_cache)
      } else {
        rr <- list()
        ff <- list()
        kk <- 1L

        focus_grid <- liye_focus_grid()

        for (gg in seq_len(nrow(focus_grid))) {
          method <- focus_grid$method[gg]
          tau_f <- focus_grid$tau_f[gg]
          seed_now <- liye_focus_seed(ii, tau_f, method)
          z <- run_focusing(harm, a, tau_f, method, seed_now)
          rr[[kk]] <- z$result
          key <- paste0(
            ifelse(method == "Focused IVW", "FoIVW", "FoMedian"),
            "_tauf_", gsub("\\.", "p", format(tau_f, trim = TRUE))
          )
          ff[[key]] <- z$focused
          write.csv(
            z$focused,
            file.path(analysis_dir, paste0("05_focused_snps_", key, ".csv")),
            row.names = FALSE
          )
          kk <- kk + 1L
        }

        bundle <- list(
          results = do.call(rbind, rr),
          focused_sets = ff
        )
        saveRDS(bundle, focus_cache)
        liye_write_cache_signature(focus_cache, focus_signature)
      }

      res <- bundle$results
      write.csv(
        res,
        file.path(analysis_dir, "REALDATA_focusing_results.csv"),
        row.names = FALSE
      )

      mr_keep_n <- if ("mr_keep" %in% names(harm_full)) {
        sum(harm_full$mr_keep %in% TRUE, na.rm = TRUE)
      } else NA_integer_

      diag <- data.frame(
        pair_id = a$pair_id,
        analysis_id = a$analysis_id,
        exposure_trait = a$exposure_trait,
        outcome_trait = a$outcome_trait,
        exposure_id = a$exposure_id,
        outcome_id = a$outcome_id,
        exposure_vcf = a$exposure_file,
        outcome_vcf = a$outcome_file,
        rough_screen_p = rough_screen_p,
        rough_screen_n = nrow(rough),
        index_eligible_p = clump_index_p,
        index_eligible_n = index_eligible_n,
        local_bfile = eur_bfile,
        clump_r2 = clump_r2,
        clump_kb = clump_kb,
        clumped_candidate_n = length(retained_rsids),
        exact_outcome_match_n = length(common_rsids),
        missing_outcome_rsid_n = length(missing_outcome_rsids),
        harmonised_full_n = nrow(harm_full),
        harmonised_mr_keep_n = mr_keep_n,
        harmonised_final_n = nrow(harm),
        stringsAsFactors = FALSE
      )
      write.csv(
        diag,
        file.path(analysis_dir, "REALDATA_preprocessing_diagnostics.csv"),
        row.names = FALSE
      )

      list(results = res, diagnostics = diag)
    },
    error = function(e) {
      err_this <<- conditionMessage(e)
      NULL
    }
  )

  if (is.null(one_analysis)) {
    er <- data.frame(
      pair_id = a$pair_id,
      analysis_id = a$analysis_id,
      exposure_id = a$exposure_id,
      outcome_id = a$outcome_id,
      error = err_this,
      stringsAsFactors = FALSE
    )
    all_errors[[a$analysis_id]] <- er
    write.csv(er, file.path(analysis_dir, "ERROR.csv"), row.names = FALSE)
    cat("\n*** ", a$analysis_id, " DID NOT COMPLETE ***\n", sep = "")
    cat(err_this, "\n")
    cat("Keep all cache files and rerun this same script after fixing the issue.\n")

    if (isTRUE(stop_on_analysis_error)) {
      stop(
        "Formal run stopped after the first directional error: ",
        a$analysis_id,
        "\nCompleted caches are preserved.",
        call. = FALSE
      )
    }
  } else {
    all_results[[a$analysis_id]] <- one_analysis$results
    all_diag[[a$analysis_id]] <- one_analysis$diagnostics

    cat("\nResults for ", a$analysis_id, ":\n", sep = "")
    print(
      one_analysis$results[
        ,
        c(
          "method", "tau_f", "candidate_p", "strong_exp_n",
          "focused_n", "pval_display", "reject_5pct",
          "small_focused_rule_trigger"
        ),
        drop = FALSE
      ],
      row.names = FALSE
    )
  }
}

# ------------------------------------------------------------
# 7. Combined outputs
# ------------------------------------------------------------

if (length(all_results) > 0L) {
  allres <- do.call(rbind, all_results)
  rownames(allres) <- NULL
  allres <- allres[
    order(
      match(allres$analysis_id, ANALYSIS_MANIFEST$analysis_id),
      allres$tau_f, allres$method
    ),
    ,
    drop = FALSE
  ]
  write.csv(
    allres,
    file.path(out_root, "REALDATA_LiYe_all_results.csv"),
    row.names = FALSE
  )
  paper_keep <- allres[
    (allres$method == "Focused IVW" & allres$tau_f %in% fivw_tau_values) |
      (allres$method == "Focused Median" & allres$tau_f %in% fmed_tau_values),
    c(
      "pair_id", "analysis_id", "exposure_trait", "outcome_trait",
      "method", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
      "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
      "pval", "pval_display", "reject_5pct",
      "small_focused_rule_trigger", "published_logp_rule_trigger",
      "released_ivw_sd_recomputed", "released_ivw_pval_stable",
      "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs",
      "median_bootstrap_N", "median_bootstrap_seed"
    ),
    drop = FALSE
  ]
  paper_keep$spec_id <- ifelse(
    paper_keep$method == "Focused IVW" & abs(paper_keep$tau_f - 1.2) < 1e-12,
    "FoIVW_tau1.2",
    ifelse(
      paper_keep$method == "Focused IVW" & abs(paper_keep$tau_f - 1.5) < 1e-12,
      "FoIVW_tau1.5",
      "FoMedian_tau1.5"
    )
  )
  paper_keep$analysis_order <- match(paper_keep$analysis_id, ANALYSIS_MANIFEST$analysis_id)
  paper_keep$spec_order <- match(
    paper_keep$spec_id,
    c("FoIVW_tau1.2", "FoIVW_tau1.5", "FoMedian_tau1.5")
  )
  paper_keep <- paper_keep[
    order(paper_keep$analysis_order, paper_keep$spec_order),
    , drop = FALSE
  ]
  write.csv(
    paper_keep,
    file.path(out_root, "REALDATA_LiYe_exact_for_paper_and_audit.csv"),
    row.names = FALSE
  )
  write.csv(
    allres[allres$tau_f == 1.2, , drop = FALSE],
    file.path(out_root, "REALDATA_LiYe_tau12_results.csv"),
    row.names = FALSE
  )
  write.csv(
    allres[allres$tau_f == 1.5, , drop = FALSE],
    file.path(out_root, "REALDATA_LiYe_tau15_results.csv"),
    row.names = FALSE
  )
}

if (length(all_diag) > 0L) {
  alld <- do.call(rbind, all_diag)
  rownames(alld) <- NULL
  alld <- alld[
    order(match(alld$analysis_id, ANALYSIS_MANIFEST$analysis_id)),
    ,
    drop = FALSE
  ]
  write.csv(
    alld,
    file.path(out_root, "REALDATA_LiYe_preprocessing_diagnostics.csv"),
    row.names = FALSE
  )
}

if (length(all_errors) > 0L) {
  alle <- do.call(rbind, all_errors)
  rownames(alle) <- NULL
  write.csv(
    alle,
    file.path(out_root, "REALDATA_LiYe_errors.csv"),
    row.names = FALSE
  )
}

# ------------------------------------------------------------
# 8. Provenance
# ------------------------------------------------------------

provenance <- c(
  "Li--Ye Focusing real-data EXACT-SNP sensitivity -- local GWAS-VCF + local 1KG EUR",
  paste0("Run date: ", Sys.Date()),
  "",
  "Association source:",
  paste0("  raw_dir = ", raw_dir),
  "  Six complete local OpenGWAS GWAS-VCF .vcf.gz files.",
  "  Each actual local VCF header was verified to declare FORMAT/LP = -log10(p).",
  "  No OpenGWAS API association query is used.",
  "",
  "LD clumping:",
  paste0("  EUR bfile = ", eur_bfile),
  paste0("  PLINK = ", plink_bin),
  paste0("  rough exposure screen p < ", rough_screen_p),
  paste0("  PLINK clump p1 = ", clump_index_p),
  paste0("  PLINK clump r2 = ", clump_r2),
  paste0("  PLINK clump kb = ", clump_kb),
  "  The p<0.05 rough screen is implemented and audited exactly.",
  "  PLINK receives only p<=1e-5 index-eligible SNPs; this is index-set equivalent",
  "  and avoids passing p>p1 variants which cannot become retained index SNPs.",
  "",
  "Outcome extraction:",
  "  Exact rsID lookup in the complete local outcome GWAS-VCF.",
  "  Missing exact outcome rsids are recorded; no undocumented proxy rule is introduced.",
  paste0("  Outcome lookup chunk size = ", outcome_lookup_chunk_size),
  "  Exact-rsid lookup uses base vectorised match(); this changes no statistical rule.",
  "  rsIDs are resolved from VCF column 3, INFO/RSID, or FORMAT/ID.",
  paste0("  TwoSampleMR harmonise action = ", harmonise_action),
  "",
  "Focusing:",
  paste0("  Current focusing.R module MD5 = ", observed_focused_md5),
  "  Authors' functions sourced unchanged.",
  "  Released <=2 focused-set automatic rejection retained.",
  "  Released x1.2 finite-sample adjustments retained.",
  "  Published Algorithm-1 Fo-IVW result is also recorded as a diagnostic only.",
  "  The released implementation remains the reported implementation.",
  paste0("  Focused Median Nbs = ", median_Nbs),
  "  Reported grid: Focused IVW tau_f = 1.2 and 1.5; Focused Median tau_f = 1.5.",
  "",
  "Software:",
  paste0("  R: ", R.version.string),
  paste0("  data.table: ", as.character(utils::packageVersion("data.table"))),
  paste0("  TwoSampleMR: ", as.character(utils::packageVersion("TwoSampleMR"))),
  paste0("  ieugwasr: ", as.character(utils::packageVersion("ieugwasr")))
)
writeLines(provenance, file.path(out_root, "implementation_provenance.txt"))
capture.output(sessionInfo(), file = file.path(out_root, "sessionInfo.txt"))

cat("\n============================================================\n")
cat("LOCAL REAL-DATA LI--YE EXACT-SNP RUN FINISHED\n")
cat("Output folder:\n", out_root, "\n", sep = "")
if (length(all_errors) == 0L) {
  cat("All 6 directional analyses completed successfully.\n")
} else {
  cat(length(all_errors), " direction(s) did not complete.\n")
  cat("Do NOT delete caches. Review REALDATA_LiYe_errors.csv and rerun.\n")
}
cat("============================================================\n")
  }, envir = envir)
}

liye_proxy <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Li--Ye real-data comparison:
# PROXY-ENABLED PRIMARY analysis, all 6 directions
#
# Purpose
# -------
# This script does NOT redo the expensive local VCF p<0.05 scans
# and does NOT redo PLINK clumping.
#
# It starts from the six already-finalized 02_exposure_clumped.csv
# panels and re-extracts outcome associations through the official
# TwoSampleMR::extract_outcome_data() workflow with its documented
# proxy defaults made EXPLICIT:
#
#   proxies       = TRUE
#   rsq           = 0.8
#   align_alleles = 1
#   palindromes   = 1
#   maf_threshold = 0.3
#
# It then applies the SAME:
#   harmonise_data(action = 2)
#   Li--Ye functions in focusing.R
#   Focused IVW tau_f = 1.2 and 1.5
#   Focused Median tau_f = 1.5, Nbs = 10000
#   seeds used in the exact-match analysis
#
# The exact-match analysis is never overwritten.
#
# IMPORTANT
# ---------
# OpenGWAS currently requires a valid JWT for association queries.
# Put OPENGWAS_JWT=<token> in .Renviron and restart R.
# Do not commit or publish authentication tokens.
#
# HTTP 401 = authentication/JWT problem. HTTP 429 = allowance/rate-limit.
# Authentication failures stop the analysis without retrying and preserve caches.
# ============================================================

options(stringsAsFactors = FALSE)

LIYE_CODE_DIR <- getwd()
liye_config()

# ------------------------------------------------------------
# 0. Paths and fixed analysis settings
# ------------------------------------------------------------

li_ye_repo_dir <- LIYE_CODE_DIR

# Exact-SNP sensitivity output directory produced by the companion runner.
exact_root <- LIYE_EXACT_ROOT

# Proxy-enabled primary results are kept completely separate from exact-SNP baseline.
proxy_root <- LIYE_PROXY_ROOT

focused_main <- LIYE_FOCUSED_MAIN

fivw_tau_values <- LIYE_FIVW_TAU
fmed_tau_values <- LIYE_FMED_TAU
median_Nbs <- LIYE_MEDIAN_NBS
confidence_level <- LIYE_CONFIDENCE_LEVEL
harmonise_action <- LIYE_HARMONISE_ACTION

# Explicit TwoSampleMR documented proxy defaults.
proxy_rsq <- LIYE_PROXY_R2
proxy_align_alleles <- LIYE_PROXY_ALIGN_ALLELES
proxy_palindromes <- LIYE_PROXY_PALINDROMES
proxy_maf_threshold <- LIYE_PROXY_MAF_THRESHOLD
api_splitsize <- LIYE_API_SPLITSIZE
api_proxy_splitsize <- LIYE_API_PROXY_SPLITSIZE

# Formal run: stop at first directional error.
stop_on_analysis_error <- TRUE

# Set TRUE to re-query a direction
# whose API outcome extraction was already cached successfully.
force_api_reextract <- FALSE

# Set TRUE to rerun focusing after
# a successful harmonisation cache already exists.
force_rerun_focusing <- TRUE

dir.create(proxy_root, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Required packages and authors' code
# ------------------------------------------------------------

required_packages <- c("TwoSampleMR", "ieugwasr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Install required package(s) first: ",
    paste(missing_packages, collapse = ", ")
  )
}

if (!file.exists(file.path(.project_dir, "focusing.R"))) {
  stop("Cannot find focusing.R at: ", focused_main)
}

observed_focused_md5 <- code_checksum("focusing.R")


if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function")) {
  stop(
    "Expected Focused.ivw.test / Focused.med.test were not found ",
    "in focusing.R."
  )
}

# ------------------------------------------------------------
# 2. Six-direction manifest
# ------------------------------------------------------------

ANALYSIS_MANIFEST <- LIYE_ANALYSIS_MANIFEST

write.csv(
  ANALYSIS_MANIFEST,
  file.path(proxy_root, "PROXY_analysis_manifest.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. Validate exact-run inputs
# ------------------------------------------------------------

exact_results_file <- file.path(exact_root, "REALDATA_LiYe_all_results.csv")
exact_diag_file <- file.path(
  exact_root,
  "REALDATA_LiYe_preprocessing_diagnostics.csv"
)

if (!file.exists(exact_results_file)) {
  stop("Cannot find exact-match result file: ", exact_results_file)
}
if (!file.exists(exact_diag_file)) {
  stop("Cannot find exact-match diagnostic file: ", exact_diag_file)
}

exact_results <- read.csv(exact_results_file, check.names = FALSE)
exact_diag <- read.csv(exact_diag_file, check.names = FALSE)

required_exact_ids <- ANALYSIS_MANIFEST$analysis_id
if (!all(required_exact_ids %in% unique(exact_results$analysis_id))) {
  stop("Exact result file is missing one or more of the six directions.")
}
if (!all(required_exact_ids %in% unique(exact_diag$analysis_id))) {
  stop("Exact diagnostic file is missing one or more of the six directions.")
}

# Locate and validate six finalized clumped exposure files.
ANALYSIS_MANIFEST$clumped_file <- file.path(
  exact_root,
  ANALYSIS_MANIFEST$analysis_id,
  "02_exposure_clumped.csv"
)

missing_clumped <- ANALYSIS_MANIFEST$clumped_file[
  !file.exists(ANALYSIS_MANIFEST$clumped_file)
]
if (length(missing_clumped) > 0L) {
  stop(
    "Missing finalized clumped exposure file(s):\n",
    paste(missing_clumped, collapse = "\n")
  )
}

# ------------------------------------------------------------
# 4. JWT/API preflight
# ------------------------------------------------------------

get_live_jwt <- function(check_user = TRUE) {
  jwt_now <- ieugwasr::get_opengwas_jwt()

  if (is.null(jwt_now) || length(jwt_now) != 1L ||
      is.na(jwt_now) || !nzchar(trimws(jwt_now))) {
    stop(
      "No OpenGWAS JWT was found.\n",
      "Add OPENGWAS_JWT=<your token> to .Renviron, restart R, and rerun.\n",
      "Do NOT paste the JWT into this script and do NOT share it."
    )
  }

  if (isTRUE(check_user)) {
    usr <- tryCatch(
      ieugwasr::user(opengwas_jwt = jwt_now),
      error = function(e) e
    )

    if (inherits(usr, "error")) {
      msg <- conditionMessage(usr)
      if (grepl("401|Unauthorized", msg, ignore.case = TRUE)) {
        stop(
          "OpenGWAS rejected the current JWT with HTTP 401.\n",
          "This is an authentication failure, not a statistical-analysis failure.\n",
          "Generate a fresh token at the OpenGWAS account page, replace ",
          "OPENGWAS_JWT in .Renviron, restart R, and rerun this script.\n",
          "Completed proxy caches will be reused automatically."
        )
      }
      stop("OpenGWAS /user authentication check failed:\n", msg)
    }
  }

  jwt_now
}

cat("Checking current OpenGWAS JWT...\n")
jwt_start <- get_live_jwt(check_user = TRUE)
cat("OpenGWAS JWT /user check passed.\n")

api_info <- tryCatch(
  ieugwasr::gwasinfo(
    id = unique(ANALYSIS_MANIFEST$outcome_id),
    opengwas_jwt = jwt_start
  ),
  error = function(e) e
)

if (inherits(api_info, "error")) {
  stop(
    "OpenGWAS GWAS-metadata preflight failed:\n",
    conditionMessage(api_info)
  )
}

if (!is.data.frame(api_info) || nrow(api_info) == 0L) {
  stop("OpenGWAS preflight returned no GWAS metadata.")
}

write.csv(
  api_info,
  file.path(proxy_root, "PROXY_OpenGWAS_outcome_metadata.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Formatting / harmonisation / Focusing helpers
# ------------------------------------------------------------

format_exposure_clumped <- function(clumped, trait, gwas_id) {
  required <- c(
    "SNP", "beta", "se", "effect_allele", "other_allele",
    "eaf", "pval", "chr", "pos"
  )
  miss <- setdiff(required, names(clumped))
  if (length(miss) > 0L) {
    stop(
      "Clumped exposure file is missing column(s): ",
      paste(miss, collapse = ", ")
    )
  }

  d <- clumped
  d$trait_name <- trait

  # Optional sample-size fields in these OpenGWAS-derived clumped files
  # are often entirely NA. read.csv() can then infer logical type, which makes
  # TwoSampleMR warn that the columns are non-numeric. Coerce explicitly.
  if (!"samplesize" %in% names(d)) d$samplesize <- NA_real_
  if (!"ncase" %in% names(d)) d$ncase <- NA_real_
  d$samplesize <- suppressWarnings(as.numeric(d$samplesize))
  d$ncase <- suppressWarnings(as.numeric(d$ncase))

  out <- TwoSampleMR::format_data(
    d,
    type = "exposure",
    phenotype_col = "trait_name",
    snp_col = "SNP",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col = "other_allele",
    eaf_col = "eaf",
    pval_col = "pval",
    chr_col = "chr",
    pos_col = "pos",
    samplesize_col = "samplesize"
  )

  out$id.exposure <- gwas_id
  out$exposure <- trait

  out
}

clean_harmonised <- function(dat) {
  if (!is.data.frame(dat) || nrow(dat) == 0L) return(dat)

  keep <- rep(TRUE, nrow(dat))
  if ("mr_keep" %in% names(dat)) {
    keep <- keep & (dat$mr_keep %in% TRUE)
  }

  keep <- keep &
    is.finite(dat$beta.exposure) &
    is.finite(dat$se.exposure) & dat$se.exposure > 0 &
    is.finite(dat$beta.outcome) &
    is.finite(dat$se.outcome) & dat$se.outcome > 0 &
    !is.na(dat$SNP) & nzchar(dat$SNP)

  out <- dat[keep, , drop = FALSE]
  if (anyDuplicated(out$SNP)) {
    out <- out[!duplicated(out$SNP), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

proxy_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  z <- tolower(trimws(as.character(x)))
  !is.na(z) & z %in% c("true", "t", "1", "yes", "y")
}

pval_display <- function(p, method, auto_reject) {
  if (is.na(p)) return(NA_character_)
  if (isTRUE(auto_reject) && p == 0) {
    return("0 (released <=2 rule)")
  }
  if (method == "Focused Median" && p == 0) {
    return(paste0("0 (released code; 0/", median_Nbs, " bootstrap exceedances)"))
  }
  format(p, digits = 6, scientific = TRUE)
}

run_focusing <- function(dat, a, tau_f, method, seed_now) {
  p <- nrow(dat)
  if (p == 0L) stop("No harmonised candidate SNPs.")

  tau_s <- qnorm(1 - 1 / p)

  strong_n <- sum(
    abs(dat$beta.exposure) / dat$se.exposure >= tau_s,
    na.rm = TRUE
  )

  fit <- tryCatch(
    {
      if (method == "Focused IVW") {
        Focused.ivw.test(
          beta.out = dat$beta.outcome,
          beta.exp = dat$beta.exposure,
          se.out = dat$se.outcome,
          se.exp = dat$se.exposure,
          tau.f = tau_f,
          tau.s = tau_s,
          alpha = confidence_level
        )
      } else {
        set.seed(seed_now)
        Focused.med.test(
          beta.out = dat$beta.outcome,
          beta.exp = dat$beta.exposure,
          se.out = dat$se.outcome,
          se.exp = dat$se.exposure,
          tau.f = tau_f,
          tau.s = tau_s,
          alpha = confidence_level,
          Nbs = median_Nbs
        )
      }
    },
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(list(
      result = data.frame(
        pair_id = a$pair_id,
        analysis_id = a$analysis_id,
        exposure_trait = a$exposure_trait,
        outcome_trait = a$outcome_trait,
        exposure_id = a$exposure_id,
        outcome_id = a$outcome_id,
        method = method,
        tau_f = tau_f,
        tau_s = tau_s,
        candidate_p = p,
        strong_exp_n = strong_n,
        focused_n = NA_integer_,
        small_focused_rule_trigger = NA,
        published_logp_rule_trigger = NA,
        released_ivw_sd_recomputed = NA_real_,
        released_ivw_pval_stable = NA_real_,
        published_ivw_pval_same_set = NA_real_,
        published_ivw_reject_same_set = NA,
        released_vs_published_ivw_reject_differs = NA,
        statistic = NA_real_,
        rejection_region_lower = NA_real_,
        rejection_region_upper = NA_real_,
        pval = NA_real_,
        pval_display = NA_character_,
        reject_5pct = NA,
        median_bootstrap_N = if (method == "Focused Median") median_Nbs else NA_integer_,
        median_bootstrap_seed = if (method == "Focused Median") seed_now else NA_integer_,
        focusing_error = conditionMessage(fit),
        stringsAsFactors = FALSE
      ),
      focused = dat[FALSE, , drop = FALSE]
    ))
  }

  Vtau <- fit$Vtau
  nf <- length(Vtau)
  auto <- nf <= 2L

  stat <- NA_real_
  if (method == "Focused IVW" && !is.null(fit$IVW.focus)) {
    stat <- as.numeric(fit$IVW.focus)
  }
  if (method == "Focused Median" && !is.null(fit$Med.focus)) {
    stat <- as.numeric(fit$Med.focus)
  }

  rej_region <- c(NA_real_, NA_real_)
  if (!is.null(fit$rej.region) && length(fit$rej.region) >= 2L) {
    rej_region <- as.numeric(fit$rej.region[1:2])
  }

  pp <- if (!is.null(fit$pval)) as.numeric(fit$pval) else NA_real_
  released_reject <- if (!is.null(fit$rej)) isTRUE(fit$rej) else NA

  # Diagnostic only: the published Algorithm 1 differs from the released
  # Focused-main.R for Focused IVW. The paper directly rejects when
  # |F| <= log(p), and its displayed asymptotic SD does not include the
  # released code's empirical x1.2 multiplier. The reference
  # implementation is used as PRIMARY; the literal paper-algorithm result
  # is also recorded on the same focused set to document the discrepancy.
  released_ivw_sd <- NA_real_
  released_ivw_p_stable <- NA_real_
  published_ivw_p <- NA_real_
  published_ivw_reject <- NA
  if (method == "Focused IVW") {
    if (nf > 0L) {
      wts0_released <- (dat$beta.exposure[Vtau] / dat$se.outcome[Vtau])^2
      Vtrunc_released <- 1 - 2 * tau_f * dnorm(tau_f) /
        (pnorm(tau_f) - pnorm(-tau_f))
      released_ivw_sd <- sqrt(Vtrunc_released) / sqrt(sum(wts0_released)) * 1.2
      if (is.finite(stat) && is.finite(released_ivw_sd) && released_ivw_sd > 0) {
        released_ivw_p_stable <- 2 * pnorm(-abs(stat) / released_ivw_sd)
      }
    }

    if (nf <= log(p)) {
      published_ivw_p <- 0
      published_ivw_reject <- TRUE
    } else if (nf > 0L) {
      wts0_paper <- (dat$beta.exposure[Vtau] / dat$se.outcome[Vtau])^2
      Vtrunc_paper <- 1 - 2 * tau_f * dnorm(tau_f) /
        (pnorm(tau_f) - pnorm(-tau_f))
      sd_paper <- sqrt(Vtrunc_paper) / sqrt(sum(wts0_paper))
      if (is.finite(stat) && is.finite(sd_paper) && sd_paper > 0) {
        published_ivw_p <- 2 * pnorm(-abs(stat) / sd_paper)
        published_ivw_reject <- published_ivw_p <= (1 - confidence_level)
      }
    }
  }

  list(
    result = data.frame(
      pair_id = a$pair_id,
      analysis_id = a$analysis_id,
      exposure_trait = a$exposure_trait,
      outcome_trait = a$outcome_trait,
      exposure_id = a$exposure_id,
      outcome_id = a$outcome_id,
      method = method,
      tau_f = tau_f,
      tau_s = tau_s,
      candidate_p = p,
      strong_exp_n = strong_n,
      focused_n = nf,
      small_focused_rule_trigger = auto,
      published_logp_rule_trigger = (nf <= log(p)),
      released_ivw_sd_recomputed = released_ivw_sd,
      released_ivw_pval_stable = released_ivw_p_stable,
      published_ivw_pval_same_set = published_ivw_p,
      published_ivw_reject_same_set = published_ivw_reject,
      released_vs_published_ivw_reject_differs = if (
        method == "Focused IVW" && !is.na(released_reject) && !is.na(published_ivw_reject)
      ) released_reject != published_ivw_reject else NA,
      statistic = stat,
      rejection_region_lower = rej_region[1],
      rejection_region_upper = rej_region[2],
      pval = pp,
      pval_display = pval_display(pp, method, auto),
      reject_5pct = released_reject,
      median_bootstrap_N = if (method == "Focused Median") median_Nbs else NA_integer_,
      median_bootstrap_seed = if (method == "Focused Median") seed_now else NA_integer_,
      focusing_error = NA_character_,
      stringsAsFactors = FALSE
    ),
    focused = if (nf > 0L) {
      dat[Vtau, , drop = FALSE]
    } else {
      dat[FALSE, , drop = FALSE]
    }
  )
}

# Each direction uses a guarded API call without automatic retry on 429/auth errors.
extract_outcome_with_proxies <- function(snps, outcome_id, jwt_now) {
  TwoSampleMR::extract_outcome_data(
    snps = snps,
    outcomes = outcome_id,
    proxies = TRUE,
    rsq = proxy_rsq,
    align_alleles = proxy_align_alleles,
    palindromes = proxy_palindromes,
    maf_threshold = proxy_maf_threshold,
    opengwas_jwt = jwt_now,
    splitsize = api_splitsize,
    proxy_splitsize = api_proxy_splitsize
  )
}

# ------------------------------------------------------------
# 6. Run all six directions
# ------------------------------------------------------------

all_results <- list()
all_diag <- list()
all_errors <- list()

for (ii in seq_len(nrow(ANALYSIS_MANIFEST))) {
  a <- ANALYSIS_MANIFEST[ii, , drop = FALSE]

  cat("\n============================================================\n")
  cat("[", ii, "/6] ", a$analysis_id, "\n", sep = "")
  cat("Exposure: ", a$exposure_trait, " (", a$exposure_id, ")\n", sep = "")
  cat("Outcome:  ", a$outcome_trait, " (", a$outcome_id, ")\n", sep = "")
  cat("Proxy sensitivity: r2 >= ", proxy_rsq, "\n", sep = "")
  cat("============================================================\n")

  analysis_dir <- file.path(proxy_root, a$analysis_id)
  cache_dir <- file.path(analysis_dir, "cache")
  dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  # Remove stale Fo-Median tau_f=1.2 output; this specification is not run.
  obsolete_fmed12 <- file.path(analysis_dir, "05_focused_snps_FoMedian_tauf_1p2.csv")
  if (file.exists(obsolete_fmed12)) unlink(obsolete_fmed12)

  err_this <- NULL

  tryCatch(
    {
      # ------------------------------------------------------
      # A. Read FINAL clumped panel from exact analysis
      # ------------------------------------------------------
      clumped <- read.csv(
        a$clumped_file,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )

      if (nrow(clumped) == 0L) {
        stop("Final clumped exposure file is empty.")
      }
      if (anyDuplicated(clumped$SNP)) {
        stop("Duplicate SNPs found in final clumped exposure file.")
      }

      write.csv(
        clumped,
        file.path(analysis_dir, "01_exposure_clumped_input.csv"),
        row.names = FALSE
      )

      exp_dat <- format_exposure_clumped(
        clumped,
        a$exposure_trait,
        a$exposure_id
      )

      requested_snps <- unique(exp_dat$SNP)

      # ------------------------------------------------------
      # B. Official TwoSampleMR outcome extraction + proxies
      # ------------------------------------------------------
      api_cache <- file.path(cache_dir, "02_outcome_api_proxy.rds")
      api_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "proxy_outcome_api_v3",
        analysis_id = a$analysis_id,
        outcome_id = a$outcome_id,
        requested_snps = sort(requested_snps),
        proxy_rsq = proxy_rsq,
        proxy_align_alleles = proxy_align_alleles,
        proxy_palindromes = proxy_palindromes,
        proxy_maf_threshold = proxy_maf_threshold,
        api_splitsize = api_splitsize,
        api_proxy_splitsize = api_proxy_splitsize,
        TwoSampleMR_version = as.character(utils::packageVersion("TwoSampleMR")),
        ieugwasr_version = as.character(utils::packageVersion("ieugwasr"))
      ))

      if (liye_cache_valid(api_cache, api_signature) && !force_api_reextract) {
        cat("[CACHE] API outcome extraction with proxies (signature matched)\n")
        out_dat <- readRDS(api_cache)
      } else {
        # Re-read and validate the JWT immediately before EACH protected
        # association query. This avoids carrying a token that has expired
        # during a long run.
        cat("[AUTH] validating current JWT before association query...\n")
        jwt_now <- get_live_jwt(check_user = TRUE)
        cat("[AUTH] JWT valid.\n")

        cat(
          "[OpenGWAS] extracting ", length(requested_snps),
          " target SNPs; proxies=TRUE, r2=", proxy_rsq, "...\n",
          sep = ""
        )

        out_dat <- tryCatch(
          extract_outcome_with_proxies(
            requested_snps,
            a$outcome_id,
            jwt_now
          ),
          error = function(e) {
            msg <- conditionMessage(e)
            if (grepl("401|Unauthorized", msg, ignore.case = TRUE)) {
              stop(
                "OpenGWAS returned HTTP 401 during association extraction.\n",
                "The JWT was rejected. This is not an allowance/rate-limit ",
                "error (OpenGWAS uses HTTP 429 for that).\n",
                "Generate a fresh OpenGWAS JWT, replace OPENGWAS_JWT in ",
                ".Renviron, restart R, and rerun. Completed caches are safe."
              )
            }
            stop(msg)
          }
        )

        if (is.null(out_dat) || !is.data.frame(out_dat) ||
            nrow(out_dat) == 0L) {
          stop("OpenGWAS returned no outcome associations.")
        }

        saveRDS(out_dat, api_cache)
        liye_write_cache_signature(api_cache, api_signature)
      }

      write.csv(
        out_dat,
        file.path(analysis_dir, "02_outcome_api_with_proxies_raw.csv"),
        row.names = FALSE
      )

      # Official TwoSampleMR output should retain target SNP IDs in SNP.
      # Do not silently remap unexpected IDs.
      unexpected_snp <- setdiff(unique(out_dat$SNP), requested_snps)
      if (length(unexpected_snp) > 0L) {
        writeLines(
          unexpected_snp,
          file.path(analysis_dir, "ERROR_unexpected_outcome_SNP_ids.txt")
        )
        stop(
          "Outcome extraction returned SNP IDs outside the requested target set. ",
          "Saved them for inspection; no manual remapping was attempted."
        )
      }

      # Proxy audit.
      if ("proxy.outcome" %in% names(out_dat)) {
        is_proxy <- proxy_flag(out_dat$proxy.outcome)
      } else {
        is_proxy <- rep(FALSE, nrow(out_dat))
      }

      target_returned <- unique(as.character(out_dat$SNP))
      direct_targets <- unique(as.character(out_dat$SNP[!is_proxy]))
      proxy_targets <- unique(as.character(out_dat$SNP[is_proxy]))
      remaining_missing <- setdiff(requested_snps, target_returned)

      proxy_map_cols <- intersect(
        c(
          "SNP", "proxy.outcome", "target_snp.outcome",
          "proxy_snp.outcome", "target_a1.outcome",
          "target_a2.outcome", "proxy_a1.outcome",
          "proxy_a2.outcome", "effect_allele.outcome",
          "other_allele.outcome", "beta.outcome",
          "se.outcome", "eaf.outcome", "pval.outcome",
          "id.outcome"
        ),
        names(out_dat)
      )

      write.csv(
        out_dat[, proxy_map_cols, drop = FALSE],
        file.path(analysis_dir, "03_proxy_mapping_audit.csv"),
        row.names = FALSE
      )

      write.csv(
        data.frame(SNP = remaining_missing),
        file.path(analysis_dir, "03_still_missing_after_proxy.csv"),
        row.names = FALSE
      )

      # ------------------------------------------------------
      # C. Same harmonisation as exact analysis
      # ------------------------------------------------------
      harm_full <- TwoSampleMR::harmonise_data(
        exposure_dat = exp_dat,
        outcome_dat = out_dat,
        action = harmonise_action
      )

      write.csv(
        harm_full,
        file.path(analysis_dir, "04_harmonised_full.csv"),
        row.names = FALSE
      )

      harm <- clean_harmonised(harm_full)

      if (nrow(harm) == 0L) {
        stop("No SNPs remained after harmonisation/finite-value checks.")
      }

      write.csv(
        harm,
        file.path(analysis_dir, "04_harmonised_keep.csv"),
        row.names = FALSE
      )

      # ------------------------------------------------------
      # D. Same authors' Focusing analysis
      # ------------------------------------------------------
      focus_cache <- file.path(cache_dir, "05_focusing_bundle.rds")
      focus_signature <- liye_hash_object(list(
        cache_schema = LIYE_CACHE_SCHEMA_VERSION,
        stage = "focusing_v3",
        focused_main_md5 = observed_focused_md5,
        analysis_id = a$analysis_id,
        harmonised = harm[, c(
          "SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome"
        ), drop = FALSE],
        focus_grid = liye_focus_grid(),
        median_Nbs = median_Nbs,
        confidence_level = confidence_level,
        seed_base = LIYE_SEED_BASE
      ))

      if (liye_cache_valid(focus_cache, focus_signature) && !force_rerun_focusing) {
        cat("[CACHE] Focusing results (signature matched)\n")
        bundle <- readRDS(focus_cache)
      } else {
        rr <- list()
        ff <- list()
        kk <- 1L

        focus_grid <- liye_focus_grid()

        for (gg in seq_len(nrow(focus_grid))) {
          method <- focus_grid$method[gg]
          tau_f <- focus_grid$tau_f[gg]

          # Same seed formula as the exact-SNP baseline so exact-vs-proxy
          # differences are not contaminated by bootstrap Monte Carlo noise.
          seed_now <- liye_focus_seed(ii, tau_f, method)

          z <- run_focusing(
            harm,
            a,
            tau_f,
            method,
            seed_now
          )

          rr[[kk]] <- z$result

          key <- paste0(
            ifelse(method == "Focused IVW", "FoIVW", "FoMedian"),
            "_tauf_",
            gsub("\\.", "p", format(tau_f, trim = TRUE))
          )

          ff[[key]] <- z$focused

          write.csv(
            z$focused,
            file.path(
              analysis_dir,
              paste0("05_focused_snps_", key, ".csv")
            ),
            row.names = FALSE
          )
          kk <- kk + 1L
        }

        bundle <- list(
          results = do.call(rbind, rr),
          focused_sets = ff
        )
        saveRDS(bundle, focus_cache)
        liye_write_cache_signature(focus_cache, focus_signature)
      }

      res <- bundle$results
      write.csv(
        res,
        file.path(analysis_dir, "PROXY_focusing_results.csv"),
        row.names = FALSE
      )

      # ------------------------------------------------------
      # E. Diagnostics relative to exact-only baseline
      # ------------------------------------------------------
      d0 <- exact_diag[
        exact_diag$analysis_id == a$analysis_id,
        ,
        drop = FALSE
      ]
      if (nrow(d0) != 1L) {
        stop("Could not resolve one exact diagnostic row for this direction.")
      }

      diag_row <- data.frame(
        pair_id = a$pair_id,
        analysis_id = a$analysis_id,
        exposure_trait = a$exposure_trait,
        outcome_trait = a$outcome_trait,
        exposure_id = a$exposure_id,
        outcome_id = a$outcome_id,

        clumped_target_n = length(requested_snps),

        exact_only_match_n = d0$exact_outcome_match_n,
        exact_only_missing_n = d0$missing_outcome_rsid_n,
        exact_only_harmonised_final_n = d0$harmonised_final_n,

        api_returned_target_n = length(target_returned),
        api_direct_target_n = length(direct_targets),
        api_proxy_target_n = length(proxy_targets),
        api_still_missing_n = length(remaining_missing),

        harmonised_full_n = nrow(harm_full),
        harmonised_final_n = nrow(harm),

        net_target_gain_vs_exact_match =
          length(target_returned) - d0$exact_outcome_match_n,

        net_final_gain_vs_exact_harmonised =
          nrow(harm) - d0$harmonised_final_n,

        proxy_rsq = proxy_rsq,
        proxy_align_alleles = proxy_align_alleles,
        proxy_palindromes = proxy_palindromes,
        proxy_maf_threshold = proxy_maf_threshold,
        harmonise_action = harmonise_action,
        stringsAsFactors = FALSE
      )

      write.csv(
        diag_row,
        file.path(analysis_dir, "PROXY_preprocessing_diagnostics.csv"),
        row.names = FALSE
      )

      all_results[[length(all_results) + 1L]] <- res
      all_diag[[length(all_diag) + 1L]] <- diag_row

      cat("\nProxy-sensitivity results for ", a$analysis_id, ":\n", sep = "")
      print(
        res[, c(
          "method", "tau_f", "candidate_p", "strong_exp_n",
          "focused_n", "pval_display", "reject_5pct",
          "small_focused_rule_trigger"
        )],
        row.names = FALSE
      )

      cat(
        "Outcome coverage: exact-only ",
        d0$exact_outcome_match_n, "/", length(requested_snps),
        " -> proxy-enabled ", length(target_returned), "/",
        length(requested_snps),
        " (", length(proxy_targets), " proxy targets)\n",
        sep = ""
      )
    },
    error = function(e) {
      err_this <<- conditionMessage(e)
    }
  )

  if (!is.null(err_this)) {
    err_row <- data.frame(
      analysis_id = a$analysis_id,
      error = err_this,
      stringsAsFactors = FALSE
    )
    all_errors[[length(all_errors) + 1L]] <- err_row

    write.csv(
      err_row,
      file.path(analysis_dir, "ERROR.csv"),
      row.names = FALSE
    )

    cat("\n*** ", a$analysis_id, " DID NOT COMPLETE ***\n", sep = "")
    cat(err_this, "\n")
    cat("Completed proxy caches are preserved.\n")

    if (isTRUE(stop_on_analysis_error)) {
      stop(
        "Proxy sensitivity stopped after the first directional error: ",
        a$analysis_id,
        call. = FALSE
      )
    }
  }
}

# ------------------------------------------------------------
# 7. Combined outputs and exact-vs-proxy comparison
# ------------------------------------------------------------

if (length(all_results) > 0L) {
  proxy_results <- do.call(rbind, all_results)
  rownames(proxy_results) <- NULL

  write.csv(
    proxy_results,
    file.path(proxy_root, "PROXY_REALDATA_LiYe_all_results.csv"),
    row.names = FALSE
  )
  paper_keep <- proxy_results[
    (proxy_results$method == "Focused IVW" & proxy_results$tau_f %in% fivw_tau_values) |
      (proxy_results$method == "Focused Median" & proxy_results$tau_f %in% fmed_tau_values),
    c(
      "pair_id", "analysis_id", "exposure_trait", "outcome_trait",
      "method", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
      "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
      "pval", "pval_display", "reject_5pct",
      "small_focused_rule_trigger", "published_logp_rule_trigger",
      "released_ivw_sd_recomputed", "released_ivw_pval_stable",
      "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs",
      "median_bootstrap_N", "median_bootstrap_seed"
    ),
    drop = FALSE
  ]
  paper_keep$spec_id <- ifelse(
    paper_keep$method == "Focused IVW" & abs(paper_keep$tau_f - 1.2) < 1e-12,
    "FoIVW_tau1.2",
    ifelse(
      paper_keep$method == "Focused IVW" & abs(paper_keep$tau_f - 1.5) < 1e-12,
      "FoIVW_tau1.5",
      "FoMedian_tau1.5"
    )
  )
  paper_keep$analysis_order <- match(paper_keep$analysis_id, ANALYSIS_MANIFEST$analysis_id)
  paper_keep$spec_order <- match(
    paper_keep$spec_id,
    c("FoIVW_tau1.2", "FoIVW_tau1.5", "FoMedian_tau1.5")
  )
  paper_keep <- paper_keep[
    order(paper_keep$analysis_order, paper_keep$spec_order),
    , drop = FALSE
  ]
  write.csv(
    paper_keep,
    file.path(proxy_root, "PROXY_REALDATA_LiYe_primary_for_paper_and_audit.csv"),
    row.names = FALSE
  )

  write.csv(
    proxy_results[proxy_results$tau_f == 1.2, , drop = FALSE],
    file.path(proxy_root, "PROXY_REALDATA_LiYe_tau12_results.csv"),
    row.names = FALSE
  )

  write.csv(
    proxy_results[proxy_results$tau_f == 1.5, , drop = FALSE],
    file.path(proxy_root, "PROXY_REALDATA_LiYe_tau15_results.csv"),
    row.names = FALSE
  )

  # Compact exact-vs-proxy result comparison.
  exact_keep <- exact_results[, c(
    "analysis_id", "method", "tau_f",
    "candidate_p", "focused_n", "pval",
    "pval_display", "reject_5pct"
  )]
  names(exact_keep)[4:8] <- paste0(
    "exact_",
    names(exact_keep)[4:8]
  )

  proxy_keep <- proxy_results[, c(
    "analysis_id", "method", "tau_f",
    "candidate_p", "focused_n", "pval",
    "pval_display", "reject_5pct"
  )]
  names(proxy_keep)[4:8] <- paste0(
    "proxy_",
    names(proxy_keep)[4:8]
  )

  comparison <- merge(
    exact_keep,
    proxy_keep,
    by = c("analysis_id", "method", "tau_f"),
    all = TRUE,
    sort = FALSE
  )

  comparison$rejection_changed <- with(
    comparison,
    !is.na(exact_reject_5pct) &
      !is.na(proxy_reject_5pct) &
      exact_reject_5pct != proxy_reject_5pct
  )

  write.csv(
    comparison,
    file.path(proxy_root, "PROXY_vs_EXACT_results.csv"),
    row.names = FALSE
  )
}

if (length(all_diag) > 0L) {
  proxy_diag <- do.call(rbind, all_diag)
  rownames(proxy_diag) <- NULL

  write.csv(
    proxy_diag,
    file.path(
      proxy_root,
      "PROXY_REALDATA_LiYe_preprocessing_diagnostics.csv"
    ),
    row.names = FALSE
  )
}

if (length(all_errors) > 0L) {
  write.csv(
    do.call(rbind, all_errors),
    file.path(proxy_root, "PROXY_REALDATA_LiYe_errors.csv"),
    row.names = FALSE
  )
}

# ------------------------------------------------------------
# 8. Provenance / software audit
# ------------------------------------------------------------

provenance <- c(
  "Li--Ye Focusing real-data comparison -- proxy-enabled PRIMARY analysis",
  paste0("Run date: ", Sys.Date()),
  "",
  "Scope:",
  "  Starts from finalized 02_exposure_clumped.csv files from the exact-SNP companion run.",
  "  Does NOT redo p<0.05 exposure scans.",
  "  Does NOT redo PLINK clumping.",
  "  Exact-match results are never overwritten.",
  "",
  "Outcome extraction:",
  "  TwoSampleMR::extract_outcome_data() through OpenGWAS API.",
  "  proxies = TRUE",
  paste0("  rsq = ", proxy_rsq),
  paste0("  align_alleles = ", proxy_align_alleles),
  paste0("  palindromes = ", proxy_palindromes),
  paste0("  maf_threshold = ", proxy_maf_threshold),
  paste0("  splitsize = ", api_splitsize),
  paste0("  proxy_splitsize = ", api_proxy_splitsize),
  "  JWT is read from the environment and is NEVER written to output.",
  "  JWT /user validity is rechecked immediately before each uncached association query.",
  "",
  "Harmonisation:",
  paste0("  TwoSampleMR harmonise action = ", harmonise_action),
  "",
  "Focusing:",
  paste0("  Current focusing.R module MD5 = ", observed_focused_md5),
  "  Authors' functions sourced unchanged.",
  "  Released <=2 focused-set automatic rejection retained.",
  "  Released x1.2 finite-sample adjustments retained.",
  "  Published Algorithm-1 Fo-IVW result is also recorded as a diagnostic only.",
  "  The released implementation remains the reported implementation.",
  paste0("  Focused Median Nbs = ", median_Nbs),
  "  Reported grid: Focused IVW tau_f = 1.2 and 1.5; Focused Median tau_f = 1.5.",
  "  Median bootstrap seeds are identical to the exact-SNP companion run.",
  "",
  "Software:",
  paste0("  R: ", R.version.string),
  paste0("  TwoSampleMR: ", as.character(utils::packageVersion("TwoSampleMR"))),
  paste0("  ieugwasr: ", as.character(utils::packageVersion("ieugwasr")))
)

writeLines(
  provenance,
  file.path(proxy_root, "PROXY_implementation_provenance.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(proxy_root, "PROXY_sessionInfo.txt")
)

cat("\n============================================================\n")
cat("Proxy-enabled PRIMARY Focusing analysis finished.\n")
cat("Output folder:\n", proxy_root, "\n", sep = "")
cat("Key files:\n")
cat("  PROXY_REALDATA_LiYe_all_results.csv\n")
cat("  PROXY_REALDATA_LiYe_preprocessing_diagnostics.csv\n")
cat("  PROXY_vs_EXACT_results.csv\n")
cat("============================================================\n")
  }, envir = envir)
}

liye_summary <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Li--Ye focusing real-data output assembly
# ============================================================
# This section assembles Li--Ye output tables without running other MR methods.
#
# Inputs:
#   01_exact_SNP_sensitivity/*
#   02_proxy_primary/*
#
# Outputs:
#   outputs/real_data/LiYe_realdata_final/00_FINAL_OUTPUTS_10000
# ============================================================

options(stringsAsFactors = FALSE)

liye_config()

manifest <- LIYE_ANALYSIS_MANIFEST
summary_root <- LIYE_SUMMARY_ROOT
dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)

exact_result_file <- file.path(
  LIYE_EXACT_ROOT, "REALDATA_LiYe_exact_for_paper_and_audit.csv"
)
exact_diag_file <- file.path(
  LIYE_EXACT_ROOT, "REALDATA_LiYe_preprocessing_diagnostics.csv"
)
proxy_result_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_REALDATA_LiYe_primary_for_paper_and_audit.csv"
)
proxy_diag_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_REALDATA_LiYe_preprocessing_diagnostics.csv"
)
comparison_file <- file.path(
  LIYE_PROXY_ROOT, "PROXY_vs_EXACT_results.csv"
)

required_files <- c(
  exact_result_file, exact_diag_file, proxy_result_file, proxy_diag_file,
  comparison_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Cannot build final Li--Ye outputs. Missing file(s):\n",
    paste(missing_files, collapse = "\n"),
    "\nRun 01_run_LiYe_exact_final.R and 02_run_LiYe_proxy_primary_final.R first."
  )
}

exact <- read.csv(exact_result_file, check.names = FALSE)
exact_diag <- read.csv(exact_diag_file, check.names = FALSE)
proxy <- read.csv(proxy_result_file, check.names = FALSE)
proxy_diag <- read.csv(proxy_diag_file, check.names = FALSE)
exact_proxy <- read.csv(comparison_file, check.names = FALSE)

expected_specs <- c("FoIVW_tau1.2", "FoIVW_tau1.5", "FoMedian_tau1.5")
expected_ids <- manifest$analysis_id

validate_result_table <- function(x, label) {
  req <- c(
    "analysis_id", "method", "tau_f", "tau_s", "candidate_p",
    "strong_exp_n", "focused_n", "statistic", "pval", "pval_display",
    "reject_5pct", "small_focused_rule_trigger",
    "published_logp_rule_trigger", "released_ivw_sd_recomputed",
    "released_ivw_pval_stable", "published_ivw_pval_same_set",
    "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs",
    "median_bootstrap_N", "median_bootstrap_seed", "spec_id"
  )
  miss <- setdiff(req, names(x))
  if (length(miss) > 0L) {
    stop(label, " is missing required column(s): ", paste(miss, collapse = ", "))
  }
  if (!all(expected_ids %in% unique(x$analysis_id))) {
    stop(label, " does not contain all six directional analyses.")
  }
  if (!all(expected_specs %in% unique(x$spec_id))) {
    stop(label, " does not contain all three reported Li--Ye specifications.")
  }
  key <- paste(x$analysis_id, x$spec_id, sep = "||")
  if (anyDuplicated(key)) stop(label, " contains duplicate analysis/spec rows.")
  expected_n <- length(expected_ids) * length(expected_specs)
  if (nrow(x) != expected_n) {
    stop(label, " should contain exactly ", expected_n, " rows; observed ", nrow(x), ".")
  }
  invisible(TRUE)
}

validate_result_table(exact, "Exact-SNP result table")
validate_result_table(proxy, "Proxy-primary result table")

# Add canonical pair/direction labels from the one authoritative manifest.
manifest_keep <- manifest[, c(
  "analysis_order", "pair_id", "pair", "analysis_id", "direction",
  "exposure_trait", "outcome_trait", "exposure_id", "outcome_id"
)]

attach_manifest <- function(x) {
  drop_dup <- intersect(
    c(
      "analysis_order", "pair_id", "pair", "direction", "exposure_trait",
      "outcome_trait", "exposure_id", "outcome_id"
    ),
    names(x)
  )
  if (length(drop_dup) > 0L) x[drop_dup] <- NULL
  y <- merge(manifest_keep, x, by = "analysis_id", all.x = TRUE, sort = FALSE)
  y <- y[order(y$analysis_order, match(y$spec_id, expected_specs)), , drop = FALSE]
  rownames(y) <- NULL
  y
}

primary_long <- attach_manifest(proxy)
exact_long <- attach_manifest(exact)

# Focused IVW computes 2*(1-pnorm(z)), which can underflow to zero.
# The numerically stable expression 2*pnorm(-|z|) uses the same statistic
# and the same 1.2-adjusted SD. Focused Median retains its bootstrap p-value.
primary_long$pval_for_reporting_numeric <- ifelse(
  primary_long$method == "Focused IVW" & is.finite(primary_long$released_ivw_pval_stable),
  primary_long$released_ivw_pval_stable,
  primary_long$pval
)
exact_long$pval_for_reporting_numeric <- ifelse(
  exact_long$method == "Focused IVW" & is.finite(exact_long$released_ivw_pval_stable),
  exact_long$released_ivw_pval_stable,
  exact_long$pval
)

primary_long$analysis_role <- "primary_proxy_enabled"
exact_long$analysis_role <- "sensitivity_exact_SNP_only"

write.csv(
  primary_long,
  file.path(summary_root, "LiYe_primary_results_long.csv"),
  row.names = FALSE
)
write.csv(
  exact_long,
  file.path(summary_root, "LiYe_exact_sensitivity_results_long.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Compact p-value table: six directions and three specifications
# ------------------------------------------------------------------
get_spec_value <- function(x, spec, field) {
  z <- x[x$spec_id == spec, c("analysis_id", field), drop = FALSE]
  names(z)[2] <- paste0(spec, "_", field)
  z
}

main_table <- manifest_keep
for (sp in expected_specs) {
  for (field in c(
    "pval", "pval_for_reporting_numeric", "pval_display", "reject_5pct", "focused_n"
  )) {
    main_table <- merge(
      main_table,
      get_spec_value(primary_long, sp, field),
      by = "analysis_id", all.x = TRUE, sort = FALSE
    )
  }
}
main_table <- main_table[order(main_table$analysis_order), , drop = FALSE]
rownames(main_table) <- NULL
write.csv(
  main_table,
  file.path(summary_root, "LiYe_MAIN_table_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Supplement-primary table with all useful test/audit fields.
# ------------------------------------------------------------------
supp_primary <- primary_long[, c(
  "analysis_order", "pair", "direction", "analysis_id",
  "method", "spec_id", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
  "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
  "pval", "pval_display", "reject_5pct", "median_bootstrap_N",
  "median_bootstrap_seed", "small_focused_rule_trigger",
  "published_logp_rule_trigger", "released_ivw_sd_recomputed",
  "released_ivw_pval_stable", "published_ivw_pval_same_set",
  "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs"
)]
write.csv(
  supp_primary,
  file.path(summary_root, "LiYe_SUPP_primary_results_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Exact-SNP sensitivity in the same compact format.
# ------------------------------------------------------------------
supp_exact <- exact_long[, c(
  "analysis_order", "pair", "direction", "analysis_id",
  "method", "spec_id", "tau_f", "tau_s", "candidate_p", "strong_exp_n",
  "focused_n", "statistic", "rejection_region_lower", "rejection_region_upper",
  "pval", "pval_display", "reject_5pct", "median_bootstrap_N",
  "median_bootstrap_seed", "small_focused_rule_trigger",
  "published_logp_rule_trigger", "released_ivw_sd_recomputed",
  "released_ivw_pval_stable", "published_ivw_pval_same_set",
  "published_ivw_reject_same_set", "released_vs_published_ivw_reject_differs"
)]
write.csv(
  supp_exact,
  file.path(summary_root, "LiYe_SUPP_exact_SNP_sensitivity_input.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Exact vs proxy comparison restricted to the three reported specs.
# ------------------------------------------------------------------
exact_proxy$spec_id <- ifelse(
  exact_proxy$method == "Focused IVW" & abs(exact_proxy$tau_f - 1.2) < 1e-12,
  "FoIVW_tau1.2",
  ifelse(
    exact_proxy$method == "Focused IVW" & abs(exact_proxy$tau_f - 1.5) < 1e-12,
    "FoIVW_tau1.5",
    ifelse(
      exact_proxy$method == "Focused Median" & abs(exact_proxy$tau_f - 1.5) < 1e-12,
      "FoMedian_tau1.5",
      NA_character_
    )
  )
)
exact_proxy <- exact_proxy[
  !is.na(exact_proxy$spec_id) & exact_proxy$spec_id %in% expected_specs,
  , drop = FALSE
]
exact_proxy <- merge(
  manifest_keep[, c("analysis_order", "pair", "direction", "analysis_id")],
  exact_proxy,
  by = "analysis_id", all.x = FALSE, all.y = TRUE, sort = FALSE
)
# Add numerically stable/reporting p-values derived from the same released
# implementation (see pval_for_reporting_numeric above).
exact_report <- exact_long[, c("analysis_id", "spec_id", "pval_for_reporting_numeric")]
names(exact_report)[3] <- "exact_pval_for_reporting_numeric"
proxy_report <- primary_long[, c("analysis_id", "spec_id", "pval_for_reporting_numeric")]
names(proxy_report)[3] <- "proxy_pval_for_reporting_numeric"
exact_proxy <- merge(
  exact_proxy, exact_report,
  by = c("analysis_id", "spec_id"), all.x = TRUE, sort = FALSE
)
exact_proxy <- merge(
  exact_proxy, proxy_report,
  by = c("analysis_id", "spec_id"), all.x = TRUE, sort = FALSE
)
exact_proxy <- exact_proxy[
  order(exact_proxy$analysis_order, match(exact_proxy$spec_id, expected_specs)),
  , drop = FALSE
]
rownames(exact_proxy) <- NULL
write.csv(
  exact_proxy,
  file.path(summary_root, "LiYe_SUPP_exact_vs_proxy_comparison.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Preprocessing diagnostics: one row per direction.
# ------------------------------------------------------------------
req_proxy_diag <- c(
  "analysis_id", "clumped_target_n", "exact_only_match_n",
  "exact_only_missing_n", "exact_only_harmonised_final_n",
  "api_returned_target_n", "api_direct_target_n", "api_proxy_target_n",
  "api_still_missing_n", "harmonised_full_n", "harmonised_final_n",
  "net_target_gain_vs_exact_match", "net_final_gain_vs_exact_harmonised",
  "proxy_rsq", "proxy_align_alleles", "proxy_palindromes",
  "proxy_maf_threshold", "harmonise_action"
)
miss_diag <- setdiff(req_proxy_diag, names(proxy_diag))
if (length(miss_diag) > 0L) {
  stop("Proxy diagnostics missing column(s): ", paste(miss_diag, collapse = ", "))
}

prep <- merge(
  manifest_keep[, c("analysis_order", "pair", "direction", "analysis_id")],
  proxy_diag[, req_proxy_diag],
  by = "analysis_id", all.x = TRUE, sort = FALSE
)
prep <- prep[order(prep$analysis_order), , drop = FALSE]
rownames(prep) <- NULL
write.csv(
  prep,
  file.path(summary_root, "LiYe_SUPP_preprocessing_diagnostics.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Record the reference <=2 trigger and the published log(p) rule side by side.
# The focusing functions are unchanged.
# ------------------------------------------------------------------
rule_audit <- rbind(
  transform(
    primary_long[, c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "small_focused_rule_trigger", "published_logp_rule_trigger"
    )],
    analysis_role = "primary_proxy_enabled"
  ),
  transform(
    exact_long[, c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "small_focused_rule_trigger", "published_logp_rule_trigger"
    )],
    analysis_role = "sensitivity_exact_SNP_only"
  )
)
rule_audit$released_vs_logp_trigger_differs <- with(
  rule_audit,
  !is.na(small_focused_rule_trigger) & !is.na(published_logp_rule_trigger) &
    small_focused_rule_trigger != published_logp_rule_trigger
)
rule_audit <- rule_audit[
  order(
    match(rule_audit$analysis_role, c("primary_proxy_enabled", "sensitivity_exact_SNP_only")),
    rule_audit$analysis_order,
    match(rule_audit$spec_id, expected_specs)
  ), , drop = FALSE
]
write.csv(
  rule_audit,
  file.path(summary_root, "LiYe_small_set_rule_audit.csv"),
  row.names = FALSE
)

# Focused-IVW source discrepancy audit: released code versus literal published
# Algorithm 1 on the same focused set. This is diagnostic only; the released
# authors' code remains the primary implementation used in the manuscript.
ivw_algorithm_audit <- rbind(
  transform(
    primary_long[primary_long$method == "Focused IVW", c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "pval", "released_ivw_pval_stable", "reject_5pct",
      "published_logp_rule_trigger", "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs"
    )],
    analysis_role = "primary_proxy_enabled"
  ),
  transform(
    exact_long[exact_long$method == "Focused IVW", c(
      "analysis_order", "direction", "analysis_id", "spec_id", "candidate_p",
      "focused_n", "pval", "released_ivw_pval_stable", "reject_5pct",
      "published_logp_rule_trigger", "published_ivw_pval_same_set", "published_ivw_reject_same_set",
      "released_vs_published_ivw_reject_differs"
    )],
    analysis_role = "sensitivity_exact_SNP_only"
  )
)
ivw_algorithm_audit <- ivw_algorithm_audit[
  order(
    match(ivw_algorithm_audit$analysis_role, c("primary_proxy_enabled", "sensitivity_exact_SNP_only")),
    ivw_algorithm_audit$analysis_order,
    match(ivw_algorithm_audit$spec_id, c("FoIVW_tau1.2", "FoIVW_tau1.5"))
  ), , drop = FALSE
]
write.csv(
  ivw_algorithm_audit,
  file.path(summary_root, "LiYe_FoIVW_released_vs_published_algorithm_audit.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# A compact run-status file and exact settings snapshot.
# ------------------------------------------------------------------
run_status <- data.frame(
  component = c(
    "exact_SNP_sensitivity", "proxy_primary", "final_output_builder"
  ),
  status = c("completed", "completed", "completed"),
  output_root = c(LIYE_EXACT_ROOT, LIYE_PROXY_ROOT, LIYE_SUMMARY_ROOT),
  stringsAsFactors = FALSE
)
write.csv(
  run_status,
  file.path(summary_root, "LiYe_run_status.csv"),
  row.names = FALSE
)

settings <- c(
  "Li--Ye real-data final analysis settings",
  paste0("Generated: ", Sys.time()),
  "",
  "Primary analysis: proxy-enabled outcome extraction",
  "Sensitivity analysis: exact-SNP-only outcome lookup",
  paste0("Rough exposure screen p < ", LIYE_ROUGH_SCREEN_P),
  paste0("Clumping index p <= ", LIYE_CLUMP_P1),
  paste0("Clumping r2 = ", LIYE_CLUMP_R2),
  paste0("Clumping window kb = ", LIYE_CLUMP_KB),
  paste0("Proxy r2 >= ", LIYE_PROXY_R2),
  paste0("Harmonise action = ", LIYE_HARMONISE_ACTION),
  "Focused IVW tau_f = 1.2, 1.5",
  "Focused Median tau_f = 1.5",
  paste0("Focused Median Nbs = ", LIYE_MEDIAN_NBS),
  "Original Li--Ye implementation is included in focusing.R.",
  "Focused-example.R is not sourced.",
  "Released <=2 focused-set automatic rejection rule is retained.",
  "Published Algorithm 1 (<=log(p), no released x1.2 SD multiplier) is recorded only as a Focused-IVW diagnostic.",
  "All tau_s values are recomputed direction-by-direction as qnorm(1 - 1/p)."
)
writeLines(settings, file.path(summary_root, "LiYe_analysis_settings.txt"))

liye_write_session_info(file.path(summary_root, "LiYe_output_builder_sessionInfo.txt"))

cat("\n============================================================\n")
cat("LI--YE FINAL OUTPUT BUILD FINISHED\n")
cat("Output folder:\n", summary_root, "\n", sep = "")
cat("Primary rows: ", nrow(primary_long), " (expected 18)\n", sep = "")
cat("Exact-sensitivity rows: ", nrow(exact_long), " (expected 18)\n", sep = "")
cat("============================================================\n")
  }, envir = envir)
}

liye_suite <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Li--Ye real-data workflow
# ============================================================
# The runner executes the Li--Ye focusing analyses:
#   1) exact-SNP-only sensitivity using local GWAS VCFs;
#   2) proxy-enabled PRIMARY analysis;
#   3) Li--Ye-only final output organization.
#
# It does NOT run or read RAPS, H-JADE, ordinary IVW, MR-Egger,
# weighted median, LHC-MR, or any other comparator.
# ============================================================

options(stringsAsFactors = FALSE)


cat("============================================================\n")
cat("STARTING FINAL LI--YE REAL-DATA WORKFLOW\n")
cat("============================================================\n")

cat("\nExact-SNP sensitivity analysis\n")
liye_exact(envir = new.env(parent = globalenv()))
cat("\nProxy-based analysis\n")
liye_proxy(envir = new.env(parent = globalenv()))
cat("\nOutput tables\n")
liye_summary(envir = new.env(parent = globalenv()))

cat("\n============================================================\n")
cat("FINAL LI--YE REAL-DATA WORKFLOW COMPLETED\n")
cat("Results: ", file.path(getwd(), "outputs", "real_data", "LiYe_realdata_final"), "\n", sep = "")
cat("Compact outputs: .../00_FINAL_OUTPUTS_10000\n")
cat("============================================================\n")
  }, envir = envir)
}
