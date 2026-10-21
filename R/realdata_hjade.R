# H-JADE analyses of GWAS trait pairs and related figures.
# Load from run.R; tasks are selected with bimr_run().

real_hjade_analysis <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Real-data GWAS analysis for three trait pairs
#
# Unified real-data analysis for three trait pairs:
#   1) BMI -- T2D
#   2) Depression -- IBD
#   3) T2D -- Hypertension
#
# Statistical processing follows the depre_ibd.R workflow:
#   H-JADE:
#     - local GWAS-VCF data
#     - allele harmonisation with TwoSampleMR::harmonise_data(action = 2)
#     - random-p PLINK clumping: 100 kb, r2 = 0.95, p1 = p2 = 1
#     - European LD scores and LD-score normalisation
#     - 1% / 99% LD-score tail trimming
#     - H-JADE point estimation
#     - chromosome-stratified moving-block bootstrap
#       B = 200 and global block length round(3 * N^(1/3))
#
#   Direction-specific MR comparators:
#     - exposure p < 1e-5
#     - LD clumping r2 = 0.001, 10,000 kb
#     - outcome proxies = TRUE
#     - harmonise_data(action = 2)
#     - IVW, MR-Egger, weighted median, RAPS
#
# The implementation caches VCF processing and bootstrap intermediates.
# Bootstrap checkpoints preserve the serial RNG state across resumed runs.
#
# H-JADE implementation is bundled in hjade.R
# with functions:
#   cjade_hetero(X, Sigmas, m = 2, max_iter = ...)
#   normalize_A(A_hat)
#
# Main outputs are written directly under:
#   outputs/real_data/main
# ============================================================

# Keep the analysis workspace intact; run.R manages code loading.

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------
required_packages <- c(
  "data.table", "TwoSampleMR", "ieugwasr", "JADE", "Matrix",
  "ggplot2", "mr.raps"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
  library(JADE)
  library(Matrix)
  library(ggplot2)
})

# Verify that the installed TwoSampleMR exposes RAPS through mr().
method_catalogue <- TwoSampleMR::mr_method_list()
if (!is.data.frame(method_catalogue) ||
    !("obj" %in% names(method_catalogue)) ||
    !("mr_raps" %in% method_catalogue$obj)) {
  stop(
    "The installed TwoSampleMR does not expose mr_raps through mr_method_list().\n",
    "Update TwoSampleMR before running the formal analysis."
  )
}

# ------------------------------------------------------------
# 1. Paths and fixed statistical settings
# ------------------------------------------------------------
set.seed(42)

work_dir <- getwd()
raw_dir <- file.path(work_dir, "data", "raw_data")
ldsc_dir <- file.path(work_dir, "data", "ldsc_ref", "eur_w_ld_chr")
bfile_path <- file.path(work_dir, "data", "ref", "EUR")
my_plink_path <- Sys.getenv("PLINK_BIN", unset = file.path(work_dir, "tools", "plink.exe"))
h_jade_path <- file.path(work_dir, "hjade.R")
out_dir <- file.path(work_dir, "outputs", "real_data", "main")
cache_root <- file.path(out_dir, "_fast_cache")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(cache_root)) dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
setwd(work_dir)

if (!file.exists(file.path(.project_dir, "hjade.R"))) {
  stop("Cannot find H-JADE source file: ", h_jade_path)
}
if (!exists("cjade_hetero", mode = "function") ||
    !exists("normalize_A", mode = "function")) {
  stop("H-JADE functions cjade_hetero() and normalize_A() were not loaded.")
}
# Fingerprint the H-JADE module used for this run.
hjade_md5 <- code_checksum("hjade.R")

# The cjade_hetero implementation supports either a list of 2x2
# covariance matrices or a compact 2x2xN array. Detect this from the sourced
# function body; array storage is computationally cheaper but statistically
# identical because the same Sigma_j matrices are passed in the same order.
hjade_body_text <- paste(deparse(body(cjade_hetero)), collapse = "\n")
hjade_supports_sigma_array <- grepl(
  "length\\(d\\).*[!=]=.*3|dim\\(Sigmas\\)",
  hjade_body_text,
  perl = TRUE
)
cat(
  "H-JADE Sigma storage mode: ",
  if (hjade_supports_sigma_array) "3D array (fast)" else "list fallback",
  "\n",
  sep = ""
)

# H-JADE analysis settings.
eps_ld <- 1e-12
max_iter_hjade <- 500L
random_clump_seed <- 2026L
clump_kb_hjade <- 100L
clump_r2_hjade <- 0.95
clump_p_hjade <- 1
ldscore_trim_probs <- c(0.01, 0.99)

B_boot <- 200L
boot_block_length_multiplier <- 3
boot_seed <- 20260530L
checkpoint_every <- 10L

# Conventional MR / RAPS settings.
mr_methods <- c(
  "mr_ivw",
  "mr_egger_regression",
  "mr_weighted_median",
  "mr_raps"
)
p_threshold_mr <- 1e-5
clump_r2_mr <- 0.001
clump_kb_mr <- 10000L
harmonise_action <- 2L

# Cache controls. Leave FALSE for normal use.
force_reparse_vcf <- FALSE
force_rebuild_hjade_panel <- FALSE
force_rerun_hjade_bootstrap <- FALSE
force_requery_mr <- FALSE

# Save the final H-JADE SNP-level panel? It can be large; default FALSE.
save_hjade_snp_panel_csv <- FALSE

# ------------------------------------------------------------
# 2. Three-pair manifest
# ------------------------------------------------------------
PAIR_MANIFEST <- data.frame(
  pair_order = 1:3,
  pair_id = c("BMI_T2D", "DEPRESSIO_IBD", "T2D_HYPERTENSION"),
  pair_label = c("BMI--T2D", "Depression--IBD", "T2D--hypertension"),
  trait1_name = c("BMI", "DEPRESSIO", "T2D"),
  trait2_name = c("T2D", "IBD", "HYPERTENSION"),
  trait1_display = c("BMI", "Depression", "T2D"),
  trait2_display = c("T2D", "IBD", "Hypertension"),
  trait1_id = c(
    "ukb-b-2303",
    "finn-b-F5_DEPRESSIO",
    "ebi-a-GCST006867"
  ),
  trait2_id = c(
    "finn-b-E4_DM2_STRICT",
    "ieu-a-31",
    "finn-b-I9_HYPTENS"
  ),
  trait1_vcf = c(
    file.path(raw_dir, "ukb-b-2303.vcf.gz"),
    file.path(raw_dir, "finn-b-F5_DEPRESSIO.vcf.gz"),
    file.path(raw_dir, "ebi-a-GCST006867.vcf.gz")
  ),
  trait2_vcf = c(
    file.path(raw_dir, "finn-b-E4_DM2_STRICT.vcf.gz"),
    file.path(raw_dir, "ieu-a-31.vcf.gz"),
    file.path(raw_dir, "finn-b-I9_HYPTENS.vcf.gz")
  ),
  fallback_n_trait1 = c(NA_real_, NA_real_, NA_real_),
  fallback_n_trait2 = c(NA_real_, NA_real_, NA_real_),
  stringsAsFactors = FALSE
)

write.csv(
  PAIR_MANIFEST,
  file.path(out_dir, "REALDATA_three_pair_manifest.csv"),
  row.names = FALSE
)

missing_vcfs <- unique(c(PAIR_MANIFEST$trait1_vcf, PAIR_MANIFEST$trait2_vcf))
missing_vcfs <- missing_vcfs[!file.exists(missing_vcfs)]
if (length(missing_vcfs) > 0L) {
  stop("Missing local GWAS-VCF file(s):\n", paste(missing_vcfs, collapse = "\n"))
}

# ------------------------------------------------------------
# 3. General helpers
# ------------------------------------------------------------
quiet_value <- function(expr) {
  sink(nullfile())
  on.exit(sink(), add = TRUE)
  suppressMessages(suppressWarnings(force(expr)))
}

lp_to_p <- function(lp) {
  p <- 10^(-lp)
  pmax(p, .Machine$double.xmin)
}

chr_to_num <- function(chr_vec) {
  chr <- as.character(chr_vec)
  chr <- gsub("^chr", "", chr, ignore.case = TRUE)
  out <- suppressWarnings(as.numeric(chr))
  out[chr %in% c("X", "x")] <- 23
  out[chr %in% c("Y", "y")] <- 24
  out[chr %in% c("MT", "Mt", "mt", "M", "m")] <- 25
  out
}

extract_info_af <- function(info_vec) {
  af_str <- sub(".*(?:^|;)AF=([^;]+).*", "\\1", info_vec, perl = TRUE)
  suppressWarnings(as.numeric(af_str))
}

get_vcf_colnames <- function(vcf_path) {
  con <- gzfile(vcf_path, "rt")
  on.exit(close(con), add = TRUE)
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (length(line) == 0L) stop("Cannot find #CHROM line in: ", vcf_path)
    if (startsWith(line, "#CHROM")) {
      return(strsplit(line, "\t", fixed = TRUE)[[1]])
    }
  }
}

file_signature <- function(path) {
  fi <- file.info(path)
  paste(
    normalizePath(path, winslash = "/", mustWork = FALSE),
    fi$size,
    format(fi$mtime, "%Y-%m-%d %H:%M:%OS6"),
    sep = "|"
  )
}

vector_signature <- function(x) {
  # Lightweight deterministic signature for large SNP vectors without an
  # additional package. It is not a cryptographic hash; it is used only to
  # guard against accidental stale cache reuse.
  x <- as.character(x)
  n <- length(x)
  if (n == 0L) return("n=0")
  idx <- unique(pmax(1L, pmin(n, round(seq(1, n, length.out = min(20L, n))))))
  paste0(
    "n=", n,
    "|head=", paste(head(x, 5L), collapse = ","),
    "|tail=", paste(tail(x, 5L), collapse = ","),
    "|probe=", paste(x[idx], collapse = ",")
  )
}

read_cache_if_match <- function(path, signature, force = FALSE) {
  if (isTRUE(force) || !file.exists(path)) return(NULL)
  z <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(z) || !is.list(z) || is.null(z$signature)) return(NULL)
  if (!identical(as.character(z$signature), as.character(signature))) return(NULL)
  z
}

save_cache <- function(path, signature, compress = TRUE, ...) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(signature = signature, ...), path, compress = compress)
}

check_plink_inputs <- function(bfile, plink_bin) {
  if (!file.exists(plink_bin)) stop("PLINK executable does not exist: ", plink_bin)
  need <- paste0(bfile, c(".bed", ".bim", ".fam"))
  if (!all(file.exists(need))) {
    stop(
      "PLINK bfile is incomplete. Need .bed/.bim/.fam for prefix: ", bfile,
      "\nChecked:\n", paste(need, collapse = "\n")
    )
  }
  invisible(TRUE)
}

check_plink_inputs(bfile_path, my_plink_path)

plink_version <- tryCatch(
  system2(my_plink_path, "--version", stdout = TRUE, stderr = TRUE),
  error = function(e) conditionMessage(e)
)
writeLines(plink_version, file.path(out_dir, "REALDATA_plink_version.txt"))

standardize_mr_method <- function(x) {
  out <- rep(NA_character_, length(x))
  out[grepl("robust adjusted profile score|raps", x, ignore.case = TRUE)] <- "RAPS"
  out[grepl("inverse variance weighted|ivw", x, ignore.case = TRUE)] <- "IVW"
  out[grepl("egger", x, ignore.case = TRUE)] <- "MR-Egger"
  out[grepl("weighted median", x, ignore.case = TRUE)] <- "Weighted median"
  out
}

# ------------------------------------------------------------
# 4. Load LD scores once for all three pairs
# ------------------------------------------------------------
cat("\nStep A: Loading European LD scores once for all pairs ...\n")
if (!dir.exists(ldsc_dir)) stop("ldsc_dir does not exist: ", ldsc_dir)

ld_files <- list.files(
  ldsc_dir,
  pattern = "\\.l2\\.ldscore\\.gz$",
  full.names = TRUE
)
if (length(ld_files) < 22L) {
  stop("LD score files < 22. Please check ldsc_dir: ", ldsc_dir)
}

ld_signature <- paste(
  "LDv1",
  paste(vapply(sort(ld_files), file_signature, character(1)), collapse = "||"),
  sep = "|"
)
ld_cache_file <- file.path(cache_root, "LD_scores_EUR.rds")
ld_cache <- read_cache_if_match(ld_cache_file, ld_signature, force = FALSE)

if (!is.null(ld_cache)) {
  cat("  [CACHE] European LD scores\n")
  ld <- as.data.table(ld_cache$data)
} else {
  ld <- rbindlist(
    lapply(ld_files, function(f) {
      x <- fread(f, showProgress = FALSE)
      if (!all(c("SNP", "L2") %in% names(x))) {
        stop("LD score file lacks SNP or L2: ", f)
      }
      x[, .(SNP, ld_score = as.numeric(L2))]
    }),
    use.names = TRUE
  )
  dup_ld_n <- ld[, .N, by = SNP][N > 1, .N]
  if (dup_ld_n > 0L) {
    cat("  [WARN] Duplicated SNPs in LD score files: ", dup_ld_n, "\n", sep = "")
  }
  ld <- unique(ld, by = "SNP")
  setkey(ld, SNP)
  save_cache(ld_cache_file, ld_signature, compress = FALSE, data = ld)
}
setkey(ld, SNP)
ld_snps <- ld$SNP
cat("  - LD-score SNPs loaded: ", nrow(ld), "\n", sep = "")

# ------------------------------------------------------------
# 5. VCF preprocessing
# ------------------------------------------------------------
# The first formal run keeps the same two-stage VCF logic as depre_ibd.R:
#   (i) read IDs to determine the trait1/trait2/LD-score intersection;
#  (ii) read the VCF association fields, filter to the intersection, then parse.
# This avoids creating enormous all-SNP parsed caches for six genome-wide VCFs.
# The final H-JADE panel itself is cached, so any rerun after a completed panel
# skips both VCF stages entirely. ID vectors are also cached because they are small.

read_vcf_ids_cached <- function(vcf_path) {
  sig <- paste("vcf_ids_v1", file_signature(vcf_path), sep = "|")
  cache_file <- file.path(
    cache_root,
    "vcf_ids",
    paste0(gsub("[^A-Za-z0-9._-]", "_", basename(vcf_path)), ".rds")
  )
  z <- read_cache_if_match(cache_file, sig, force = force_reparse_vcf)
  if (!is.null(z)) {
    cat("  [CACHE] VCF IDs: ", basename(vcf_path), "\n", sep = "")
    return(z$ids)
  }

  cols <- get_vcf_colnames(vcf_path)
  need <- c("#CHROM", "POS", "ID")
  if (!all(need %in% cols)) stop("VCF header missing core columns in ", vcf_path)
  x <- fread(
    vcf_path,
    skip = "#CHROM",
    sep = "\t",
    header = TRUE,
    select = intersect(cols, need),
    showProgress = FALSE
  )
  if ("#CHROM" %in% names(x)) setnames(x, "#CHROM", "CHROM")
  ids <- unique(x$ID)
  rm(x)
  gc()
  save_cache(cache_file, sig, ids = ids)
  ids
}

process_vcf_trait_established <- function(file_path,
                                          trait_type,
                                          keep_snps,
                                          fallback_n = NA_real_) {
  if (!file.exists(file_path)) stop("Cannot find file: ", file_path)
  cat("  [VCF] Processing filtered associations: ", file_path, "\n", sep = "")

  cols <- get_vcf_colnames(file_path)
  sample_col <- cols[length(cols)]
  need_cols <- c("#CHROM", "POS", "ID", "REF", "ALT", "INFO", "FORMAT", sample_col)
  need_cols <- intersect(cols, need_cols)
  if (!all(c("#CHROM", "POS", "ID", "REF", "ALT", "INFO", "FORMAT") %in% need_cols)) {
    stop("VCF missing required columns: ", file_path)
  }

  raw_dat <- fread(
    file_path,
    skip = "#CHROM",
    header = TRUE,
    sep = "\t",
    select = need_cols,
    showProgress = TRUE
  )
  if ("#CHROM" %in% names(raw_dat)) setnames(raw_dat, "#CHROM", "CHROM")

  # Filter to retained variants before parsing FORMAT fields.
  raw_dat <- raw_dat[ID %in% keep_snps]
  if (nrow(raw_dat) == 0L) stop("After filtering, no SNP remains in: ", file_path)

  fmt <- raw_dat[["FORMAT"]]
  fmt_nonempty <- fmt[which(!is.na(fmt) & nzchar(fmt))]
  if (length(fmt_nonempty) == 0L) stop("FORMAT column empty or unreadable in: ", file_path)

  # Intentionally preserve the established first-FORMAT-schema parser.
  fmt1 <- fmt_nonempty[1]
  fmt_fields <- strsplit(fmt1, ":", fixed = TRUE)[[1]]
  ufmt <- unique(fmt_nonempty)
  if (length(ufmt) > 1L) {
    cat("  [WARN] Multiple FORMAT schemas detected. Preserving established first-schema logic.\n")
    print(head(ufmt, 3L))
  }

  val <- raw_dat[[sample_col]]
  val_split <- tstrsplit(val, ":", fixed = TRUE, fill = NA_character_)
  L <- min(length(fmt_fields), length(val_split))
  for (k in seq_len(L)) raw_dat[, (fmt_fields[k]) := val_split[[k]]]

  need_min <- c("ES", "SE", "LP")
  miss_min <- setdiff(need_min, names(raw_dat))
  if (length(miss_min) > 0L) {
    stop(
      "Missing required fields in parsed VCF: ", paste(miss_min, collapse = ", "),
      "\nFORMAT = ", fmt1, "\nFILE = ", file_path
    )
  }

  if (!("AF" %in% names(raw_dat))) raw_dat[, AF := extract_info_af(INFO)]
  if (!("SS" %in% names(raw_dat))) {
    raw_dat[, SS := fallback_n]
  } else if (!is.na(fallback_n)) {
    raw_dat[is.na(SS) | SS == "", SS := fallback_n]
  }

  raw_dat[, `:=`(
    ES = suppressWarnings(as.numeric(ES)),
    SE = suppressWarnings(as.numeric(SE)),
    LP = suppressWarnings(as.numeric(LP)),
    AF = suppressWarnings(as.numeric(AF)),
    SS = suppressWarnings(as.numeric(SS)),
    POS = suppressWarnings(as.numeric(POS))
  )]
  raw_dat[, PVAL_CALC := lp_to_p(LP)]

  slim <- raw_dat[, .(CHROM, POS, ID, REF, ALT, ES, SE, AF, SS, PVAL_CALC)]
  setorder(slim, ID, PVAL_CALC)
  slim <- unique(slim, by = "ID")
  rm(raw_dat)
  gc()

  TwoSampleMR::format_data(
    dat = as.data.frame(slim),
    type = trait_type,
    snp_col = "ID",
    beta_col = "ES",
    se_col = "SE",
    eaf_col = "AF",
    effect_allele_col = "ALT",
    other_allele_col = "REF",
    pval_col = "PVAL_CALC",
    samplesize_col = "SS",
    chr_col = "CHROM",
    pos_col = "POS"
  )
}

# ------------------------------------------------------------
# 6. Random-p PLINK clumping -- same statistical rule, leaner implementation
# ------------------------------------------------------------
random_p_ld_clump_for_hjade <- function(dat_clean,
                                        bfile,
                                        plink_bin,
                                        clump_kb = 100,
                                        clump_r2 = 0.95,
                                        clump_p = 1,
                                        seed = 2026) {
  check_plink_inputs(bfile, plink_bin)
  dt0 <- as.data.table(dat_clean)

  required_cols <- c(
    "SNP", "chr.exposure", "pos.exposure",
    "beta.exposure", "se.exposure", "beta.outcome", "se.outcome"
  )
  miss_cols <- setdiff(required_cols, names(dt0))
  if (length(miss_cols) > 0L) {
    stop("dat_clean is missing: ", paste(miss_cols, collapse = ", "))
  }

  final_data <- data.table(
    rsid = as.character(dt0$SNP),
    chromosome = dt0$chr.exposure,
    position = suppressWarnings(as.numeric(dt0$pos.exposure)),
    beta_trait1 = dt0$beta.exposure,
    se_trait1 = dt0$se.exposure,
    beta_trait2 = dt0$beta.outcome,
    se_trait2 = dt0$se.outcome,
    beta.exposure = dt0$beta.exposure,
    se.exposure = dt0$se.exposure,
    beta.outcome = dt0$beta.outcome,
    se.outcome = dt0$se.outcome,
    effect_allele.exposure = dt0$effect_allele.exposure,
    other_allele.exposure = dt0$other_allele.exposure,
    effect_allele.outcome = dt0$effect_allele.outcome,
    other_allele.outcome = dt0$other_allele.outcome,
    eaf.exposure = if ("eaf.exposure" %in% names(dt0)) dt0$eaf.exposure else NA_real_,
    eaf.outcome = if ("eaf.outcome" %in% names(dt0)) dt0$eaf.outcome else NA_real_,
    pval.exposure = if ("pval.exposure" %in% names(dt0)) dt0$pval.exposure else NA_real_,
    pval.outcome = if ("pval.outcome" %in% names(dt0)) dt0$pval.outcome else NA_real_,
    samplesize.exposure = if ("samplesize.exposure" %in% names(dt0)) dt0$samplesize.exposure else NA_real_,
    samplesize.outcome = if ("samplesize.outcome" %in% names(dt0)) dt0$samplesize.outcome else NA_real_
  )
  final_data[, chr_numeric := chr_to_num(chromosome)]

  n_before_valid <- nrow(final_data)
  final_data <- final_data[
    !is.na(rsid) & nzchar(rsid) & is.finite(chr_numeric) & is.finite(position)
  ]
  if (nrow(final_data) < 10L) stop("Too few valid SNPs before random-p clumping.")

  set.seed(seed)
  final_data[, pval_random := runif(.N, min = 0, max = 1)]
  final_data <- final_data[sample.int(.N)]

  tmp_prefix <- tempfile("hjade_random_p_clump_")
  tmp_clump_file <- paste0(tmp_prefix, ".txt")
  fwrite(final_data[, .(SNP = rsid, P = pval_random)], tmp_clump_file, sep = "\t")

  plink_args <- c(
    "--bfile", bfile,
    "--clump", tmp_clump_file,
    "--clump-snp-field", "SNP",
    "--clump-field", "P",
    "--clump-p1", as.character(clump_p),
    "--clump-p2", as.character(clump_p),
    "--clump-r2", as.character(clump_r2),
    "--clump-kb", as.character(clump_kb),
    "--out", tmp_prefix
  )

  plink_out <- tryCatch(
    system2(plink_bin, args = plink_args, stdout = TRUE, stderr = TRUE),
    error = function(e) stop("Direct PLINK clumping failed: ", e$message)
  )

  clumped_file <- paste0(tmp_prefix, ".clumped")
  if (!file.exists(clumped_file)) {
    log_file <- paste0(tmp_prefix, ".log")
    if (file.exists(log_file)) cat(paste(readLines(log_file), collapse = "\n"), "\n")
    stop("PLINK did not generate .clumped file.\n", paste(plink_out, collapse = "\n"))
  }

  clumped <- fread(clumped_file, fill = TRUE)
  if (!("SNP" %in% names(clumped))) stop("PLINK .clumped output lacks SNP column.")
  keep_ids <- unique(as.character(clumped$SNP))

  res_sorted <- final_data[rsid %in% keep_ids]
  setorder(res_sorted, chr_numeric, position)
  res_sorted[, c("pval_random") := NULL]
  res_sorted[, `:=`(
    SNP = rsid,
    chr.exposure = chromosome,
    pos.exposure = position
  )]
  res_sorted <- unique(res_sorted, by = "SNP")
  setorder(res_sorted, chr_numeric, position)

  list(
    data = res_sorted,
    n_harmonised_before_valid = n_before_valid,
    n_valid_for_plink = nrow(final_data),
    n_after_clump = nrow(res_sorted)
  )
}

# ------------------------------------------------------------
# 7. Build the final H-JADE panel for one pair, with cache
# ------------------------------------------------------------
build_hjade_panel <- function(a) {
  pair_cache_dir <- file.path(cache_root, a$pair_id)
  dir.create(pair_cache_dir, recursive = TRUE, showWarnings = FALSE)

  panel_sig <- paste(
    "HJADEpanel_v2",
    file_signature(a$trait1_vcf),
    file_signature(a$trait2_vcf),
    ld_signature,
    "TwoSampleMR", as.character(utils::packageVersion("TwoSampleMR")),
    "harmonise_action", harmonise_action,
    "random_clump_seed", random_clump_seed,
    "clump_kb", clump_kb_hjade,
    "clump_r2", clump_r2_hjade,
    "clump_p", clump_p_hjade,
    "trim", paste(ldscore_trim_probs, collapse = ","),
    sep = "|"
  )
  panel_cache_file <- file.path(pair_cache_dir, "HJADE_final_panel.rds")
  z <- read_cache_if_match(panel_cache_file, panel_sig, force = force_rebuild_hjade_panel)
  if (!is.null(z)) {
    cat("  [CACHE] Final H-JADE panel for ", a$pair_id, "\n", sep = "")
    return(list(
      dt_hjade = as.data.table(z$dt_hjade),
      diagnostics = z$diagnostics,
      panel_signature = panel_sig
    ))
  }

  ids1 <- read_vcf_ids_cached(a$trait1_vcf)
  ids2 <- read_vcf_ids_cached(a$trait2_vcf)
  keep_snps <- Reduce(intersect, list(ids1, ids2, ld_snps))
  rm(ids1, ids2)
  gc()
  if (length(keep_snps) == 0L) {
    stop("Empty trait1/trait2/LD-score SNP intersection for ", a$pair_id)
  }

  trait1_full <- process_vcf_trait_established(
    a$trait1_vcf, "exposure", keep_snps, a$fallback_n_trait1
  )
  trait2_full <- process_vcf_trait_established(
    a$trait2_vcf, "outcome", keep_snps, a$fallback_n_trait2
  )

  dat_harmonised <- TwoSampleMR::harmonise_data(
    exposure_dat = trait1_full,
    outcome_dat = trait2_full,
    action = harmonise_action
  )
  mr_keep_table <- table(dat_harmonised$mr_keep, useNA = "ifany")
  dat_clean <- subset(dat_harmonised, mr_keep == TRUE)
  if (nrow(dat_clean) < 10L) stop("Too few SNPs after harmonisation for ", a$pair_id)

  clump_res <- random_p_ld_clump_for_hjade(
    dat_clean = dat_clean,
    bfile = bfile_path,
    plink_bin = my_plink_path,
    clump_kb = clump_kb_hjade,
    clump_r2 = clump_r2_hjade,
    clump_p = clump_p_hjade,
    seed = random_clump_seed
  )
  dt_clumped <- clump_res$data
  if (nrow(dt_clumped) < 10L) stop("Too few SNPs after random-p clumping.")

  dt <- as.data.table(dt_clumped)
  if (!("SNP" %in% names(dt))) dt[, SNP := rsid]
  setkey(dt, SNP)
  n_before_ld_merge <- nrow(dt)
  dt <- ld[dt, nomatch = 0]
  n_after_ld_merge <- nrow(dt)
  if (n_after_ld_merge == 0L) stop("No SNP matched LD scores for ", a$pair_id)

  dt[, sqrt_ld := sqrt(pmax(ld_score, eps_ld))]
  dt[, `:=`(
    beta_w_trait1 = beta_trait1 / sqrt_ld,
    se_w_trait1 = se_trait1 / sqrt_ld,
    beta_w_trait2 = beta_trait2 / sqrt_ld,
    se_w_trait2 = se_trait2 / sqrt_ld
  )]

  if (!("chr_numeric" %in% names(dt))) dt[, chr_numeric := chr_to_num(chr.exposure)]
  dt[, pos_numeric := suppressWarnings(as.numeric(pos.exposure))]
  setorder(dt, chr_numeric, pos_numeric)

  vars_hjade <- c(
    "beta_w_trait1", "se_w_trait1", "beta_w_trait2", "se_w_trait2",
    "chr_numeric", "pos_numeric"
  )
  dt_hjade <- dt[
    complete.cases(dt[, .SD, .SDcols = vars_hjade]) &
      is.finite(beta_w_trait1) & is.finite(se_w_trait1) &
      is.finite(beta_w_trait2) & is.finite(se_w_trait2) &
      se_w_trait1 > 0 & se_w_trait2 > 0 &
      is.finite(chr_numeric) & is.finite(pos_numeric)
  ]
  n_before_ldscore_trim <- nrow(dt_hjade)

  ldscore_q <- quantile(
    dt_hjade$ld_score,
    probs = ldscore_trim_probs,
    na.rm = TRUE,
    names = FALSE
  )
  dt_hjade <- dt_hjade[
    ld_score >= ldscore_q[1] & ld_score <= ldscore_q[2]
  ]
  setorder(dt_hjade, chr_numeric, pos_numeric)
  if (nrow(dt_hjade) < 10L) stop("Too few final SNPs for H-JADE.")

  diagnostics <- data.frame(
    pair_id = a$pair_id,
    pair = a$pair_label,
    trait1 = a$trait1_display,
    trait2 = a$trait2_display,
    intersect_trait1_trait2_ldscore_n = length(keep_snps),
    harmonised_full_n = nrow(dat_harmonised),
    harmonised_mr_keep_n = nrow(dat_clean),
    plink_valid_n = clump_res$n_valid_for_plink,
    random_p_clumped_n = clump_res$n_after_clump,
    ldscore_merge_before_n = n_before_ld_merge,
    ldscore_merge_after_n = n_after_ld_merge,
    finite_hjade_before_trim_n = n_before_ldscore_trim,
    ldscore_q01 = ldscore_q[1],
    ldscore_q99 = ldscore_q[2],
    final_hjade_n = nrow(dt_hjade),
    random_clump_seed = random_clump_seed,
    clump_kb_hjade = clump_kb_hjade,
    clump_r2_hjade = clump_r2_hjade,
    ldscore_trim_lower = ldscore_trim_probs[1],
    ldscore_trim_upper = ldscore_trim_probs[2],
    stringsAsFactors = FALSE
  )

  if (save_hjade_snp_panel_csv) {
    fwrite(
      dt_hjade,
      file.path(out_dir, paste0(a$pair_id, "_HJADE_final_SNP_panel.csv"))
    )
  }

  save_cache(
    panel_cache_file,
    panel_sig,
    compress = FALSE,
    dt_hjade = dt_hjade,
    diagnostics = diagnostics,
    mr_keep_table = mr_keep_table
  )

  rm(trait1_full, trait2_full, dat_harmonised, dat_clean, dt_clumped, dt)
  gc()

  list(
    dt_hjade = dt_hjade,
    diagnostics = diagnostics,
    panel_signature = panel_sig
  )
}

# ------------------------------------------------------------
# 8. Fast H-JADE preparation and exact-logic MBB
# ------------------------------------------------------------
prepare_hjade_objects <- function(dt_hjade) {
  # Final validity was already checked in build_hjade_panel().
  X_base <- rbind(dt_hjade$beta_w_trait1, dt_hjade$beta_w_trait2)

  # Construct the same diagonal Sigma_j values ONCE. When supported by the
  # sourced H-JADE implementation, use its documented 2x2xN array interface to
  # avoid hundreds of thousands of tiny R matrix objects.
  v1 <- dt_hjade$se_w_trait1^2
  v2 <- dt_hjade$se_w_trait2^2
  if (isTRUE(hjade_supports_sigma_array)) {
    Sigmas_base <- array(0, dim = c(2L, 2L, nrow(dt_hjade)))
    Sigmas_base[1L, 1L, ] <- v1
    Sigmas_base[2L, 2L, ] <- v2
    sigma_mode <- "array"
  } else {
    Sigmas_base <- lapply(seq_len(nrow(dt_hjade)), function(j) {
      matrix(c(v1[j], 0, 0, v2[j]), nrow = 2, ncol = 2, byrow = TRUE)
    })
    sigma_mode <- "list"
  }

  # Precompute chromosome row vectors and block lengths once.
  n_total <- nrow(dt_hjade)
  l_global <- as.integer(max(1L, round(boot_block_length_multiplier * n_total^(1 / 3))))
  chr_values <- sort(unique(dt_hjade$chr_numeric))
  chr_rows <- lapply(chr_values, function(cc) which(dt_hjade$chr_numeric == cc))
  names(chr_rows) <- as.character(chr_values)
  chr_block_lengths <- vapply(
    chr_rows,
    function(rows) as.integer(min(l_global, length(rows))),
    integer(1)
  )
  chr_nstarts <- vapply(
    seq_along(chr_rows),
    function(k) length(chr_rows[[k]]) - chr_block_lengths[k] + 1L,
    integer(1)
  )

  list(
    X_base = X_base,
    Sigmas_base = Sigmas_base,
    sigma_mode = sigma_mode,
    chr_rows = chr_rows,
    chr_block_lengths = chr_block_lengths,
    chr_nstarts = chr_nstarts,
    l_global = l_global,
    n_total = n_total
  )
}

run_hjade_prepared <- function(prep, idx = NULL, max_iter = 500L) {
  if (is.null(idx)) {
    X_use <- prep$X_base
    Sigmas_use <- prep$Sigmas_base
  } else {
    X_use <- prep$X_base[, idx, drop = FALSE]
    if (identical(prep$sigma_mode, "array")) {
      Sigmas_use <- prep$Sigmas_base[, , idx, drop = FALSE]
    } else {
      Sigmas_use <- prep$Sigmas_base[idx]
    }
  }

  A_hat <- quiet_value(cjade_hetero(
    X = X_use,
    Sigmas = Sigmas_use,
    m = 2,
    max_iter = max_iter
  ))
  A_norm <- normalize_A(A_hat)
  c(beta12 = A_norm[1, 2], beta21 = A_norm[2, 1])
}

make_mbb_indices_prepared <- function(prep) {
  boot_idx_all <- integer(prep$n_total)
  out_pos <- 1L

  # This reproduces the established algorithm exactly: within each chromosome,
  # sample an overlapping moving block uniformly from all possible starts until
  # n_chr entries have been collected, then truncate to n_chr. The implementation
  # preallocates vectors, but calls sample.int() in the same order and the same
  # number of times as the original while-loop implementation.
  for (k in seq_along(prep$chr_rows)) {
    rows_cc <- prep$chr_rows[[k]]
    n_cc <- length(rows_cc)
    l_cc <- prep$chr_block_lengths[k]
    nstarts <- prep$chr_nstarts[k]
    n_draws <- as.integer(ceiling(n_cc / l_cc))

    tmp <- integer(n_draws * l_cc)
    for (dd in seq_len(n_draws)) {
      block_start <- sample.int(nstarts, size = 1L)
      jj <- ((dd - 1L) * l_cc + 1L):(dd * l_cc)
      tmp[jj] <- rows_cc[block_start:(block_start + l_cc - 1L)]
    }
    boot_idx_cc <- tmp[seq_len(n_cc)]
    jj_all <- out_pos:(out_pos + n_cc - 1L)
    boot_idx_all[jj_all] <- boot_idx_cc
    out_pos <- out_pos + n_cc
  }

  if (length(boot_idx_all) != prep$n_total || out_pos != prep$n_total + 1L) {
    stop("Bootstrap sample size does not match original sample size.")
  }
  boot_idx_all
}

run_hjade_with_checkpoint <- function(a, prep, panel_signature) {
  pair_cache_dir <- file.path(cache_root, a$pair_id)
  boot_sig <- paste(
    "HJADEboot_fast_v2",
    panel_signature,
    "hjade_md5", hjade_md5,
    "max_iter", max_iter_hjade,
    "B", B_boot,
    "block_multiplier", boot_block_length_multiplier,
    "boot_seed", boot_seed,
    sep = "|"
  )

  final_boot_file <- file.path(pair_cache_dir, "HJADE_bootstrap_final.rds")
  checkpoint_file <- file.path(pair_cache_dir, "HJADE_bootstrap_checkpoint.rds")

  z <- read_cache_if_match(
    final_boot_file,
    boot_sig,
    force = force_rerun_hjade_bootstrap
  )
  if (!is.null(z)) {
    cat("  [CACHE] Completed H-JADE MBB for ", a$pair_id, "\n", sep = "")
    if (!is.null(z$rng_after_boot)) assign(".Random.seed", z$rng_after_boot, envir = .GlobalEnv)
    return(z$result)
  }

  # Point estimate is deterministic conditional on the fixed panel.
  point <- tryCatch(
    run_hjade_prepared(prep, idx = NULL, max_iter = max_iter_hjade),
    error = function(e) {
      cat("  [ERROR] H-JADE point fit failed: ", conditionMessage(e), "\n", sep = "")
      c(beta12 = NA_real_, beta21 = NA_real_)
    }
  )

  boot_mat <- matrix(NA_real_, nrow = B_boot, ncol = 2)
  colnames(boot_mat) <- c("beta12", "beta21")
  boot_errors <- rep(NA_character_, B_boot)
  start_bb <- 1L

  if (!force_rerun_hjade_bootstrap && file.exists(checkpoint_file)) {
    cp <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
    if (!is.null(cp) && is.list(cp) && identical(cp$signature, boot_sig)) {
      boot_mat <- cp$boot_mat
      boot_errors <- cp$boot_errors
      start_bb <- cp$next_bb
      if (!is.null(cp$rng_state)) assign(".Random.seed", cp$rng_state, envir = .GlobalEnv)
      cat("  [RESUME] H-JADE MBB from replicate ", start_bb, " / ", B_boot, "\n", sep = "")
    }
  }

  if (start_bb == 1L) set.seed(boot_seed)

  if (start_bb <= B_boot) {
    for (bb in seq.int(start_bb, B_boot)) {
      boot_idx <- make_mbb_indices_prepared(prep)
      fit <- tryCatch(
        run_hjade_prepared(prep, idx = boot_idx, max_iter = max_iter_hjade),
        error = function(e) e
      )
      if (inherits(fit, "error")) {
        boot_mat[bb, ] <- c(NA_real_, NA_real_)
        boot_errors[bb] <- conditionMessage(fit)
      } else {
        boot_mat[bb, ] <- fit
      }

      if (bb %% checkpoint_every == 0L || bb == B_boot) {
        saveRDS(
          list(
            signature = boot_sig,
            boot_mat = boot_mat,
            boot_errors = boot_errors,
            next_bb = bb + 1L,
            rng_state = .Random.seed
          ),
          checkpoint_file,
          compress = TRUE
        )
        cat("  - Finished H-JADE bootstrap ", bb, " / ", B_boot, "\n", sep = "")
      }
    }
  }

  n_success <- colSums(is.finite(boot_mat))
  boot_var <- c(
    beta12 = if (n_success["beta12"] >= 5L) var(boot_mat[, "beta12"], na.rm = TRUE) else NA_real_,
    beta21 = if (n_success["beta21"] >= 5L) var(boot_mat[, "beta21"], na.rm = TRUE) else NA_real_
  )
  boot_se <- sqrt(boot_var)

  result <- list(
    point = point,
    boot_estimates = boot_mat,
    boot_errors = boot_errors,
    variance = boot_var,
    se = boot_se,
    n_success = n_success,
    boot_block_length = prep$l_global
  )

  rng_after_boot <- .Random.seed
  save_cache(
    final_boot_file,
    boot_sig,
    result = result,
    rng_after_boot = rng_after_boot
  )
  if (file.exists(checkpoint_file)) unlink(checkpoint_file)

  fwrite(
    data.table(
      replicate = seq_len(B_boot),
      beta12 = boot_mat[, "beta12"],
      beta21 = boot_mat[, "beta21"],
      error = boot_errors
    ),
    file.path(out_dir, paste0(a$pair_id, "_HJADE_bootstrap_estimates.csv"))
  )

  result
}

# ------------------------------------------------------------
# 9. Direction-specific conventional MR + RAPS
# ------------------------------------------------------------
extract_or_cache_direction_data <- function(exposure_id, outcome_id, direction_id) {
  cache_dir <- file.path(cache_root, "MR_API")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  sig <- paste(
    "MRdata_v2",
    exposure_id, outcome_id,
    "p1", p_threshold_mr,
    "r2", clump_r2_mr,
    "kb", clump_kb_mr,
    "proxies_TRUE",
    "harmonise", harmonise_action,
    "TwoSampleMR", as.character(utils::packageVersion("TwoSampleMR")),
    sep = "|"
  )
  cache_file <- file.path(cache_dir, paste0(direction_id, ".rds"))
  z <- read_cache_if_match(cache_file, sig, force = force_requery_mr)
  if (!is.null(z)) {
    cat("  [CACHE] MR harmonised panel: ", direction_id, "\n", sep = "")
    return(z)
  }

  exp_dat <- tryCatch(
    TwoSampleMR::extract_instruments(
      outcomes = exposure_id,
      p1 = p_threshold_mr,
      r2 = clump_r2_mr,
      kb = clump_kb_mr
    ),
    error = function(e) e
  )
  if (inherits(exp_dat, "error") || is.null(exp_dat) || nrow(exp_dat) == 0L) {
    msg <- if (inherits(exp_dat, "error")) conditionMessage(exp_dat) else "No instruments found"
    return(list(
      signature = sig,
      dat = NULL,
      diagnostics = data.frame(
        direction_id = direction_id,
        exposure_id = exposure_id,
        outcome_id = outcome_id,
        extracted_instruments_n = 0L,
        outcome_rows_n = 0L,
        proxy_rows_n = 0L,
        harmonised_full_n = 0L,
        harmonised_final_n = 0L,
        extraction_error = msg,
        stringsAsFactors = FALSE
      )
    ))
  }

  out_dat <- tryCatch(
    TwoSampleMR::extract_outcome_data(
      snps = exp_dat$SNP,
      outcomes = outcome_id,
      proxies = TRUE
    ),
    error = function(e) e
  )
  if (inherits(out_dat, "error") || is.null(out_dat) || nrow(out_dat) == 0L) {
    msg <- if (inherits(out_dat, "error")) conditionMessage(out_dat) else "No outcome data found"
    return(list(
      signature = sig,
      dat = NULL,
      diagnostics = data.frame(
        direction_id = direction_id,
        exposure_id = exposure_id,
        outcome_id = outcome_id,
        extracted_instruments_n = nrow(exp_dat),
        outcome_rows_n = 0L,
        proxy_rows_n = 0L,
        harmonised_full_n = 0L,
        harmonised_final_n = 0L,
        extraction_error = msg,
        stringsAsFactors = FALSE
      )
    ))
  }

  proxy_rows_n <- if ("proxy.outcome" %in% names(out_dat)) {
    sum(out_dat$proxy.outcome %in% TRUE, na.rm = TRUE)
  } else 0L

  harm_full <- TwoSampleMR::harmonise_data(
    exposure_dat = exp_dat,
    outcome_dat = out_dat,
    action = harmonise_action
  )
  dat <- subset(harm_full, mr_keep == TRUE)

  diagnostics <- data.frame(
    direction_id = direction_id,
    exposure_id = exposure_id,
    outcome_id = outcome_id,
    extracted_instruments_n = nrow(exp_dat),
    outcome_rows_n = nrow(out_dat),
    proxy_rows_n = proxy_rows_n,
    harmonised_full_n = nrow(harm_full),
    harmonised_final_n = nrow(dat),
    extraction_error = NA_character_,
    stringsAsFactors = FALSE
  )

  save_cache(
    cache_file,
    sig,
    dat = dat,
    diagnostics = diagnostics
  )
  list(signature = sig, dat = dat, diagnostics = diagnostics)
}

run_mr_direction <- function(exposure_id,
                             outcome_id,
                             exposure_name,
                             outcome_name,
                             beta_name,
                             pair_id) {
  direction_id <- paste0(pair_id, "__", exposure_name, "_to_", outcome_name)
  d <- extract_or_cache_direction_data(exposure_id, outcome_id, direction_id)

  expected_methods <- data.table(
    method = c("IVW", "MR-Egger", "Weighted median", "RAPS")
  )

  if (is.null(d$dat) || nrow(d$dat) < 3L) {
    out <- expected_methods[, .(
      method,
      direction = paste0(exposure_name, " -> ", outcome_name),
      beta_name = beta_name,
      estimate = NA_real_,
      variance = NA_real_,
      se = NA_real_,
      pval = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      nsnp = if (is.null(d$dat)) 0L else nrow(d$dat),
      boot_success = NA_real_,
      boot_block_length = NA_real_
    )]
    return(list(results = out, diagnostics = d$diagnostics))
  }

  # Do not alter TwoSampleMR tuning. RAPS is appended to the same mr() call and
  # therefore uses default_parameters(), just like the other methods use their
  # current package defaults.
  res_raw <- tryCatch(
    quiet_value(TwoSampleMR::mr(
      d$dat,
      parameters = TwoSampleMR::default_parameters(),
      method_list = mr_methods
    )),
    error = function(e) e
  )

  if (inherits(res_raw, "error")) {
    d$diagnostics$analysis_error <- conditionMessage(res_raw)
    out <- expected_methods[, .(
      method,
      direction = paste0(exposure_name, " -> ", outcome_name),
      beta_name = beta_name,
      estimate = NA_real_, variance = NA_real_, se = NA_real_, pval = NA_real_,
      ci_lower = NA_real_, ci_upper = NA_real_, nsnp = nrow(d$dat),
      boot_success = NA_real_, boot_block_length = NA_real_
    )]
    return(list(results = out, diagnostics = d$diagnostics))
  }

  # Be compatible with TwoSampleMR versions returning either a data.frame or
  # a list containing $mr.
  if (is.list(res_raw) && !is.data.frame(res_raw) && !is.null(res_raw$mr)) {
    res_df <- res_raw$mr
  } else {
    res_df <- res_raw
  }
  res_dt <- as.data.table(res_df)

  out <- data.table(
    method_original = res_dt$method,
    method = standardize_mr_method(res_dt$method),
    direction = paste0(exposure_name, " -> ", outcome_name),
    beta_name = beta_name,
    estimate = res_dt$b,
    se = res_dt$se,
    pval = res_dt$pval,
    nsnp = res_dt$nsnp
  )
  out <- out[!is.na(method)]
  if (nrow(out) > 0L) out <- out[, .SD[1], by = method]

  out <- merge(expected_methods, out, by = "method", all.x = TRUE, sort = FALSE)
  out[, variance := se^2]
  out[, ci_lower := estimate - qnorm(0.975) * se]
  out[, ci_upper := estimate + qnorm(0.975) * se]
  out[, boot_success := NA_real_]
  out[, boot_block_length := NA_real_]

  out <- out[, .(
    method, direction, beta_name, estimate, variance, se, pval,
    ci_lower, ci_upper, nsnp, boot_success, boot_block_length
  )]

  list(results = out, diagnostics = d$diagnostics)
}

# ------------------------------------------------------------
# 10. Run one pair
# ------------------------------------------------------------
run_one_pair <- function(a) {
  cat("\n============================================================\n")
  cat("PAIR: ", a$pair_label, " [", a$pair_id, "]\n", sep = "")
  cat("trait1 = ", a$trait1_display, "; trait2 = ", a$trait2_display, "\n", sep = "")
  cat("============================================================\n")

  panel <- build_hjade_panel(a)
  dt_hjade <- panel$dt_hjade
  prep <- prepare_hjade_objects(dt_hjade)

  cat("  - Final H-JADE SNPs: ", prep$n_total, "\n", sep = "")
  cat("  - MBB block length: ", prep$l_global, "\n", sep = "")

  hjade_boot <- run_hjade_with_checkpoint(a, prep, panel$panel_signature)
  hjade_point <- hjade_boot$point

  hjade_results <- data.table(
    method = "H-JADE",
    direction = c(
      paste0(a$trait2_display, " -> ", a$trait1_display),
      paste0(a$trait1_display, " -> ", a$trait2_display)
    ),
    beta_name = c("beta12", "beta21"),
    estimate = c(hjade_point["beta12"], hjade_point["beta21"]),
    variance = c(hjade_boot$variance["beta12"], hjade_boot$variance["beta21"]),
    se = c(hjade_boot$se["beta12"], hjade_boot$se["beta21"]),
    pval = 2 * pnorm(-abs(
      c(hjade_point["beta12"], hjade_point["beta21"]) /
        c(hjade_boot$se["beta12"], hjade_boot$se["beta21"])
    )),
    nsnp = prep$n_total,
    boot_success = c(
      hjade_boot$n_success["beta12"],
      hjade_boot$n_success["beta21"]
    ),
    boot_block_length = hjade_boot$boot_block_length
  )
  hjade_results[, `:=`(
    ci_lower = estimate - qnorm(0.975) * se,
    ci_upper = estimate + qnorm(0.975) * se
  )]

  # Run conventional MR immediately after this pair's MBB, matching the
  # established per-pair script ordering. RAPS is simply appended last.
  mr_1_to_2 <- run_mr_direction(
    exposure_id = a$trait1_id,
    outcome_id = a$trait2_id,
    exposure_name = a$trait1_display,
    outcome_name = a$trait2_display,
    beta_name = "beta21",
    pair_id = a$pair_id
  )
  mr_2_to_1 <- run_mr_direction(
    exposure_id = a$trait2_id,
    outcome_id = a$trait1_id,
    exposure_name = a$trait2_display,
    outcome_name = a$trait1_display,
    beta_name = "beta12",
    pair_id = a$pair_id
  )

  mr_results <- rbind(mr_2_to_1$results, mr_1_to_2$results, fill = TRUE)
  final_results <- rbind(
    mr_results,
    hjade_results[, .(
      method, direction, beta_name, estimate, variance, se, pval,
      ci_lower, ci_upper, nsnp, boot_success, boot_block_length
    )],
    fill = TRUE
  )

  final_results[, `:=`(
    pair_id = a$pair_id,
    pair = a$pair_label,
    trait1 = a$trait1_display,
    trait2 = a$trait2_display,
    trait1_id = a$trait1_id,
    trait2_id = a$trait2_id
  )]
  setcolorder(final_results, c(
    "pair_id", "pair", "trait1", "trait2", "trait1_id", "trait2_id",
    "method", "direction", "beta_name", "estimate", "variance", "se",
    "pval", "ci_lower", "ci_upper", "nsnp", "boot_success",
    "boot_block_length"
  ))

  pair_result_file <- file.path(
    out_dir,
    paste0(a$pair_id, "_HJADE_MR_RAPS_results.csv")
  )
  fwrite(final_results, pair_result_file)

  hdiag <- panel$diagnostics
  hdiag$boot_B <- B_boot
  hdiag$boot_block_length <- prep$l_global
  hdiag$boot_success_beta12 <- hjade_boot$n_success["beta12"]
  hdiag$boot_success_beta21 <- hjade_boot$n_success["beta21"]
  hdiag$hjade_md5 <- hjade_md5

  mrdiag <- rbind(
    transform(mr_2_to_1$diagnostics,
              pair_id = a$pair_id,
              pair = a$pair_label,
              direction = paste0(a$trait2_display, " -> ", a$trait1_display)),
    transform(mr_1_to_2$diagnostics,
              pair_id = a$pair_id,
              pair = a$pair_label,
              direction = paste0(a$trait1_display, " -> ", a$trait2_display))
  )

  # Drop the very large H-JADE prepared objects before the next pair.
  rm(prep, dt_hjade)
  gc()

  list(results = final_results, hjade_diag = hdiag, mr_diag = mrdiag)
}

# ------------------------------------------------------------
# 11. Run all three pairs
# ------------------------------------------------------------
all_pair_results <- list()
all_hjade_diag <- list()
all_mr_diag <- list()

for (ii in seq_len(nrow(PAIR_MANIFEST))) {
  a <- PAIR_MANIFEST[ii, , drop = FALSE]
  z <- run_one_pair(a)
  all_pair_results[[a$pair_id]] <- z$results
  all_hjade_diag[[a$pair_id]] <- z$hjade_diag
  all_mr_diag[[a$pair_id]] <- z$mr_diag
}

all_results <- rbindlist(all_pair_results, use.names = TRUE, fill = TRUE)
hjade_diag_all <- rbindlist(all_hjade_diag, use.names = TRUE, fill = TRUE)
mr_diag_all <- rbindlist(all_mr_diag, use.names = TRUE, fill = TRUE)

# Stable ordering: pair -> direction as trait1->trait2 then trait2->trait1 -> method.
method_levels <- c("IVW", "MR-Egger", "Weighted median", "RAPS", "H-JADE")
direction_levels <- unlist(lapply(seq_len(nrow(PAIR_MANIFEST)), function(i) {
  a <- PAIR_MANIFEST[i, ]
  c(
    paste0(a$trait1_display, " -> ", a$trait2_display),
    paste0(a$trait2_display, " -> ", a$trait1_display)
  )
}))

all_results[, pair_order := match(pair_id, PAIR_MANIFEST$pair_id)]
all_results[, direction_order := match(direction, direction_levels)]
all_results[, method_order := match(method, method_levels)]
setorder(all_results, pair_order, direction_order, method_order)
all_results[, c("pair_order", "direction_order", "method_order") := NULL]

fwrite(all_results, file.path(out_dir, "REALDATA_all3_HJADE_MR_RAPS_results.csv"))
fwrite(hjade_diag_all, file.path(out_dir, "SUPP_HJADE_preprocessing_diagnostics.csv"))
fwrite(mr_diag_all, file.path(out_dir, "SUPP_MR_RAPS_preprocessing_diagnostics.csv"))

# ------------------------------------------------------------
# 12. Summary data and forest plot
# ------------------------------------------------------------
# Reviewer-facing main figure: all five estimators with point estimates and 95% CIs.
main_input <- copy(all_results)
main_input[, direction_display := direction]

fwrite(
  main_input,
  file.path(out_dir, "MAIN_realdata_forest_plot_input.csv")
)
fwrite(
  all_results,
  file.path(out_dir, "MAIN_realdata_effect_estimates_table_input.csv")
)

plot_dat <- as.data.frame(main_input)
plot_dat$method_plot <- factor(
  plot_dat$method,
  levels = c("Weighted median", "MR-Egger", "IVW", "RAPS", "H-JADE")
)
plot_dat$direction_facet <- factor(plot_dat$direction, levels = direction_levels)

p_main <- ggplot(
  plot_dat,
  aes(x = estimate, y = method_plot)
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.18, linewidth = 0.45) +
  geom_point(size = 1.8) +
  facet_wrap(~ direction_facet, ncol = 2, scales = "free_x") +
  labs(x = "Estimate (95% CI)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(
    strip.text = element_text(size = 9),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(
  file.path(out_dir, "MAIN_realdata_forest_plot.pdf"),
  p_main,
  width = 7.2,
  height = 8.2,
  units = "in"
)
ggsave(
  file.path(out_dir, "MAIN_realdata_forest_plot.png"),
  p_main,
  width = 7.2,
  height = 8.2,
  units = "in",
  dpi = 300
)

# ------------------------------------------------------------
# 13. Supplement complete result table inputs + TeX source
# ------------------------------------------------------------
supp_input <- copy(all_results)
fwrite(
  supp_input,
  file.path(out_dir, "SUPP_complete_estimation_results_input.csv")
)

fmt_num <- function(x, digits = 3L) {
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "NA")
}
fmt_p_tex <- function(p) {
  out <- rep("NA", length(p))
  ok <- is.finite(p)
  if (!any(ok)) return(out)
  p2 <- p[ok]
  normal <- p2 >= 0.001
  vals <- character(length(p2))
  vals[normal] <- formatC(p2[normal], format = "f", digits = 3)
  if (any(!normal)) {
    sci <- formatC(p2[!normal], format = "e", digits = 2)
    parts <- strsplit(sci, "e", fixed = TRUE)
    vals[!normal] <- vapply(parts, function(z) {
      mant <- as.numeric(z[1])
      expo <- as.integer(z[2])
      paste0("$", formatC(mant, format = "f", digits = 2), " \\times 10^{", expo, "}$")
    }, character(1))
  }
  out[ok] <- vals
  out
}

tex_escape <- function(x) {
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x
}

tex_lines <- c(
  "% Created by realdata_hjade.R",
  "\\begin{landscape}",
  "\\begin{table}[p]",
  "\\centering",
  "\\caption{Complete estimation results in the three real-data applications.}",
  "\\label{tab:supp_real_data_results}",
  "\\small",
  "\\setlength{\\tabcolsep}{2.6pt}",
  "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lllrrrrc}",
  "\\toprule",
  "Pair & Direction & Method & Variants & Estimate & SE & $p$-value & 95\\% CI \\\\",
  "\\midrule"
)

for (i in seq_len(nrow(supp_input))) {
  r <- supp_input[i]
  pair_cell <- if (i == 1L || supp_input$pair[i] != supp_input$pair[i - 1L]) r$pair else ""
  direction_cell <- if (i == 1L || supp_input$direction[i] != supp_input$direction[i - 1L]) r$direction else ""
  direction_tex <- gsub(" -> ", " $\\rightarrow$ ", direction_cell, fixed = TRUE)
  ci_tex <- if (is.finite(r$ci_lower) && is.finite(r$ci_upper)) {
    paste0("[", fmt_num(r$ci_lower), ",", fmt_num(r$ci_upper), "]")
  } else "NA"
  line <- paste0(
    pair_cell, " & ", direction_tex, " & ", r$method, " & ",
    format(r$nsnp, big.mark = ",", scientific = FALSE, trim = TRUE), " & ",
    fmt_num(r$estimate), " & ", fmt_num(r$se), " & ",
    fmt_p_tex(r$pval), " & ", ci_tex, " \\\\"
  )
  tex_lines <- c(tex_lines, line)
}

tex_lines <- c(
  tex_lines,
  "\\bottomrule",
  "\\end{tabular*}",
  "\\begin{minipage}{0.98\\linewidth}",
  "\\footnotesize",
  "For IVW, MR-Egger, the weighted median and RAPS, `Variants' is the number of selected, clumped and harmonised instruments used in that direction. For H-JADE, it is the number of variants in the final H-JADE analysis panel under the prespecified real-data preprocessing.",
  "\\end{minipage}",
  "\\end{table}",
  "\\end{landscape}"
)
writeLines(tex_lines, file.path(out_dir, "SUPP_complete_estimation_results.tex"))

# ------------------------------------------------------------
# 14. Provenance
# ------------------------------------------------------------
provenance <- c(
  "Three-pair real-data H-JADE + conventional MR + RAPS analysis",
  paste0("Run date: ", Sys.Date()),
  "",
  "H-JADE statistical settings (unchanged from established workflow):",
  paste0("  random_clump_seed = ", random_clump_seed),
  paste0("  clump_kb_hjade = ", clump_kb_hjade),
  paste0("  clump_r2_hjade = ", clump_r2_hjade),
  paste0("  clump_p1 = clump_p2 = ", clump_p_hjade),
  paste0("  LD-score trimming = [", ldscore_trim_probs[1], ", ", ldscore_trim_probs[2], "] quantiles"),
  paste0("  max_iter_hjade = ", max_iter_hjade),
  paste0("  B_boot = ", B_boot),
  paste0("  MBB block length = round(", boot_block_length_multiplier, " * N^(1/3))"),
  paste0("  boot_seed = ", boot_seed),
  paste0("  H-JADE source MD5 = ", hjade_md5),
  "",
  "Direction-specific MR/RAPS settings:",
  paste0("  p1 = ", p_threshold_mr),
  paste0("  r2 = ", clump_r2_mr),
  paste0("  kb = ", clump_kb_mr),
  "  outcome proxies = TRUE (TwoSampleMR defaults otherwise unchanged)",
  paste0("  harmonise_data action = ", harmonise_action),
  paste0("  methods = ", paste(mr_methods, collapse = ", ")),
  "  RAPS uses TwoSampleMR::default_parameters() (no custom retuning).",
  "",
  "Computational-only optimisations:",
  "  - first formal run preserves the established two-stage VCF processing",
  "  - small VCF-ID caches and final H-JADE panels are stored for fast reruns",
  "  - final H-JADE panels are cached with parameter/file signatures",
  paste0("  - H-JADE Sigma storage = ", if (hjade_supports_sigma_array) "2x2xN array" else "list fallback"),
  "  - H-JADE X and per-SNP covariance values are constructed once per pair",
  "  - chromosome rows/block lengths are precomputed once per pair",
  "  - bootstrap avoids copying the full data.table and rebuilding all covariance matrices",
  paste0("  - bootstrap checkpoint every ", checkpoint_every, " replicates; RNG state is saved/restored"),
  "",
  "Software:",
  paste0("  R: ", R.version.string),
  paste0("  data.table: ", as.character(utils::packageVersion("data.table"))),
  paste0("  TwoSampleMR: ", as.character(utils::packageVersion("TwoSampleMR"))),
  paste0("  ieugwasr: ", as.character(utils::packageVersion("ieugwasr"))),
  paste0("  mr.raps: ", as.character(utils::packageVersion("mr.raps"))),
  paste0("  ggplot2: ", as.character(utils::packageVersion("ggplot2")))
)
writeLines(provenance, file.path(out_dir, "REALDATA_implementation_provenance.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "REALDATA_sessionInfo.txt"))

cat("\n============================================================\n")
cat("ALL THREE REAL-DATA PAIRS FINISHED\n")
cat("Output directory:\n  ", out_dir, "\n", sep = "")
cat("Key outputs:\n")
cat("  BMI_T2D_HJADE_MR_RAPS_results.csv\n")
cat("  DEPRESSIO_IBD_HJADE_MR_RAPS_results.csv\n")
cat("  T2D_HYPERTENSION_HJADE_MR_RAPS_results.csv\n")
cat("  REALDATA_all3_HJADE_MR_RAPS_results.csv\n")
cat("  MAIN_realdata_forest_plot.pdf / .png\n")
cat("  MAIN_realdata_forest_plot_input.csv\n")
cat("  SUPP_complete_estimation_results_input.csv\n")
cat("  SUPP_complete_estimation_results.tex\n")
cat("  SUPP_HJADE_preprocessing_diagnostics.csv\n")
cat("  SUPP_MR_RAPS_preprocessing_diagnostics.csv\n")
cat("============================================================\n")
  }, envir = envir)
}

real_hjade_plot <- function(envir = .GlobalEnv) {
  evalq({
# Final main-paper forest plot for the real-data analysis
#
# This task uses the CSV generated by real_hjade_analysis() and creates
# the PDF/PNG used in the manuscript. It deliberately contains no statistical
# recomputation: only ordering, labels and figure styling are changed.
#
# Usage:
#   1. Set out_dir to the folder containing MAIN_realdata_forest_plot_input.csv.
#   2. bimr_run("real_hjade_plot")
#

library(data.table)
library(ggplot2)
library(grid)

if (!exists("out_dir")) {
  out_dir <- file.path(getwd(), "outputs", "real_data", "main")
}

infile <- file.path(out_dir, "MAIN_realdata_forest_plot_input.csv")
if (!file.exists(infile)) {
  stop("Cannot find: ", infile)
}

plot_dat <- fread(infile)

method_levels <- c(
  "Weighted median",
  "MR-Egger",
  "IVW",
  "RAPS",
  "H-JADE"
)

direction_levels <- c(
  "BMI -> T2D",
  "T2D -> BMI",
  "Depression -> IBD",
  "IBD -> Depression",
  "T2D -> Hypertension",
  "Hypertension -> T2D"
)

direction_labels <- c(
  "BMI -> T2D"          = "BMI \u2192 T2D",
  "T2D -> BMI"          = "T2D \u2192 BMI",
  "Depression -> IBD"   = "Depression \u2192 IBD",
  "IBD -> Depression"   = "IBD \u2192 Depression",
  "T2D -> Hypertension" = "T2D \u2192 Hypertension",
  "Hypertension -> T2D" = "Hypertension \u2192 T2D"
)

plot_dat[, method_plot := factor(method, levels = method_levels)]
plot_dat[, direction_facet := factor(
  direction,
  levels = direction_levels,
  labels = direction_labels
)]

p_main <- ggplot(plot_dat, aes(x = estimate, y = method_plot)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    alpha = 0.65
  ) +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper),
    height = 0.16,
    linewidth = 0.45
  ) +
  geom_point(size = 1.9) +
  facet_wrap(~ direction_facet, ncol = 2, scales = "free_x") +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.08))) +
  labs(x = "Estimate (95% CI)", y = NULL) +
  theme_classic(base_size = 10.5) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "plain",
      size = 10.5,
      margin = margin(b = 4)
    ),
    axis.title.x = element_text(size = 10.5, margin = margin(t = 7)),
    axis.text.x = element_text(size = 9.0),
    axis.text.y = element_text(size = 9.5, margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing.x = unit(1.15, "lines"),
    panel.spacing.y = unit(1.35, "lines"),
    plot.margin = margin(5, 7, 4, 5)
  )

# cairo_pdf gives more reliable embedding of the Unicode arrow on Windows.
ggsave(
  filename = file.path(out_dir, "fig_realdata_forest.pdf"),
  plot = p_main,
  device = grDevices::cairo_pdf,
  width = 7.2,
  height = 7.5,
  units = "in"
)

ggsave(
  filename = file.path(out_dir, "fig_realdata_forest.png"),
  plot = p_main,
  width = 7.2,
  height = 7.5,
  units = "in",
  dpi = 400
)

cat("Saved:\n")
cat("  ", file.path(out_dir, "fig_realdata_forest.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "fig_realdata_forest.png"), "\n", sep = "")
  }, envir = envir)
}
