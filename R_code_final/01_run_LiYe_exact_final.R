# ============================================================
# Li--Ye Focusing real-data EXACT-SNP sensitivity -- LOCAL GWAS-VCF + LOCAL 1KG EUR
# Final version
# ============================================================
#
# This runner avoids the OpenGWAS top-hit API restriction p <= 0.01.
# It uses the user's complete local GWAS-VCF files to implement the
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
#   R_code_final/Focused-main.R
#
# IMPORTANT FIDELITY CHOICES
# 1) Source authors' Focused-main.R unchanged.
# 2) For EACH direction separately:
#       local exposure GWAS
#       -> rough screen p < 0.05
#       -> PLINK clumping with p1 = 1e-5, r2 = 0.001, 10,000 kb
#       -> exact lookup of retained rsids in local outcome GWAS
#       -> TwoSampleMR harmonisation
#       -> Focusing.
# 3) The published rough screen p<0.05 is implemented and audited exactly.
#    For the PLINK call itself we pass only the p<=1e-5 index-eligible SNPs.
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
#    The authors' Focused-main.R is not edited.
#
# The VCF parser is streaming/chunked. It does NOT load the complete VCF
# into memory and does NOT require .tbi files.
# ============================================================

options(stringsAsFactors = FALSE)

LIYE_CODE_DIR <- file.path(getwd(), "R_code_final")
source(file.path(LIYE_CODE_DIR, "00_LiYe_config.R"))

# ------------------------------------------------------------
# 0. User settings
# ------------------------------------------------------------

raw_dir <- LIYE_RAW_DIR
ref_dir <- LIYE_REF_DIR
li_ye_repo_dir <- LIYE_CODE_DIR

focused_main <- LIYE_FOCUSED_MAIN
expected_focused_main_md5 <- LIYE_FOCUSED_MAIN_MD5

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

if (!file.exists(focused_main)) {
  stop("Cannot find Focused-main.R at: ", focused_main)
}
observed_focused_md5 <- unname(as.character(tools::md5sum(focused_main)))
if (!identical(tolower(observed_focused_md5), tolower(expected_focused_main_md5))) {
  stop(
    "Focused-main.R checksum mismatch.\n",
    "Expected: ", expected_focused_main_md5, "\n",
    "Observed: ", observed_focused_md5, "\n",
    "Use the unmodified authors' file."
  )
}
source(focused_main, local = TRUE)

if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function")) {
  stop("Expected Focusing functions were not found after sourcing Focused-main.R.")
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
  # We verify the user's ACTUAL file declares that meaning before any analysis.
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
  # released code's empirical x1.2 multiplier. We preserve the released
  # implementation as PRIMARY and record the literal paper-algorithm result
  # on the same focused set so that this source discrepancy is auditable.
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
  # Remove one obsolete artifact from earlier four-spec development runs,
  # if it happens to exist in this output location. The final workflow does
  # not run Focused Median at tau_f=1.2.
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
      # IMPORTANT COMPUTATIONAL EQUIVALENCE:
      # The p<0.05 rough screen above is retained exactly for fidelity/audit.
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
  paste0("  Focused-main.R MD5 = ", observed_focused_md5),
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
