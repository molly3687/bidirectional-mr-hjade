# Load with source("realdata_focusing.R"); then call real_focusing_analysis()
.project_dir <- local({
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- Filter(function(x) is.character(x) && length(x) == 1L &&
                    !is.na(x) && nzchar(x) && file.exists(x), paths)
  if (!length(paths)) stop("Use source() to load this analysis script.")
  dirname(normalizePath(paths[[length(paths)]], winslash = "/", mustWork = TRUE))
})
if (!identical(normalizePath(getwd(), winslash = "/"), .project_dir)) {
  setwd(.project_dir)
}

real_focusing_analysis <- function(envir = .GlobalEnv) {
  evalq({
# Real-data Fo-IVW and Fo-Median comparisons for three GWAS pairs.
# The Li--Ye test functions are included in focusing.R.

# -------------------- CONFIGURATION: EDIT HERE ONLY --------------------------
work_dir <- Sys.getenv("BIMR_DATA_DIR", unset = "D:/biMR_data")
if (!dir.exists(work_dir)) stop("Data directory not found: ", work_dir)
vcf_dir  <- file.path(work_dir, "raw_data")
plink_exe <- file.path(work_dir, "plink.exe")
eur_bfile <- file.path(work_dir, "ref", "EUR")
focused_main_file <- file.path(.project_dir, "focusing.R")

trait_pairs <- data.frame(
  pair_id = c("LDL_CHD", "APOB_CHD", "TG_T2D"),
  trait1 = c("LDL-C", "ApoB", "TG"),
  id1 = c("ieu-b-110", "ieu-b-108", "ieu-b-111"),
  trait2 = c("CHD", "CHD", "T2D"),
  id2 = c("finn-b-I9_CHD", "finn-b-I9_CHD", "finn-b-E4_DM2_STRICT"),
  stringsAsFactors = FALSE
)

# Custom file paths (optional).  If actual filenames are not <GWAS_ID>.vcf.gz,
# edit this named vector; otherwise leave it as is.
vcf_files <- c(
  "ieu-b-110"           = file.path(vcf_dir, "ieu-b-110.vcf.gz"),
  "ieu-b-108"           = file.path(vcf_dir, "ieu-b-108.vcf.gz"),
  "ieu-b-111"           = file.path(vcf_dir, "ieu-b-111.vcf.gz"),
  "finn-b-I9_CHD"       = file.path(vcf_dir, "finn-b-I9_CHD.vcf.gz"),
  "finn-b-E4_DM2_STRICT" = file.path(vcf_dir, "finn-b-E4_DM2_STRICT.vcf.gz")
)

candidate_p <- 0.05             # Exposure-side candidate threshold
index_p     <- 1e-5             # Exposure-side PLINK clump-index threshold
clump_r2    <- 0.001
clump_kb    <- 10000L
harmonise_action <- 2L
focus_taus_ivw <- c(1.2, 1.5)
focus_tau_median <- 1.5
B_median <- 10000L
random_seed <- 20261111L
confidence_level <- 0.95
median_weight_order <- -1

# Only variants with exact SNP matches in the two local GWAS are used.

# Results may be kept in memory only, or written to a dedicated directory.
save_results <- TRUE
output_dir <- file.path(dirname(.project_dir), "outputs", "real_data", "focusing")
vcf_chunk_lines <- 50000L   # bounded-memory streaming through gzip VCF
verbose <- TRUE
# -------------------- END CONFIGURATION --------------------------------------

required <- c("data.table", "TwoSampleMR")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse=", "))
suppressPackageStartupMessages(library(data.table))

all_ids <- unique(c(trait_pairs$id1, trait_pairs$id2))
if (!all(all_ids %in% names(vcf_files))) stop("vcf_files must name every GWAS ID.")
missing_vcfs <- vcf_files[all_ids][!file.exists(vcf_files[all_ids])]
if (length(missing_vcfs)) stop("Missing local GWAS VCFs:\n", paste(missing_vcfs, collapse="\n"))
if (!file.exists(plink_exe)) stop("Missing PLINK executable: ", plink_exe)
if (!file.exists(focused_main_file)) {
  stop("Cannot find the focusing module: ", focused_main_file)
}
focused_env <- new.env(parent = .GlobalEnv)
source(focused_main_file, local = focused_env, chdir = FALSE)
for (f in c("Focused.ivw.test", "Focused.med.test", "Boot.med")) {
  if (!exists(f, envir = focused_env, mode = "function", inherits = FALSE)) {
    stop("Missing official focusing function: ", f)
  }
}
focused_main_md5 <- unname(tools::md5sum(focused_main_file))

if (!all(file.exists(paste0(eur_bfile, c(".bed", ".bim", ".fam"))))) {
  stop("Missing EUR reference .bed/.bim/.fam at ", eur_bfile)
}
stopifnot(candidate_p > index_p, index_p > 0, clump_r2 > 0,
          clump_r2 < 1, B_median >= 1, vcf_chunk_lines >= 1000)
if (save_results) dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

msg <- function(...) if (isTRUE(verbose)) cat(..., "\n", sep="")

# Parse only relevant FORMAT fields, keeping bounded RAM even for >10M rows.
# Genome-wide association VCFs generally use a common FORMAT schema, but the
# implementation handles multiple schemas in the same input file.
parse_format <- function(sample_values, format_values, required_keys) {
  ans <- lapply(required_keys, function(k) rep(NA_character_, length(sample_values)))
  names(ans) <- required_keys
  for (fmt in unique(format_values)) {
    ii <- which(!is.na(format_values) & format_values == fmt)
    if (!length(ii)) next
    schema <- strsplit(fmt, ":", fixed=TRUE)[[1]]
    idx <- match(required_keys, schema)
    if (all(is.na(idx))) next
    zz <- data.table::tstrsplit(sample_values[ii], ":", fixed=TRUE, fill=NA_character_)
    for (key in required_keys) {
      j <- idx[match(key, required_keys)]
      if (!is.na(j) && j <= length(zz)) ans[[key]][ii] <- zz[[j]]
    }
  }
  ans
}

# Safely parse the ID/ES/SE/LP/AF fields from the VCF in chunks.  In
# 'exposure' mode, retain only rows with association p < candidate_p.
# In 'target' mode, retain all association rows for the specified SNP IDs.
read_vcf <- function(path, mode=c("exposure", "target"), target_snps=NULL) {
  mode <- match.arg(mode)
  if (mode=="target" && !length(target_snps)) return(data.table())
  target_ids <- if (mode=="target") unique(as.character(target_snps)) else character()
  con <- gzfile(path, open="rt")
  on.exit(close(con), add=TRUE)
  repeat {
    s <- readLines(con, n=1L, warn=FALSE)
    if (!length(s)) stop("VCF header missing #CHROM: ", path)
    if (startsWith(s, "#CHROM")) {
      h <- strsplit(s, "\t", fixed=TRUE)[[1]]
      break
    }
  }
  if (length(h) < 10L) stop("VCF sample association column missing: ", path)
  out <- list(); k <- 0L; chunks <- 0L
  repeat {
    lines <- readLines(con, n=vcf_chunk_lines, warn=FALSE)
    if (!length(lines)) break
    chunks <- chunks + 1L
    tt <- data.table::fread(text=paste(lines, collapse="\n"),
                            header=FALSE, sep="\t",
                            select=c(1L,2L,3L,4L,5L,8L,9L,10L),
                            colClasses="character", showProgress=FALSE,
                            fill=TRUE, data.table=TRUE)
    if (!nrow(tt)) next
    setnames(tt, c("CHR","POS","SNP","REF","ALT","INFO","FORMAT","SAMPLE"))
    if (mode=="target") {
      tt <- tt[SNP %chin% target_ids]
      if (!nrow(tt)) next
    }
    if (mode=="exposure") {
      f_lp <- parse_format(tt$SAMPLE, tt$FORMAT, c("LP"))$LP
      lp <- suppressWarnings(as.numeric(f_lp))
      keep <- !is.na(lp) & lp > -log10(candidate_p)
      if (!any(keep)) next
      tt <- tt[keep]
    }
    f <- parse_format(tt$SAMPLE, tt$FORMAT, c("ES","SE","LP","AF","SS"))
    af <- suppressWarnings(as.numeric(f$AF))
    if (anyNA(af)) {
      ind <- which(is.na(af))
      af_info <- sub("^.*(?:^|;)AF=([^;]+).*$", "\\1", tt$INFO[ind], perl=TRUE)
      af[ind] <- suppressWarnings(as.numeric(af_info))
    }
    lp <- suppressWarnings(as.numeric(f$LP))
    d <- data.table(
      SNP=as.character(tt$SNP), chr=as.character(tt$CHR),
      pos=suppressWarnings(as.numeric(tt$POS)),
      effect_allele=as.character(tt$ALT),
      other_allele=as.character(tt$REF),
      beta=suppressWarnings(as.numeric(f$ES)),
      se=suppressWarnings(as.numeric(f$SE)),
      eaf=af, pval=pmax(10^(-lp), .Machine$double.xmin),
      samplesize=suppressWarnings(as.numeric(f$SS))
    )
    # For exact allele harmonisation: restrict to biallelic A/C/G/T SNPs.
    d <- d[!is.na(SNP) & nzchar(SNP) &
           effect_allele %chin% c("A","C","G","T") &
           other_allele %chin% c("A","C","G","T") &
           is.finite(beta) & is.finite(se) & se > 0 &
           is.finite(pval) & pval >= 0 & pval <= 1]
    if (nrow(d)) {k <- k+1L; out[[k]] <- d}
    if (chunks %% 50L == 0L) msg("    ", basename(path), ": scanned ",
                                 format(chunks*vcf_chunk_lines, big.mark=","), " rows")
  }
  if (!length(out)) return(data.table())
  z <- rbindlist(out, use.names=TRUE)
  setorder(z, SNP, pval)
  unique(z, by="SNP")
}

# Use a local EUR reference for clumping.  PLINK clumps only strong index SNPs
# (p <= index_p); p2=candidate_p defines the broader screening candidates.
clump_exposure <- function(exposure_dt, id) {
  if (!nrow(exposure_dt)) return(character())
  keep <- exposure_dt[is.finite(pval) & pval <= candidate_p, .(SNP,P=pval)]
  if (!nrow(keep[P <= index_p])) return(character())
  td <- tempfile(pattern=paste0("focusing_",gsub("[^A-Za-z0-9]","_",id),"_"))
  dir.create(td)
  on.exit(unlink(td, recursive=TRUE, force=TRUE), add=TRUE)
  pfile <- file.path(td,"association.txt")
  fwrite(keep, pfile, sep="\t")
  prefix <- file.path(td,"clump")
  cmd <- c("--bfile", eur_bfile, "--clump", pfile,
           "--clump-snp-field", "SNP", "--clump-field", "P",
           "--clump-p1", format(index_p, scientific=TRUE),
           "--clump-p2", format(candidate_p, scientific=TRUE),
           "--clump-r2", as.character(clump_r2),
           "--clump-kb", as.character(clump_kb), "--out", prefix)
  stdout <- suppressWarnings(tryCatch(
    system2(plink_exe, args=cmd, stdout=TRUE, stderr=TRUE),
    error=function(e) e))
  file <- paste0(prefix,".clumped")
  if (!file.exists(file)) {
    details <- if (inherits(stdout,"error")) conditionMessage(stdout) else
      paste(tail(stdout,20),collapse="\n")
    stop("PLINK clumping produced no .clumped file for ",id,".\n",details)
  }
  cl <- fread(file, fill=TRUE, showProgress=FALSE)
  if (!"SNP" %in% names(cl)) stop("Malformed PLINK clumped output for ",id)
  unique(as.character(cl$SNP))
}

# For TwoSampleMR harmonise_data, avoid inferring the p-values again from z.
format_trait <- function(d, type, id, label) {
  if (!nrow(d)) return(NULL)
  raw <- as.data.frame(d)
  raw$id <- id
  raw$trait_name <- label
  withCallingHandlers(
    TwoSampleMR::format_data(dat=raw, type=type,
      snp_col="SNP", beta_col="beta", se_col="se", eaf_col="eaf",
      effect_allele_col="effect_allele", other_allele_col="other_allele",
      pval_col="pval", samplesize_col="samplesize",
      chr_col="chr", pos_col="pos", phenotype_col="trait_name"),
    warning=function(w) invokeRestart("muffleWarning"))
}

# Exact author functions are loaded above; no reimplementation is used.
# In the original source, |Vtau| <= 2 returns pval=0 and rej=TRUE by a
# separate test rule.  We distinguish this from a numerical p-value in output.
run_official_focusing <- function(method, tau, bx, by, sx, sy, p_candidates,
                                  seed = NULL) {
  if (p_candidates < 3L) stop("Need >=3 harmonised candidate SNPs")
  tau_s <- stats::qnorm(1 - 1 / p_candidates)
  args <- list(beta.out = by, beta.exp = bx, se.out = sy, se.exp = sx,
               tau.f = tau, tau.s = tau_s, alpha = confidence_level)
  if (method == "Fo-IVW") {
    z <- do.call(focused_env$Focused.ivw.test, args)
    statistic <- if (!is.null(z$IVW.focus)) as.numeric(z$IVW.focus) else NA_real_
  } else if (method == "Fo-Median") {
    args$weight.order <- median_weight_order
    args$Nbs <- B_median
    if (!is.null(seed)) set.seed(seed)
    z <- do.call(focused_env$Focused.med.test, args)
    statistic <- if (!is.null(z$Med.focus)) as.numeric(z$Med.focus) else NA_real_
  } else stop("Unknown focusing method: ", method)

  n_focus <- length(z$Vtau)
  raw_p <- if (length(z$pval) == 1L) as.numeric(z$pval) else NA_real_
  special_rule <- (n_focus <= 2L)
  # To avoid presenting the authors' special p=0 decision as a numerical
  # probability, put NA in p_value, retain original return in official_p_value.
  p_val <- if (special_rule) NA_real_ else raw_p
  display <- if (special_rule) {
    "author rule: <=2 focused SNPs (official p=0)"
  } else if (!is.finite(p_val)) {
    NA_character_
  } else if (method == "Fo-Median" && p_val == 0) {
    sprintf("< %.2g (0/%d simulations)", 1/B_median, B_median)
  } else if (p_val == 0) {
    "< 1e-16 (numerical underflow)"
  } else {
    format(p_val, digits = 6L, scientific = TRUE)
  }
  list(statistic = statistic, p_value = p_val, official_p_value = raw_p,
       p_display = display, focused = n_focus, tau_s = tau_s,
       reject = if (length(z$rej)==1L) as.logical(z$rej) else NA,
       status = if (special_rule) "author_small_focused_set_rule" else "ok")
}

# ----- 1. Exposure candidates and clumping: each unique VCF scanned once ----
exposure_leads <- list()
for (gwas_id in all_ids) {
  msg("\n[Exposure] ",gwas_id)
  cands <- read_vcf(vcf_files[[gwas_id]], mode="exposure")
  msg("  Candidates p<",candidate_p,": ",nrow(cands))
  ids <- clump_exposure(cands, gwas_id)
  msg("  Independent clump index SNPs: ",length(ids))
  exposure_leads[[gwas_id]] <- ids
  rm(cands); gc(verbose=FALSE)
}

# ----- 2. Exact associations: each unique VCF scanned only once more --------
union_snps <- unique(unlist(exposure_leads, use.names=FALSE))
msg("\nTotal union of clumped index SNPs across datasets: ",length(union_snps))
association_lookup <- list()
for (gwas_id in all_ids) {
  msg("\n[Association lookup] ",gwas_id)
  association_lookup[[gwas_id]] <- read_vcf(
    vcf_files[[gwas_id]], mode="target", target_snps=union_snps)
  msg("  Found ",nrow(association_lookup[[gwas_id]]), " exact SNPs")
}

# ----- 3. Six directional tests ---------------------------------------------
results <- list()
diagnostics <- list()
pointer <- 0L
for (ii in seq_len(nrow(trait_pairs))) {
  spec <- trait_pairs[ii, , drop=FALSE]
  for (reverse in c(FALSE,TRUE)) {
    exp_id <- if (!reverse) spec$id1 else spec$id2
    out_id <- if (!reverse) spec$id2 else spec$id1
    exp_name <- if (!reverse) spec$trait1 else spec$trait2
    out_name <- if (!reverse) spec$trait2 else spec$trait1
    direction <- paste0(exp_name," -> ",out_name)
    key <- paste0(spec$pair_id,"__",exp_id,"__",out_id)
    msg("\n================ ",direction," ================")
    ptr <- pointer+1L; pointer <- ptr
    res <- data.table(
      pair_id=spec$pair_id, direction=direction,
      exposure_id=exp_id, outcome_id=out_id,
      method=c("Fo-IVW (tau=1.2)", "Fo-IVW (tau=1.5)", "Fo-Median (tau=1.5)"),
      statistic=NA_real_, p_value=NA_real_, official_p_value=NA_real_,
      p_display=NA_character_, reject=NA,
      candidate_snps=0L, focused_snps=0L, tau_s=NA_real_,
      status="not_run")
    diag <- data.table(pair_id=spec$pair_id,direction=direction,
        exposure_id=exp_id,outcome_id=out_id,
        clumped_exposure_snps=length(exposure_leads[[exp_id]]),
        exact_outcome_matches=0L, proxy_outcome_matches=0L,
        harmonised_candidate_snps=0L, status="not_run")
    z <- tryCatch({
      lead <- exposure_leads[[exp_id]]
      if (length(lead) < 3L) stop("Too few clumped exposure index SNPs")
      xdt <- association_lookup[[exp_id]][SNP %chin% lead]
      ydt <- association_lookup[[out_id]][SNP %chin% lead]
      n_exact <- nrow(ydt)
      expo <- format_trait(xdt, "exposure", exp_id, exp_name)
      outcome <- format_trait(ydt,"outcome",out_id,out_name)
      n_proxy <- 0L
      if (is.null(expo) || is.null(outcome) || !nrow(outcome)) {
        stop("No exposure/outcome associations available for harmonisation")
      }
      harm <- TwoSampleMR::harmonise_data(exposure_dat=expo,
        outcome_dat=outcome,action=harmonise_action)
      harm <- harm[!is.na(harm$mr_keep) & harm$mr_keep, ,drop=FALSE]
      harm <- harm[!duplicated(harm$SNP),,drop=FALSE]
      good <- is.finite(harm$beta.exposure) & is.finite(harm$se.exposure) &
        is.finite(harm$beta.outcome) & is.finite(harm$se.outcome) &
        harm$se.exposure>0 & harm$se.outcome>0
      harm <- harm[good,,drop=FALSE]
      p_s <- nrow(harm)
      if (p_s < 3L) stop("Fewer than 3 harmonised candidate SNPs")
      bx <- harm$beta.exposure
      by <- harm$beta.outcome
      sx <- harm$se.exposure
      sy <- harm$se.outcome
      if (any(!is.finite(bx/sx)) || any(!is.finite(by/sy)) ||
          any(abs(bx) <= .Machine$double.eps)) {
        stop("Non-finite z-score or zero exposure effect in harmonised SNPs")
      }
      tests <- list(
        list(type="Fo-IVW", tau=focus_taus_ivw[1]),
        list(type="Fo-IVW", tau=focus_taus_ivw[2]),
        list(type="Fo-Median", tau=focus_tau_median)
      )
      for (j in seq_along(tests)) {
        test <- tests[[j]]
        zz <- tryCatch(run_official_focusing(
          test$type, test$tau, bx, by, sx, sy, p_s,
          seed=random_seed + 100L*ii + as.integer(reverse)
        ), error=function(e)e)
        if (inherits(zz,"error")) {
          res$status[j] <- paste0("ERROR: ", conditionMessage(zz))
        } else {
          res$statistic[j] <- zz$statistic
          res$p_value[j] <- zz$p_value
          res$official_p_value[j] <- zz$official_p_value
          res$p_display[j] <- zz$p_display
          res$focused_snps[j] <- zz$focused
          res$tau_s[j] <- zz$tau_s
          res$reject[j] <- zz$reject
          res$status[j] <- zz$status
        }
      }
      res$candidate_snps <- p_s
      diag$exact_outcome_matches <- n_exact
      diag$proxy_outcome_matches <- n_proxy
      diag$harmonised_candidate_snps <- p_s
      diag$status <- if (any(grepl("^ERROR:", res$status))) "partial_test_error" else "ok"
      msg("  Candidates: ",p_s,"; focused: ",
          paste(res$focused_snps,collapse=", "),"; p-values: ",
          paste(res$p_display,collapse=" / "))
      TRUE
    }, error=function(e) {
      res$status <<- paste0("ERROR: ", conditionMessage(e))
      diag$status <<- paste0("ERROR: ", conditionMessage(e))
      msg("  ERROR: ",conditionMessage(e))
      FALSE
    })
    results[[ptr]] <- res
    diagnostics[[ptr]] <- diag
    if (save_results) {
      fwrite(rbindlist(results,fill=TRUE),
             file.path(output_dir,"Focusing_3pairs_results.csv"))
      fwrite(rbindlist(diagnostics,fill=TRUE),
             file.path(output_dir,"Focusing_3pairs_diagnostics.csv"))
    }
  }
}

focus_results <- rbindlist(results,fill=TRUE)
focus_diagnostics <- rbindlist(diagnostics,fill=TRUE)
print(focus_results[,.(direction,method,p_display,candidate_snps,focused_snps,status)])
if (save_results) {
  provenance <- c(
    paste("Run date:",Sys.time()),
    "Framework: Li and Ye (2025), JRSSB, Eq. (8),(10),(11),(14)",
    "Focusing functions: Li--Ye reference functions included in focusing.R",
    paste("Focusing module:", normalizePath(focused_main_file, winslash="/")),
    paste("Focusing module MD5:", focused_main_md5),
    "Special source rule: <=2 focused SNPs yields official p=0, rej=TRUE.",
    "Output p_value is NA in this case, official_p_value retains 0.",
    "Fo-Median p=0 from 10000 Monte Carlo draws shown as <1/10000.",
    paste("Candidate exposure p <",candidate_p),
    paste("PLINK index p <=",index_p,"clump r2",clump_r2,"kb",clump_kb),
    "Outcome SNP matching: exact identifiers, no proxies",
    paste("Fo-IVW taus:",paste(focus_taus_ivw,collapse=",")),
    paste("Fo-Median tau:",focus_tau_median,"null draws:",B_median),
    paste("Fo-Median weight.order:",median_weight_order),
    paste("confidence_level:",confidence_level),
    paste("R:",R.version.string),
    paste("TwoSampleMR:",as.character(packageVersion("TwoSampleMR"))),
    paste("Local EUR reference:",eur_bfile),
    paste("PLINK:",plink_exe)
  )
  writeLines(provenance,file.path(output_dir,"Focusing_3pairs_provenance.txt"))
  msg("\nSaved in: ",output_dir)
} else {
  msg("\nResults kept in memory: focus_results, focus_diagnostics")
}

  }, envir = envir)
}
