# Load with source("realdata_hjade.R"); then call real_hjade_analysis()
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

real_hjade_analysis <- function(envir = .GlobalEnv) {
  evalq({
# Genotype-scaled H-JADE and chromosome-stratified moving block bootstrap.
# The three GWAS pairs are listed below. Data, reference genotypes and LD
# scores are supplied separately from the code repository.

# ====================== CONFIGURE HERE ==================================
work_dir <- Sys.getenv("BIMR_DATA_DIR", unset = "D:/biMR_data")
if (!dir.exists(work_dir)) stop("Data directory not found: ", work_dir)
hjade_source <- file.path(.project_dir, "hjade_realdata.R")
reference_file <- file.path(work_dir, "RDA_rep", "scaling_audit", "EUR.frq")

# FALSE: results exist only in R memory, and are printed to console.
# TRUE : save CSVs, provenance, checkpoint files, and final MBB results.
save_results <- TRUE
output_dir <- file.path(dirname(.project_dir), "outputs", "real_data", "hjade")
resume_checkpoints <- TRUE   # effective only if save_results=TRUE

B_boot <- 200L
max_iter_hjade <- 500L
mbb_multiplier <- 3
mbb_seed <- 20260530L
checkpoint_every <- 10L
min_successes <- 180L
correction <- "heteroscedastic"
validate_first_bootstrap <- TRUE
min_reference_match_fraction <- 0.95
continue_on_pair_error <- TRUE

# For NEW input_type="vcf" pairs only:
plink_exe <- file.path(work_dir, "plink.exe")
plink_bfile <- file.path(work_dir, "ref", "EUR")
ldscore_dir <- file.path(work_dir, "ldsc_ref", "eur_w_ld_chr")
clump_seed <- 2026L
clump_kb <- 100L
clump_r2 <- 0.95
ldscore_trim_probs <- c(0.01, 0.99)

# GWAS inputs for the real-data analyses in the manuscript.
# Trait 1 -> Trait 2 is beta21; Trait 2 -> Trait 1 is beta12.
trait_pairs <- data.frame(
  pair_id = c("LDL_CHD", "APOB_CHD", "TG_T2D"),
  trait1 = c("LDL-C", "ApoB", "TG"),
  trait2 = c("CHD", "CHD", "T2D"),
  gwas_id_1 = c("ieu-b-110", "ieu-b-108", "ieu-b-111"),
  gwas_id_2 = c("finn-b-I9_CHD", "finn-b-I9_CHD", "finn-b-E4_DM2_STRICT"),
  input_type = rep("vcf", 3L),
  panel_file = rep("", 3L),
  trait1_file = file.path(work_dir, "raw_data",
    c("ieu-b-110.vcf.gz", "ieu-b-108.vcf.gz", "ieu-b-111.vcf.gz")),
  trait2_file = file.path(work_dir, "raw_data",
    c("finn-b-I9_CHD.vcf.gz", "finn-b-I9_CHD.vcf.gz",
      "finn-b-E4_DM2_STRICT.vcf.gz")),
  stringsAsFactors = FALSE
)
# =======================================================================

# Generate the European-reference frequency table if it is unavailable.
# PLINK 1.9 --freq produces SNP, A1, A2, MAF and NCHROBS columns.
if (!file.exists(reference_file)) {
  if (!file.exists(plink_exe) ||
      !all(file.exists(paste0(plink_bfile, c(".bed", ".bim", ".fam"))))) {
    stop("European reference genotypes or PLINK executable are missing.")
  }
  dir.create(dirname(reference_file), recursive = TRUE, showWarnings = FALSE)
  freq_prefix <- sub("\\.frq$", "", reference_file)
  log <- suppressWarnings(system2(plink_exe,
    args = c("--bfile", shQuote(plink_bfile), "--freq", "--out", shQuote(freq_prefix)),
    stdout = TRUE, stderr = TRUE))
  if (!file.exists(reference_file)) {
    stop("Cannot create reference frequencies: ", paste(tail(log, 15L), collapse="\n"))
  }
}

# Validate settings before data access.
if (!requireNamespace("data.table", quietly = TRUE))
  stop("Install the 'data.table' package first.")
suppressPackageStartupMessages(library(data.table))
if (!file.exists(hjade_source)) stop("Missing H-JADE R file: ", hjade_source)
if (!file.exists(reference_file)) stop("Missing PLINK .frq: ", reference_file)
if (!is.logical(save_results) || length(save_results) != 1L || is.na(save_results))
  stop("save_results must be TRUE or FALSE.")

if (length(B_boot) != 1L || B_boot < 5L || B_boot != as.integer(B_boot))
  stop("B_boot must be an integer >= 5.")
if (min_successes > B_boot || min_successes < 2L)
  stop("min_successes must be between 2 and B_boot.")
if (anyNA(trait_pairs) || nrow(trait_pairs) < 1L)
  stop("trait_pairs must have at least one row with no NA fields.")
needed_manifest <- c("pair_id", "trait1", "trait2", "input_type",
                     "panel_file", "trait1_file", "trait2_file")
if (!all(needed_manifest %in% names(trait_pairs)))
  stop("Missing trait_pairs columns: ", paste(setdiff(needed_manifest,names(trait_pairs)),collapse=", "))
if (any(!grepl("^[A-Za-z0-9_-]+$", trait_pairs$pair_id)) ||
    anyDuplicated(trait_pairs$pair_id))
  stop("pair_id must be unique and contain only letters, digits, _ and -.")
if (any(!nzchar(trimws(trait_pairs$trait1))) ||
    any(!nzchar(trimws(trait_pairs$trait2))) ||
    any(trait_pairs$trait1 == trait_pairs$trait2))
  stop("Each pair must have two different nonempty trait names.")
if (any(!trait_pairs$input_type %in% c("panel", "vcf")))
  stop("Only input_type=panel or vcf are supported.")
if (any(trait_pairs$input_type == "panel" & !nzchar(trait_pairs$panel_file)) ||
    any(trait_pairs$input_type == "vcf" &
        (!nzchar(trait_pairs$trait1_file) | !nzchar(trait_pairs$trait2_file))))
  stop("Specify panel_file for panel rows, or both VCF paths for vcf rows.")
if (save_results) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

hjade_env <- new.env(parent = globalenv())
sys.source(hjade_source, envir = hjade_env)
required_hjade <- c("hjade_prefix_sums", "hjade_sums", "hjade_beta_from_sums")
if (!all(vapply(required_hjade, function(fn)
  exists(fn, envir=hjade_env, inherits=FALSE) &&
    is.function(get(fn, envir=hjade_env, inherits=FALSE)), logical(1))))
  stop("Missing required H-JADE moment functions.")
hjade_hash <- unname(tools::md5sum(hjade_source))
runner_hash <- unname(tools::md5sum(file.path(.project_dir, "realdata_hjade.R")))
ref_hash <- unname(tools::md5sum(reference_file))

ref <- data.table::fread(reference_file, showProgress=FALSE)
need_ref <- c("SNP", "A1", "A2", "MAF")
if (!all(need_ref %in% names(ref)))
  stop("Reference frequency file must contain: ", paste(need_ref,collapse=", "))
ref <- ref[, .(SNP=as.character(SNP),
               A1=toupper(as.character(A1)),
               A2=toupper(as.character(A2)),
               MAF=as.numeric(MAF))]
if (anyNA(ref$SNP) || anyDuplicated(ref$SNP))
  stop("Reference SNP IDs missing or duplicated.")
data.table::setkey(ref, SNP)

file_signature <- function(p) {
  info <- file.info(p)
  if (is.na(info$size)) stop("Missing input file: ",p)
  paste(normalizePath(p,winslash="/"),info$size,
        format(info$mtime, "%Y%m%d%H%M%OS6"), sep="|")
}
# Checkpoint signatures include all analysis-critical settings and inputs.
signature_for <- function(spec, input_files) {
  paste("hjade_flexible_v1", spec$pair_id, spec$input_type,
        paste(vapply(input_files,file_signature,character(1)),collapse=";"),
        hjade_hash,runner_hash,ref_hash,correction,B_boot,max_iter_hjade,
        mbb_seed,mbb_multiplier,clump_seed,clump_kb,clump_r2,
        paste(ldscore_trim_probs,collapse=","),
        min_reference_match_fraction,sep="|")
}
save_atomic <- function(z, path) {
  if (!save_results) return(invisible(NULL))
  tmp <- tempfile("checkpoint_",tmpdir=dirname(path),fileext=".rds")
  on.exit(if (file.exists(tmp)) unlink(tmp),add=TRUE)
  saveRDS(z,tmp,compress=TRUE)
  if (file.exists(path) && !file.remove(path)) stop("Cannot replace: ",path)
  if (!file.rename(tmp,path)) stop("Cannot finalize: ",path)
  invisible(NULL)
}

# -------------------------- Panel input ---------------------------------
# Expected harmonized columns:
#   SNP, chr_numeric, pos_numeric, effect_allele.exposure,
#   other_allele.exposure, effect_allele.outcome, other_allele.outcome
# PLUS EITHER beta_w_trait1,se_w_trait1,beta_w_trait2,se_w_trait2
#        (already divided by sqrt(LD score), but NOT genotype-SD scaled),
# OR beta_trait1,se_trait1,beta_trait2,se_trait2,ld_score
#        (raw per-allele GWAS effects; LD score division done here).
# DO NOT supply data that have ALREADY undergone genotype-SD scaling.
read_panel <- function(path) {
  if (!file.exists(path)) stop("Missing panel: ",path)
  if (grepl("\\.csv(\\.gz)?$",path,ignore.case=TRUE)) {
    dt <- data.table::fread(path,showProgress=FALSE)
  } else if (grepl("\\.rds$",path,ignore.case=TRUE)) {
    x <- readRDS(path)
    if (is.list(x) && !is.data.frame(x) && !is.null(x$dt_hjade)) x <- x$dt_hjade
    dt <- data.table::as.data.table(x)
    rm(x)
  } else stop("Panel must be .csv, .csv.gz, or .rds: ",path)
  # For convenience accept chr/pos aliases from independently prepared panels.
  if (!"chr_numeric" %in% names(dt) && "chr" %in% names(dt))
    data.table::setnames(dt,"chr","chr_numeric")
  if (!"pos_numeric" %in% names(dt) && "pos" %in% names(dt))
    data.table::setnames(dt,"pos","pos_numeric")
  dt
}

# -------------------------- Optional raw GWAS-VCF mode ------------------
# This reproduces the established two-stage GWAS-VCF -> harmonise_data ->
# random-p PLINK clump -> LD-score normalization -> LD tail trim pipeline.
# It is appropriate only for GWAS-VCFs with ES/SE/LP, AF and matching rsIDs.
ld_table <- NULL
get_ld_table <- function() {
  if (!is.null(ld_table)) return(ld_table)
  ld_files <- list.files(ldscore_dir,pattern="\\.l2\\.ldscore\\.gz$",
                         full.names=TRUE)
  if (length(ld_files) == 0L) stop("No LDSC .l2.ldscore.gz files at ",ldscore_dir)
  dd <- data.table::rbindlist(lapply(ld_files,function(p) {
    v <- data.table::fread(p,select=c("SNP","L2"),showProgress=FALSE)
    v[,.(SNP=as.character(SNP),ld_score=as.numeric(L2))]
  }))
  dd <- unique(dd,by="SNP")
  data.table::setkey(dd,SNP)
  ld_table <<- dd
  dd
}
vcf_columns <- function(p) {
  con <- gzfile(p,"rt")
  on.exit(close(con),add=TRUE)
  repeat {
    line <- readLines(con,n=1L,warn=FALSE)
    if (!length(line)) stop("No #CHROM header in ",p)
    if (startsWith(line,"#CHROM")) return(strsplit(line,"\t",fixed=TRUE)[[1L]])
  }
}
read_vcf_ids <- function(p) {
  cols <- vcf_columns(p)
  if (!"ID" %in% cols) stop("VCF missing ID: ",p)
  x <- data.table::fread(p,skip="#CHROM",sep="\t",header=TRUE,
                         select="ID",showProgress=FALSE)
  unique(as.character(x$ID))
}
extract_af_from_info <- function(x) {
  out <- rep(NA_real_,length(x))
  have <- !is.na(x) & grepl("(?:^|;)AF=",x,perl=TRUE)
  if (any(have)) {
    z <- sub(".*(?:^|;)AF=([^;]+).*", "\\1", x[have], perl=TRUE)
    out[have] <- suppressWarnings(as.numeric(z))
  }
  out
}
read_vcf_trait <- function(p, role, keep_ids) {
  cols <- vcf_columns(p)
  sample_col <- tail(cols,1L)
  needed <- c("#CHROM","POS","ID","REF","ALT","INFO","FORMAT",sample_col)
  if (!all(needed %in% cols)) stop("VCF missing core fields: ",p)
  x <- data.table::fread(p,skip="#CHROM",sep="\t",header=TRUE,
                         select=needed,showProgress=FALSE)
  if ("#CHROM" %in% names(x)) data.table::setnames(x,"#CHROM","CHROM")
  x <- x[ID %in% keep_ids]
  if (nrow(x) < 10L) stop("Too few shared SNPs in ",p)
  schemas <- unique(as.character(x[["FORMAT"]]))
  if (anyNA(schemas) || length(schemas) > 30L)
    stop("Unexpected VCF FORMAT schemas: ",p)
  # Supports multiple per-row FORMAT layouts instead of silently using only
  # the first schema.
  for (schema in schemas) {
    ii <- which(x[["FORMAT"]] == schema)
    nm <- strsplit(schema,":",fixed=TRUE)[[1L]]
    values <- data.table::tstrsplit(x[[sample_col]][ii],":",fixed=TRUE,
                                    fill=NA_character_)
    for (j in seq_along(nm)) {
      if (!nm[j] %in% names(x)) x[, (nm[j]) := NA_character_]
      valj <- if (j <= length(values)) values[[j]] else rep(NA_character_,length(ii))
      data.table::set(x,i=ii,j=nm[j],value=valj)
    }
  }
  if (!all(c("ES","SE","LP") %in% names(x)))
    stop("GWAS-VCF FORMAT must include ES, SE, LP: ",p)
  if (!"AF" %in% names(x)) x[, AF := extract_af_from_info(INFO)]
  if (!"SS" %in% names(x)) x[, SS := NA_real_]
  num <- c("ES","SE","LP","AF","SS","POS")
  for (k in num) data.table::set(x,j=k,
                                  value=suppressWarnings(as.numeric(x[[k]])))
  x[, PVAL_CALC := pmax(10^(-LP),.Machine$double.xmin)]
  x <- x[,.(CHROM,POS,ID,REF,ALT,ES,SE,AF,SS,PVAL_CALC)]
  data.table::setorder(x,ID,PVAL_CALC)
  x <- unique(x,by="ID")
  TwoSampleMR::format_data(dat=as.data.frame(x), type=role,
    snp_col="ID", beta_col="ES", se_col="SE", eaf_col="AF",
    effect_allele_col="ALT", other_allele_col="REF",
    pval_col="PVAL_CALC",samplesize_col="SS",
    chr_col="CHROM",pos_col="POS")
}
chr_to_num <- function(x) {
  chr <- gsub("^chr","",as.character(x),ignore.case=TRUE)
  chr[toupper(chr)=="X"] <- "23"
  chr[toupper(chr)=="Y"] <- "24"
  chr[toupper(chr) %in% c("MT","M")] <- "25"
  suppressWarnings(as.numeric(chr))
}
random_p_clump <- function(harm) {
  if (!file.exists(plink_exe) ||
      !all(file.exists(paste0(plink_bfile,c(".bed",".bim",".fam")))))
    stop("Missing PLINK executable/reference for VCF clumping.")
  z <- data.table::as.data.table(harm)
  z[,chr_numeric:=chr_to_num(chr.exposure)]
  z[,pos_numeric:=as.numeric(pos.exposure)]
  z <- z[is.finite(chr_numeric) & is.finite(pos_numeric) &
           is.finite(beta.exposure) & is.finite(se.exposure) &
           is.finite(beta.outcome) & is.finite(se.outcome)]
  if (nrow(z) < 10L) stop("Not enough variants for clumping.")
  set.seed(clump_seed)
  z[,random_p:=runif(.N)]
  z <- z[sample.int(.N)]
  prefix <- tempfile(pattern="hjade_clump_",tmpdir=tempdir())
  infile <- paste0(prefix,".txt")
  on.exit(unlink(Sys.glob(paste0(prefix,"*"))),add=TRUE)
  data.table::fwrite(z[,.(SNP,P=random_p)],infile,sep="\t")
  args <- c("--bfile",shQuote(plink_bfile),
    "--clump",shQuote(infile),"--clump-snp-field","SNP",
    "--clump-field","P","--clump-p1","1","--clump-p2","1",
    "--clump-r2",as.character(clump_r2),
    "--clump-kb",as.character(clump_kb),"--out",shQuote(prefix))
  plout <- tryCatch(system2(plink_exe,args=args,stdout=TRUE,stderr=TRUE),
                    error=function(e) stop("PLINK call failed: ",conditionMessage(e)))
  cf <- paste0(prefix,".clumped")
  if (!file.exists(cf))
    stop("PLINK clumping output missing: ",paste(plout,collapse="\n"))
  keep <- unique(as.character(data.table::fread(cf,showProgress=FALSE)$SNP))
  z <- z[SNP %in% keep]
  data.table::setorder(z,chr_numeric,pos_numeric)
  z
}
make_panel_from_vcfs <- function(spec) {
  if (!requireNamespace("TwoSampleMR",quietly=TRUE))
    stop("To use input_type='vcf', install TwoSampleMR.")
  for (p in c(spec$trait1_file,spec$trait2_file))
    if (!file.exists(p)) stop("Missing GWAS-VCF file: ",p)
  ld <- get_ld_table()
  cat("  Checking SNP overlap (VCF headers/IDs)...\n")
  ids1 <- read_vcf_ids(spec$trait1_file)
  ids2 <- read_vcf_ids(spec$trait2_file)
  keep <- Reduce(intersect,list(ids1,ids2,ld$SNP))
  rm(ids1,ids2)
  gc(verbose=FALSE)
  if (length(keep) < 10L) stop("Insufficient overlapping SNP IDs.")
  cat("  Shared SNPs with LD scores: ",length(keep),"\n",sep="")
  exp <- read_vcf_trait(spec$trait1_file,"exposure",keep)
  out <- read_vcf_trait(spec$trait2_file,"outcome",keep)
  rm(keep)
  harm <- TwoSampleMR::harmonise_data(exp,out,action=2)
  harm <- harm[harm$mr_keep %in% TRUE,,drop=FALSE]
  if (nrow(harm) < 10L) stop("Too few SNPs after allele harmonization.")
  z <- random_p_clump(harm)
  names_in <- c("SNP","beta.exposure","se.exposure","beta.outcome",
                "se.outcome","effect_allele.exposure","other_allele.exposure",
                "effect_allele.outcome","other_allele.outcome",
                "chr_numeric","pos_numeric")
  if (!all(names_in %in% names(z))) stop("Missing clumped table fields.")
  data.table::setkey(z,SNP)
  z <- ld[z,nomatch=0]
  z[, `:=`(beta_w_trait1=beta.exposure/sqrt(pmax(ld_score,1e-12)),
            se_w_trait1=se.exposure/sqrt(pmax(ld_score,1e-12)),
            beta_w_trait2=beta.outcome/sqrt(pmax(ld_score,1e-12)),
            se_w_trait2=se.outcome/sqrt(pmax(ld_score,1e-12)))]
  keep_finite <- is.finite(z$beta_w_trait1) & is.finite(z$beta_w_trait2) &
    is.finite(z$se_w_trait1) & is.finite(z$se_w_trait2) &
    z$se_w_trait1>0 & z$se_w_trait2>0 &
    is.finite(z$chr_numeric) & is.finite(z$pos_numeric) &
    is.finite(z$ld_score) & z$ld_score>0
  z <- z[which(keep_finite)]
  if (nrow(z) < 10L) stop("Too few finite variants after LD-score normalization.")
  cut <- stats::quantile(z$ld_score,probs=ldscore_trim_probs,
                          na.rm=TRUE,names=FALSE)
  z <- z[ld_score >= cut[1L] & ld_score <= cut[2L]]
  data.table::setorder(z,chr_numeric,pos_numeric)
  z
}

# ------------------ Reference matching + genotype scaling ---------------
prepare_pair <- function(spec) {
  if (spec$input_type == "panel") {
    dt <- read_panel(spec$panel_file)
    inputs <- spec$panel_file
  } else {
    dt <- make_panel_from_vcfs(spec)
    inputs <- c(spec$trait1_file,spec$trait2_file)
  }
  needed <- c("SNP","chr_numeric","pos_numeric",
              "effect_allele.exposure","other_allele.exposure",
              "effect_allele.outcome","other_allele.outcome")
  missing <- setdiff(needed,names(dt))
  if (length(missing)) stop("Panel missing: ",paste(missing,collapse=", "))
  ld_w <- c("beta_w_trait1","se_w_trait1","beta_w_trait2","se_w_trait2")
  raw <- c("beta_trait1","se_trait1","beta_trait2","se_trait2","ld_score")
  if (!all(ld_w %in% names(dt))) {
    if (!all(raw %in% names(dt)))
      stop("Panel must contain all beta_w*/se_w* columns, OR raw beta/se plus ld_score. Missing: ",
           paste(setdiff(raw,names(dt)),collapse=", "))
    if (any(!is.finite(dt$ld_score) | dt$ld_score<=0))
      stop("Invalid LD scores in raw-effect panel.")
    dt[,`:=`(beta_w_trait1=beta_trait1/sqrt(ld_score),
             se_w_trait1=se_trait1/sqrt(ld_score),
             beta_w_trait2=beta_trait2/sqrt(ld_score),
             se_w_trait2=se_trait2/sqrt(ld_score))]
  }
  n0 <- nrow(dt)
  if (n0 < 100L) stop("Too few input SNPs: ",n0)
  if (anyNA(dt$SNP) || anyDuplicated(dt$SNP))
    stop("Input SNP IDs cannot be missing or duplicated.")
  # Ensure ordering, independent of the file's original row order.
  dt[,chr_numeric:=chr_to_num(chr_numeric)]
  dt[,pos_numeric:=as.numeric(pos_numeric)]
  if (any(!is.finite(dt$chr_numeric)) || any(!is.finite(dt$pos_numeric)))
    stop("Missing/non-numeric chromosome or SNP position.")
  data.table::setorder(dt,chr_numeric,pos_numeric)
  ix <- match(as.character(dt$SNP), ref$SNP)
  present <- !is.na(ix)
  aa <- bb <- rep(NA_character_,n0)
  maf <- rep(NA_real_,n0)
  aa[present] <- ref$A1[ix[present]]
  bb[present] <- ref$A2[ix[present]]
  maf[present] <- ref$MAF[ix[present]]
  ea <- toupper(as.character(dt$effect_allele.exposure))
  oa <- toupper(as.character(dt$other_allele.exposure))
  eb <- toupper(as.character(dt$effect_allele.outcome))
  ob <- toupper(as.character(dt$other_allele.outcome))
  harmonized <- !is.na(ea) & !is.na(oa) & !is.na(eb) & !is.na(ob) &
    ea==eb & oa==ob
  harmonized[is.na(harmonized)] <- FALSE
  matched <- present & harmonized &
    ((ea==aa & oa==bb) | (ea==bb & oa==aa))
  matched[is.na(matched)] <- FALSE
  keep <- matched & is.finite(maf) & maf>0 & maf<1
  keep[is.na(keep)] <- FALSE
  n <- sum(keep)
  if (n < 100L || n/n0 < min_reference_match_fraction)
    stop("Insufficient European reference matches: ",n,"/",n0,
         "; check genome build/allele coding or adjust min_reference_match_fraction.")
  excluded <- data.table::data.table(
    SNP=as.character(dt$SNP[!keep]),
    effect_allele=ea[!keep],other_allele=oa[!keep],
    ref_A1=aa[!keep],ref_A2=bb[!keep],reference_freq=maf[!keep],
    reason=ifelse(!present[!keep],"missing_reference_SNP",
      ifelse(!harmonized[!keep],"not_harmonized",
        ifelse(!matched[!keep],"allele_mismatch","invalid_reference_frequency"))))
  dt <- dt[which(keep)]
  sdg <- sqrt(2*maf[keep]*(1-maf[keep]))
  # Inputs are LD-score normalized per-allele effects, NOT yet geno-SD scaled.
  x1 <- as.numeric(dt$beta_w_trait1)*sdg
  x2 <- as.numeric(dt$beta_w_trait2)*sdg
  se1 <- as.numeric(dt$se_w_trait1)*sdg
  se2 <- as.numeric(dt$se_w_trait2)*sdg
  if (any(!is.finite(x1)) || any(!is.finite(x2)) ||
      any(!is.finite(se1)) || any(!is.finite(se2)) ||
      any(se1<=0) || any(se2<=0))
    stop("Invalid beta or SE values after scaling.")
  v1 <- se1^2
  v2 <- se2^2
  chr <- dt$chr_numeric
  chromosome_runs <- rle(chr)
  chr_n <- as.integer(chromosome_runs$lengths)
  chr_first <- c(1L,1L+cumsum(head(chr_n,-1L)))
  block_len <- as.integer(max(1L,round(mbb_multiplier*n^(1/3))))
  cat("  Preparing 19 moments for ",n," SNPs...\n",sep="")
  pfx <- hjade_env$hjade_prefix_sums(x1,x2,v1,v2)
  totals <- pfx[nrow(pfx),]
  names(totals) <- colnames(pfx)
  diags <- data.table::data.table(
    pair_id=spec$pair_id,trait1=spec$trait1,trait2=spec$trait2,
    gwas_id_1=spec$gwas_id_1,gwas_id_2=spec$gwas_id_2,
    input_type=spec$input_type,initial_snps=n0,final_snps=n,
    excluded_snps=n0-n,reference_match=n/n0,
    genotype_sd_median=stats::median(sdg),
    genotype_sd_min=min(sdg),genotype_sd_max=max(sdg),
    n_chromosomes=length(chr_n),mbb_block_length=block_len,
    B_boot=B_boot,correction=correction)
  list(n=n,pfx=pfx,totals=totals, x1=x1,x2=x2,v1=v1,v2=v2,
       chr_n=chr_n,chr_first=chr_first,block_len=block_len,
       diagnostics=diags,excluded=excluded, input_files=inputs)
}

# ------------------ Fast chromosome-stratified MBB ------------------------
mbb_sums <- function(prep, return_indices=FALSE) {
  pp <- prep$pfx
  out <- numeric(ncol(pp)); names(out) <- colnames(pp)
  if (return_indices) idx <- integer(prep$n)
  offset <- 1L
  for (k in seq_along(prep$chr_n)) {
    nch <- prep$chr_n[k]
    ell <- min(nch,prep$block_len)
    starts_count <- nch-ell+1L
    nb <- as.integer(ceiling(nch/ell))
    starts <- integer(nb)
    for (j in seq_len(nb)) starts[j] <- sample.int(starts_count,1L)
    lens <- rep.int(as.integer(ell),nb)
    lens[nb] <- nch-(nb-1L)*ell
    first <- prep$chr_first[k]+starts-1L
    last <- first+lens-1L
    out <- out+colSums(pp[last+1L,,drop=FALSE]-pp[first,,drop=FALSE])
    if (return_indices) for (j in seq_len(nb)) {
      to <- offset+lens[j]-1L
      idx[offset:to] <- first[j]:last[j]
      offset <- to+1L
    }
  }
  if (return_indices) {
    if (offset != prep$n+1L) stop("Incorrect MBB sample size.")
    return(list(sums=out,indices=idx))
  }
  out
}

validate_block_aggregation <- function(prep, one) {
  slow <- hjade_env$hjade_sums(prep$x1[one$indices],prep$x2[one$indices],
                                prep$v1[one$indices],prep$v2[one$indices])
  diff <- abs(one$sums[names(slow)]-slow)
  rel <- max(diff/pmax(abs(slow),1e-12))
  if (!is.finite(rel) || rel > 1e-7)
    stop("Fast block statistics disagree with explicit resampling: ",rel)
  cat("  First MBB moment aggregation validated; max relative diff=",
      signif(rel,3),"\n",sep="")
  invisible(rel)
}

fit_one <- function(sums,n) {
  f <- hjade_env$hjade_beta_from_sums(
    sums,n,max_iter=max_iter_hjade,return_diagnostics=TRUE)
  c(beta12=f$beta12,beta21=f$beta21,
    white_min=f$whiten_eigen_min,
    white_clamped=as.numeric(f$whiten_clamped),
    converged=as.numeric(f$jade_converged),iterations=f$jade_iterations,
    stability_product=f$stability_product,
    kappa1=f$cumulant_spectrum[1L],kappa2=f$cumulant_spectrum[2L])
}

run_mbb <- function(prep, spec, signature) {
  folder <- if (save_results) file.path(output_dir,spec$pair_id) else NULL
  if (save_results) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  cp_file <- if (save_results) file.path(folder,"MBB_checkpoint.rds") else NULL
  fin_file <- if (save_results) file.path(folder,"MBB_completed.rds") else NULL
  metric_names <- c("beta12","beta21","white_min","white_clamped",
                    "converged","iterations","stability_product","kappa1","kappa2")
  draws <- matrix(NA_real_,nrow=B_boot,ncol=length(metric_names),
                  dimnames=list(NULL,metric_names))
  errors <- rep(NA_character_,B_boot)
  start_b <- 1L
  if (save_results && resume_checkpoints && file.exists(fin_file)) {
    cached <- readRDS(fin_file)
    if (!identical(cached$signature,signature))
      stop("Completed MBB file has different input/settings: ",fin_file)
    return(cached$value)
  }
  if (save_results && resume_checkpoints && file.exists(cp_file)) {
    cp <- readRDS(cp_file)
    if (!identical(cp$signature,signature))
      stop("Checkpoint belongs to a different analysis: ",cp_file)
    if (!identical(dim(cp$draws),dim(draws)) ||
        !identical(colnames(cp$draws),colnames(draws)) ||
        length(cp$errors)!=B_boot || is.null(cp$rng_state) ||
        cp$next_b<1L || cp$next_b>B_boot+1L)
      stop("Malformed checkpoint: ",cp_file)
    draws <- cp$draws; errors <- cp$errors
    start_b <- as.integer(cp$next_b)
    assign(".Random.seed",cp$rng_state,envir=.GlobalEnv)
    cat("  Resuming at MBB iteration ",start_b,"\n",sep="")
  } else set.seed(mbb_seed)
  if (start_b <= B_boot) for (b in seq.int(start_b,B_boot)) {
    timer <- proc.time()[3L]
    one <- if (b == 1L && validate_first_bootstrap)
      mbb_sums(prep,return_indices=TRUE) else NULL
    if (!is.null(one)) {
      validate_block_aggregation(prep,one)
      sums <- one$sums
      rm(one)
    } else sums <- mbb_sums(prep)
    fit <- tryCatch(fit_one(sums,prep$n),error=function(e)e)
    if (inherits(fit,"error")) {
      errors[b] <- conditionMessage(fit)
      cat("  MBB ",b," failed: ",errors[b],"\n",sep="")
    } else draws[b,] <- fit[metric_names]
    if (b %% checkpoint_every == 0L || b == B_boot) {
      if (save_results)
        save_atomic(list(signature=signature,draws=draws,
                         errors=errors,next_b=b+1L,
                         rng_state=.Random.seed),cp_file)
      cat("  MBB ",b,"/",B_boot,"; last replicate ",
          signif(proc.time()[3L]-timer,3)," s\n",sep="")
    }
  }
  success <- colSums(is.finite(draws[,c("beta12","beta21"),drop=FALSE]))
  names(success) <- c("beta12","beta21")
  if (any(success < min_successes))
    warning(spec$pair_id,": only ",paste(success,collapse="/"),
            " successful bootstrap estimates (required ",min_successes,").")
  se <- apply(draws[,c("beta12","beta21"),drop=FALSE],2L,stats::sd,na.rm=TRUE)
  means <- colMeans(draws[,c("beta12","beta21"),drop=FALSE],na.rm=TRUE)
  medians <- apply(draws[,c("beta12","beta21"),drop=FALSE],2L,
                   stats::median,na.rm=TRUE)
  quantile_2 <- function(x,prob) if (sum(is.finite(x))>=2L)
    as.numeric(stats::quantile(x,prob,na.rm=TRUE)) else NA_real_
  q025 <- apply(draws[,c("beta12","beta21"),drop=FALSE],2L,quantile_2,.025)
  q975 <- apply(draws[,c("beta12","beta21"),drop=FALSE],2L,quantile_2,.975)
  value <- list(draws=data.table::data.table(replicate=seq_len(B_boot),
                 as.data.frame(draws),error=errors),success=success,se=se,
                means=means,medians=medians,q025=q025,q975=q975)
  if (save_results) {
    save_atomic(list(signature=signature,value=value),fin_file)
    if (file.exists(cp_file)) unlink(cp_file)
    data.table::fwrite(value$draws,file.path(folder,"MBB_draws.csv"))
  }
  value
}

run_hjade_pairs <- function() {
  start_time <- Sys.time()
  results <- list(); draws_all <- list(); diagnostics <- list()
  excluded_all <- list(); errors <- list(); point_diag <- list()
  for (k in seq_len(nrow(trait_pairs))) {
    spec <- trait_pairs[k,,drop=FALSE]
    pid <- spec$pair_id
    cat("\n====== ",pid," (",spec$trait1," / ",spec$trait2,") ======\n",sep="")
    one <- tryCatch({
      prep <- prepare_pair(spec)
      files_in <- prep$input_files
      if (spec$input_type=="vcf") {
        ld_files <- list.files(ldscore_dir,pattern="\\.l2\\.ldscore\\.gz$",
                               full.names=TRUE)
        files_in <- c(files_in,ld_files,plink_exe,
                      paste0(plink_bfile,c(".bed",".bim",".fam")))
      }
      sig <- signature_for(spec,files_in)
      point <- fit_one(prep$totals,prep$n)
      cat("  Scaled point estimates: beta12=",signif(point["beta12"],8),
          ", beta21=",signif(point["beta21"],8),"\n",sep="")
      boot <- run_mbb(prep,spec,sig)
      labs <- c("beta12","beta21")
      beta <- point[labs]; se <- boot$se[labs]
      ci_lo <- beta-stats::qnorm(.975)*se
      ci_hi <- beta+stats::qnorm(.975)*se
      p <- 2*stats::pnorm(-abs(beta/se))
      valid <- as.integer(boot$success[labs])>=min_successes &
        is.finite(se) & se>0
      ci_lo[!valid] <- NA_real_
      ci_hi[!valid] <- NA_real_
      p[!valid] <- NA_real_
      se[!valid] <- NA_real_
      directions <- c(paste0(spec$trait2," -> ",spec$trait1),
                      paste0(spec$trait1," -> ",spec$trait2))
      table <- data.table::data.table(
        pair_id=pid,trait1=spec$trait1,trait2=spec$trait2,
        gwas_id_1=spec$gwas_id_1,gwas_id_2=spec$gwas_id_2,
        direction=directions,beta_name=labs,estimate=unname(beta),
        se=unname(se),ci_lower=unname(ci_lo),ci_upper=unname(ci_hi),
        p_value=unname(p),
        bootstrap_mean=unname(boot$means[labs]),
        bootstrap_median=unname(boot$medians[labs]),
        bootstrap_q025=unname(boot$q025[labs]),
        bootstrap_q975=unname(boot$q975[labs]),
        bootstrap_success=as.integer(boot$success[labs]),
        bootstrap_attempted=B_boot,n_snps=prep$n,
        mbb_block_length=prep$block_len,correction=correction,
        hjade_source_md5=hjade_hash)
      list(result=table,draws=boot$draws,diagnostics=prep$diagnostics,
           excluded=prep$excluded,point_diagnostics=point)
    },error=function(e) {
      cat("  [PAIR FAILED] ",conditionMessage(e),"\n",sep="")
      errors[[pid]] <<- conditionMessage(e)
      NULL
    })
    if (!is.null(one)) {
      results[[pid]] <- one$result
      draws_all[[pid]] <- one$draws
      diagnostics[[pid]] <- one$diagnostics
      excluded_all[[pid]] <- one$excluded
      point_diag[[pid]] <- one$point_diagnostics
      print(one$result[,.(direction,estimate,se,ci_lower,ci_upper,
                           p_value,bootstrap_success)])
      if (save_results) {
        data.table::fwrite(data.table::rbindlist(results,use.names=TRUE),
          file.path(output_dir,"HJADE_scaled_MBB_results.csv"))
        data.table::fwrite(data.table::rbindlist(diagnostics,use.names=TRUE),
          file.path(output_dir,"panel_diagnostics.csv"))
        data.table::fwrite(one$excluded,
          file.path(output_dir,paste0(pid,"_excluded_SNPs.csv")))
      }
    } else if (!continue_on_pair_error) break
    gc(verbose=FALSE)
  }
  combined <- if (length(results)) data.table::rbindlist(results,use.names=TRUE) else
    data.table::data.table()
  diagnostic_table <- if (length(diagnostics))
    data.table::rbindlist(diagnostics,use.names=TRUE) else data.table::data.table()
  out <- list(results=combined,draws=draws_all,diagnostics=diagnostic_table,
              excluded=excluded_all,points=point_diag,errors=errors,
              pair_manifest=trait_pairs,settings=list(
                B_boot=B_boot,correction=correction,save_results=save_results,
                MBB_multiplier=mbb_multiplier,seed=mbb_seed,
                hjade_md5=hjade_hash,reference_md5=ref_hash),
              started=start_time,ended=Sys.time())
  if (save_results) {
    writeLines(c(paste("Start:",format(start_time)),
      paste("End:",format(out$ended)),
      paste("H-JADE source:",normalizePath(hjade_source,winslash="/")),
      paste("H-JADE MD5:",hjade_hash),
      paste("Analysis runner MD5:",runner_hash),
      paste("PLINK reference MD5:",ref_hash),
      paste("data.table version:",as.character(utils::packageVersion("data.table"))),
      paste("TwoSampleMR version:",
            if (requireNamespace("TwoSampleMR", quietly=TRUE))
              as.character(utils::packageVersion("TwoSampleMR")) else "not installed"),
      paste("Correction:",correction),
      paste("Number of pairs:",nrow(trait_pairs)),
      paste("Bootstrap replicates:",B_boot),
      paste("Block length multiplier:",mbb_multiplier),
      paste("Random seed:",mbb_seed),
      "GWAS effects and SEs scaled by the SAME per-SNP EUR-reference genotype SD.",
      "Fast prefix-sum moments, chromosome-respecting overlapping MBB blocks.",
      "Normal-approximation CI uses MBB sample SD; percentile bounds descriptive."
    ),file.path(output_dir,"run_provenance.txt"))
  }
  cat("\nCompleted ",length(results),"/",nrow(trait_pairs)," trait pairs.",
      if (save_results) paste0(" Saved at: ",output_dir) else
        " Results kept in memory only.","\n",sep="")
  out
}

hjade_run <- run_hjade_pairs()
hjade_results <- hjade_run$results
hjade_draws <- hjade_run$draws

  }, envir = envir)
}
