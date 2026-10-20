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
#   authors' Focused-main.R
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
# Never send or upload your JWT.
#
# HTTP 401 = authentication/JWT problem. HTTP 429 = allowance/rate-limit.
# The final runner never retries a 401 blindly; it stops and preserves completed caches.
# ============================================================

options(stringsAsFactors = FALSE)

LIYE_CODE_DIR <- file.path(getwd(), "R_code_final")
source(file.path(LIYE_CODE_DIR, "00_LiYe_config.R"))

# ------------------------------------------------------------
# 0. Paths and fixed analysis settings
# ------------------------------------------------------------

li_ye_repo_dir <- LIYE_CODE_DIR

# Exact-SNP sensitivity output directory produced by the companion runner.
exact_root <- LIYE_EXACT_ROOT

# Proxy-enabled primary results are kept completely separate from exact-SNP baseline.
proxy_root <- LIYE_PROXY_ROOT

focused_main <- LIYE_FOCUSED_MAIN
expected_focused_main_md5 <- LIYE_FOCUSED_MAIN_MD5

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

# Set TRUE only if you deliberately want to re-query a direction
# whose API outcome extraction was already cached successfully.
force_api_reextract <- FALSE

# Set TRUE only if you deliberately want to rerun Focusing after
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

if (!file.exists(focused_main)) {
  stop("Cannot find Focused-main.R at: ", focused_main)
}

observed_focused_md5 <- unname(as.character(tools::md5sum(focused_main)))
if (!identical(
  tolower(observed_focused_md5),
  tolower(expected_focused_main_md5)
)) {
  stop(
    "Focused-main.R checksum mismatch.\n",
    "Expected: ", expected_focused_main_md5, "\n",
    "Observed: ", observed_focused_md5
  )
}

source(focused_main, local = TRUE)

if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function")) {
  stop(
    "Expected Focused.ivw.test / Focused.med.test were not found ",
    "after sourcing Focused-main.R."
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
    focused = if (nf > 0L) {
      dat[Vtau, , drop = FALSE]
    } else {
      dat[FALSE, , drop = FALSE]
    }
  )
}

# One guarded API call per direction. We do not blindly retry 429/auth errors.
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
  # Remove one obsolete artifact from earlier four-spec development runs,
  # if it happens to exist in this output location. The final workflow does
  # not run Focused Median at tau_f=1.2.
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
  paste0("  Focused-main.R MD5 = ", observed_focused_md5),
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
