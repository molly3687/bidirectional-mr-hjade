# Load with source("realdata_mr.R"); then call real_mr_analysis()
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

real_mr_analysis <- function(envir = .GlobalEnv) {
  evalq({
# Conventional two-sample MR analyses, applied separately in each direction.
# Exposure-specific instrument selection and clumping use OpenGWAS.

# ========================= USER CONFIGURATION ================================
trait_pairs <- data.frame(
  pair_id = c("LDL_CHD", "APOB_CHD", "TG_T2D"),
  trait1 = c("LDL-C", "ApoB", "TG"),
  id1 = c("ieu-b-110", "ieu-b-108", "ieu-b-111"),
  trait2 = c("CHD", "CHD", "T2D"),
  id2 = c("finn-b-I9_CHD", "finn-b-I9_CHD", "finn-b-E4_DM2_STRICT"),
  stringsAsFactors = FALSE
)

# Original published comparison settings: do not change casually.
p_threshold_mr <- 1e-5
clump_r2_mr    <- 0.001
clump_kb_mr    <- 10000
harmonise_action <- 2L
use_outcome_proxies <- TRUE
min_snps_to_fit <- 3L

# 'FALSE' follows the original call. 'TRUE' forces extraction/clumping on server.
force_server_clumping <- FALSE

# Storage is optional. TRUE: caches remote queries and writes CSV after each
# direction. FALSE: no output/cache directory is made; results remain in R.
save_results <- TRUE
output_dir <- file.path(dirname(.project_dir), "outputs", "real_data", "directional_mr")
use_cache <- TRUE               # Only applies when save_results = TRUE
force_refresh <- FALSE          # TRUE bypasses stored inputs/results
save_harmonised_data <- FALSE   # Only if you also want SNP-level RDS files
api_pause_seconds <- 0         # Increase if required by your API allowance
random_seed <- 42L            # Method-specific seed for weighted-median SE

# Original comparison code uses a normal 1.96*SE interval for every method.
# The p-values are returned directly by TwoSampleMR. In small SNP samples,
# MR-Egger's p-value and normal CI may not correspond exactly.
ci_level <- 0.95
# ======================= END USER CONFIGURATION ==============================

required_packages <- c("TwoSampleMR", "ieugwasr", "mr.raps")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing package(s): ", paste(missing_packages, collapse = ", "),
       ". Install them before running this file.")
}

method_ids <- c("mr_ivw", "mr_egger_regression", "mr_raps", "mr_weighted_median")
method_labels <- c("IVW", "MR-Egger", "MR-RAPS", "Weighted median")
method_catalogue <- TwoSampleMR::mr_method_list()
if (!"obj" %in% names(method_catalogue) ||
    !all(method_ids %in% method_catalogue$obj)) {
  stop("Installed TwoSampleMR does not support all requested MR methods.")
}

stopifnot(is.data.frame(trait_pairs),
          all(c("pair_id", "trait1", "id1", "trait2", "id2") %in% names(trait_pairs)),
          !anyNA(trait_pairs),
          !anyDuplicated(trait_pairs$pair_id),
          all(nzchar(as.matrix(trait_pairs))),
          is.numeric(p_threshold_mr), p_threshold_mr > 0, p_threshold_mr <= 1,
          clump_r2_mr > 0, clump_r2_mr < 1,
          min_snps_to_fit >= 3)

script_version <- "directional_MR_three_pairs_v2"
software_version <- as.character(utils::packageVersion("TwoSampleMR"))
params <- TwoSampleMR::default_parameters()
cache_allowed <- isTRUE(save_results) && isTRUE(use_cache)
exposure_memory <- new.env(parent = emptyenv())
if (isTRUE(save_results)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (cache_allowed) dir.create(file.path(output_dir, "cache"), recursive = TRUE,
                                showWarnings = FALSE)
}

if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) {
  message("Note: OPENGWAS_JWT is not set. OpenGWAS may require an API token.")
  message("Set it in your local .Renviron, not directly in this script.")
}

sig <- paste(script_version, software_version,
             p_threshold_mr, clump_r2_mr, clump_kb_mr,
             harmonise_action, use_outcome_proxies, force_server_clumping,
             min_snps_to_fit, ci_level,
             as.character(utils::packageVersion("mr.raps")),
             paste(capture.output(str(params)), collapse = ""), sep = "|")

safe_file_part <- function(x) gsub("[^a-zA-Z0-9_.-]", "_", x)

cache_file <- function(kind, key) {
  file.path(output_dir, "cache", paste0(kind, "_", safe_file_part(key), ".rds"))
}

read_matching_cache <- function(file, expected_signature, expected_snps = NULL) {
  if (!cache_allowed || isTRUE(force_refresh) || !file.exists(file)) return(NULL)
  z <- tryCatch(readRDS(file), error = function(e) NULL)
  if (!is.list(z) || !identical(z$signature, expected_signature)) return(NULL)
  if (!is.null(expected_snps) && !identical(z$snps, expected_snps)) return(NULL)
  z$value
}

write_matching_cache <- function(file, signature, value, snps = NULL) {
  if (cache_allowed) saveRDS(list(signature = signature, snps = snps, value = value), file)
  invisible(value)
}

fetch_exposure <- function(exposure_id) {
  if (!isTRUE(force_refresh) && exists(exposure_id, envir = exposure_memory, inherits = FALSE)) {
    cat("  [MEMORY] Exposure instruments:", exposure_id, "\n")
    return(get(exposure_id, envir = exposure_memory, inherits = FALSE))
  }
  f <- cache_file("instruments", exposure_id)
  s <- paste(sig, "instruments", exposure_id, sep = "|")
  cached <- read_matching_cache(f, s)
  if (!is.null(cached)) {
    cat("  [CACHE] Exposure instruments:", exposure_id, "\n")
    assign(exposure_id, cached, envir = exposure_memory)
    return(cached)
  }
  cat("  [API] Exposure selection and LD clumping:", exposure_id, "\n")
  d <- TwoSampleMR::extract_instruments(
    outcomes = exposure_id,
    p1 = p_threshold_mr,
    clump = 1,
    r2 = clump_r2_mr,
    kb = clump_kb_mr,
    force_server = force_server_clumping
  )
  if (is.null(d) || !is.data.frame(d) || nrow(d) == 0L) {
    stop("No exposure instruments returned for ", exposure_id)
  }
  if (!"SNP" %in% names(d)) stop("Instruments lack SNP column: ", exposure_id)
  d <- d[!is.na(d$SNP) & nzchar(d$SNP), , drop = FALSE]
  d <- d[!duplicated(d$SNP), , drop = FALSE]
  if (!nrow(d)) stop("No valid instrument SNPs: ", exposure_id)
  write_matching_cache(f, s, d)
  assign(exposure_id, d, envir = exposure_memory)
  d
}

fetch_outcome <- function(exposure_id, outcome_id, instrument_snps) {
  f <- cache_file("outcome", paste(exposure_id, outcome_id, sep = "_to_"))
  s <- paste(sig, "outcome", exposure_id, outcome_id, sep = "|")
  sorted_snps <- sort(unique(as.character(instrument_snps)))
  cached <- read_matching_cache(f, s, sorted_snps)
  if (!is.null(cached)) {
    cat("  [CACHE] Outcome associations:", outcome_id, "\n")
    return(cached)
  }
  cat("  [API] Outcome associations:", outcome_id,
      "for", length(sorted_snps), "instruments\n")
  d <- TwoSampleMR::extract_outcome_data(
    snps = instrument_snps,
    outcomes = outcome_id,
    proxies = use_outcome_proxies
  )
  if (is.null(d) || !is.data.frame(d) || !nrow(d)) {
    stop("No outcome associations returned for ", outcome_id)
  }
  write_matching_cache(f, s, d, snps = sorted_snps)
  d
}

make_empty_rows <- function(meta, status, message, nsnp = 0L) {
  data.frame(
    pair_id = rep(meta$pair_id, 4),
    trait1 = rep(meta$trait1, 4),
    trait2 = rep(meta$trait2, 4),
    gwas_id_1 = rep(meta$id1, 4),
    gwas_id_2 = rep(meta$id2, 4),
    exposure = rep(meta$exposure, 4),
    outcome = rep(meta$outcome, 4),
    exposure_id = rep(meta$exposure_id, 4),
    outcome_id = rep(meta$outcome_id, 4),
    direction = rep(meta$direction, 4),
    beta_name = rep(meta$beta_name, 4),
    method = method_labels,
    estimate = rep(NA_real_, 4),
    se = rep(NA_real_, 4),
    p_value = rep(NA_real_, 4),
    ci_lower = rep(NA_real_, 4),
    ci_upper = rep(NA_real_, 4),
    nsnp = rep(as.integer(nsnp), 4),
    status = rep(status, 4),
    message = rep(message, 4),
    stringsAsFactors = FALSE
  )
}

seed_for <- function(x) {
  vals <- as.integer(charToRaw(enc2utf8(x)))
  as.integer((random_seed + sum(vals * seq_along(vals))) %% 2147483646 + 1)
}

fit_methods <- function(meta, dat) {
  rows <- make_empty_rows(meta, "not_run", "", nsnp = nrow(dat))
  qcrit <- stats::qnorm((1 + ci_level) / 2)
  for (j in seq_along(method_ids)) {
    set.seed(seed_for(paste(meta$exposure_id, meta$outcome_id, method_ids[j])))
    ans <- tryCatch(
      TwoSampleMR::mr(dat, parameters = params, method_list = method_ids[j]),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      rows$status[j] <- "method_error"
      rows$message[j] <- conditionMessage(ans)
      next
    }
    r <- if (is.list(ans) && !is.data.frame(ans) && !is.null(ans$mr)) ans$mr else ans
    if (!is.data.frame(r) || !nrow(r) || !all(c("b", "se", "pval") %in% names(r))) {
      rows$status[j] <- "missing_result"
      rows$message[j] <- "MR method did not return a valid result row"
      next
    }
    est <- suppressWarnings(as.numeric(r$b[1]))
    se  <- suppressWarnings(as.numeric(r$se[1]))
    pv  <- suppressWarnings(as.numeric(r$pval[1]))
    n   <- if ("nsnp" %in% names(r) && is.finite(as.numeric(r$nsnp[1]))) {
      as.integer(r$nsnp[1])
    } else nrow(dat)
    if (!is.finite(est) || !is.finite(se) || se < 0 ||
        !is.finite(pv) || pv < 0 || pv > 1) {
      rows$status[j] <- "nonfinite_result"
      rows$message[j] <- "Non-finite estimate, SE or p-value"
      next
    }
    rows$estimate[j] <- est
    rows$se[j] <- se
    rows$p_value[j] <- pv
    rows$ci_lower[j] <- est - qcrit * se
    rows$ci_upper[j] <- est + qcrit * se
    rows$nsnp[j] <- n
    rows$status[j] <- "ok"
    rows$message[j] <- ""
  }
  rows
}

run_direction <- function(pair_row, exposure_first = TRUE) {
  p <- pair_row
  meta <- list(
    pair_id = p$pair_id, trait1 = p$trait1, trait2 = p$trait2,
    id1 = p$id1, id2 = p$id2,
    exposure = if (exposure_first) p$trait1 else p$trait2,
    outcome = if (exposure_first) p$trait2 else p$trait1,
    exposure_id = if (exposure_first) p$id1 else p$id2,
    outcome_id = if (exposure_first) p$id2 else p$id1,
    beta_name = if (exposure_first) "beta21" else "beta12"
  )
  meta$direction <- paste0(meta$exposure, " -> ", meta$outcome)
  key <- paste(meta$pair_id, meta$exposure_id, "to", meta$outcome_id, sep = "__")
  f <- cache_file("finished_direction", key)
  s <- paste(sig, "direction", key, sep = "|")
  cached <- read_matching_cache(f, s)
  if (!is.null(cached)) {
    cat("  [CACHE] Completed direction:", meta$direction, "\n")
    return(cached)
  }

  t0 <- proc.time()[3]
  diagnostic <- data.frame(
    pair_id = meta$pair_id, direction = meta$direction,
    exposure_id = meta$exposure_id, outcome_id = meta$outcome_id,
    extracted_instruments_n = NA_integer_, outcome_rows_n = NA_integer_,
    proxy_rows_n = NA_integer_, harmonised_full_n = NA_integer_,
    harmonised_final_n = NA_integer_, status = "started", message = "",
    elapsed_seconds = NA_real_, stringsAsFactors = FALSE
  )

  # Keep failures local to their direction; never fabricate estimates.
  res <- tryCatch({
    exp_dat <- fetch_exposure(meta$exposure_id)
    diagnostic$extracted_instruments_n <- nrow(exp_dat)
    out_dat <- fetch_outcome(meta$exposure_id, meta$outcome_id, exp_dat$SNP)
    diagnostic$outcome_rows_n <- nrow(out_dat)
    diagnostic$proxy_rows_n <- if ("proxy.outcome" %in% names(out_dat)) {
      sum(out_dat$proxy.outcome %in% TRUE, na.rm = TRUE)
    } else 0L

    harm <- TwoSampleMR::harmonise_data(
      exposure_dat = exp_dat, outcome_dat = out_dat,
      action = harmonise_action
    )
    diagnostic$harmonised_full_n <- nrow(harm)
    if (!"mr_keep" %in% names(harm)) stop("Harmonised data lack mr_keep")
    dat <- harm[harm$mr_keep %in% TRUE, , drop = FALSE]
    needed <- c("SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome")
    if (!all(needed %in% names(dat))) stop("Harmonised data lack required MR columns")
    good <- stats::complete.cases(dat[, needed, drop = FALSE]) &
      is.finite(dat$beta.exposure) & is.finite(dat$beta.outcome) &
      is.finite(dat$se.exposure) & is.finite(dat$se.outcome) &
      dat$se.exposure > 0 & dat$se.outcome > 0
    dat <- dat[good & !duplicated(dat$SNP), , drop = FALSE]
    diagnostic$harmonised_final_n <- nrow(dat)
    if (isTRUE(save_results) && isTRUE(save_harmonised_data)) {
      saveRDS(dat, file.path(output_dir, paste0(safe_file_part(key), "_harmonised.rds")))
    }
    if (nrow(dat) < min_snps_to_fit) {
      diagnostic$status <- "insufficient_snps"
      diagnostic$message <- paste0("Only ", nrow(dat), " harmonised SNPs; need ",
                                   min_snps_to_fit)
      make_empty_rows(meta, diagnostic$status, diagnostic$message, nrow(dat))
    } else {
      ans <- fit_methods(meta, dat)
      diagnostic$status <- if (all(ans$status == "ok")) "ok" else "partial_method_failure"
      diagnostic$message <- paste(unique(ans$message[nzchar(ans$message)]), collapse = "; ")
      ans
    }
  }, error = function(e) {
    diagnostic$status <- "data_error"
    diagnostic$message <- conditionMessage(e)
    make_empty_rows(meta, "data_error", conditionMessage(e), nsnp = 0L)
  })

  diagnostic$elapsed_seconds <- round(proc.time()[3] - t0, 2)
  ans <- list(results = res, diagnostics = diagnostic)
  if (all(res$status == "ok")) write_matching_cache(f, s, ans)
  ans
}

run_all_pairs <- function() {
  all_r <- list(); all_d <- list(); n <- 0L
  for (i in seq_len(nrow(trait_pairs))) {
    p <- trait_pairs[i, , drop = FALSE]
    cat("\n", strrep("=", 72), "\n", sep = "")
    cat(sprintf("PAIR %d/%d: %s (%s) <-> %s (%s)\n", i, nrow(trait_pairs),
                p$trait1, p$id1, p$trait2, p$id2))
    for (first in c(TRUE, FALSE)) {
      n <- n + 1L
      cat(sprintf("  Direction %d/%d: %s -> %s\n", n, 2*nrow(trait_pairs),
                  if (first) p$trait1 else p$trait2,
                  if (first) p$trait2 else p$trait1))
      z <- run_direction(p, exposure_first = first)
      all_r[[n]] <- z$results
      all_d[[n]] <- z$diagnostics
      cat("  Done: ", z$diagnostics$status,
          "; SNPs = ", z$diagnostics$harmonised_final_n,
          "; seconds = ", z$diagnostics$elapsed_seconds, "\n", sep = "")
      if (isTRUE(save_results)) {
        utils::write.csv(do.call(rbind, all_r),
                         file.path(output_dir, "MR_3pairs_all_methods_results.csv"),
                         row.names = FALSE, na = "")
        utils::write.csv(do.call(rbind, all_d),
                         file.path(output_dir, "MR_3pairs_direction_diagnostics.csv"),
                         row.names = FALSE, na = "")
      }
      if (api_pause_seconds > 0) Sys.sleep(api_pause_seconds)
    }
  }
  results <- do.call(rbind, all_r)
  diagnostics <- do.call(rbind, all_d)
  rownames(results) <- NULL
  rownames(diagnostics) <- NULL
  list(results = results, diagnostics = diagnostics,
       settings = list(p_threshold_mr = p_threshold_mr,
                       clump_r2_mr = clump_r2_mr,
                       clump_kb_mr = clump_kb_mr,
                       harmonise_action = harmonise_action,
                       proxies = use_outcome_proxies,
                       methods = method_ids,
                       packages = c(TwoSampleMR = software_version,
                                    mr.raps = as.character(utils::packageVersion("mr.raps")))))
}

mr_run <- run_all_pairs()
mr_results <- mr_run$results
mr_diagnostics <- mr_run$diagnostics

cat("\n==================== FINAL RESULTS ====================\n")
print(mr_results[, c("pair_id", "direction", "method", "estimate", "se",
                      "p_value", "ci_lower", "ci_upper", "nsnp", "status")],
      row.names = FALSE, digits = 5)
cat("\nResults object: mr_results; diagnostics object: mr_diagnostics\n")
if (isTRUE(save_results)) {
  utils::write.csv(trait_pairs,
                   file.path(output_dir, "MR_3pairs_manifest.csv"), row.names = FALSE)
  writeLines(c(
    paste("Run date:", Sys.time()),
    paste("Script version:", script_version),
    paste("TwoSampleMR version:", software_version),
    paste("mr.raps version:", as.character(utils::packageVersion("mr.raps"))),
    paste("Exposure p threshold:", p_threshold_mr),
    paste("LD r2:", clump_r2_mr),
    paste("Clumping window (kb):", clump_kb_mr),
    paste("OpenGWAS force_server:", force_server_clumping),
    paste("Outcome proxies:", use_outcome_proxies),
    paste("Harmonise action:", harmonise_action),
    paste("Confidence interval:", ci_level, "(normal approximation)"),
    "MR p-values are taken from TwoSampleMR without recomputation.",
    "Weighted median uses the current TwoSampleMR default nboot.",
    "No genotype-SD conversion; exposure-specific per-allele associations.",
    "Different MR directions can select different SNP sets."
  ), file.path(output_dir, "MR_3pairs_run_provenance.txt"))
  cat("Saved in: ", output_dir, "\n", sep = "")
}

  }, envir = envir)
}
