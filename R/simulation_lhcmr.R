# Load with source("simulation_lhcmr.R"); then call lhcmr_suite()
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
for (.module in c("helpers.R", "hjade.R", "focusing.R")) {
  .source_file <- file.path(.project_dir, .module)
  if (!file.exists(.source_file)) stop("Missing source file: ", .source_file)
  base::source(.source_file, local = .GlobalEnv)
}
rm(.module, .source_file)

# LHC-MR comparison, validation, and reporting.

lhcmr_config <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Final focused H-JADE vs LHC-MR comparison: configuration (V6)
# ============================================================

CODE_ROOT <- getwd()
REFERENCE_ROOT <- file.path(getwd(), "data", "lhcmr_reference")
OUT_ROOT <- file.path(getwd(), "outputs", "simulations", "lhcmr")

H_JADE_PATH <- file.path(CODE_ROOT, "hjade.R")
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
  }, envir = envir)
}

lhcmr_point_functions <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# LHC-MR point-only wrapper for nStep=2, param="comp"
#
# This reproduces the full-data optimisation stage of lhcMR::lhc_mr()
# and stops immediately before the package's block-jackknife stage.
# It does NOT alter the likelihood or optimisation settings.
# ============================================================

assert_lhcmr_commit <- function(expected_sha, stop_if_diff = TRUE) {
  desc <- utils::packageDescription("lhcMR")
  sha <- desc$RemoteSha
  if (is.null(sha) || !nzchar(sha)) sha <- NA_character_

  if (!is.na(sha) && !identical(sha, expected_sha)) {
    msg <- paste0(
      "Installed lhcMR RemoteSha differs from the validated commit.\n",
      "Installed: ", sha, "\nExpected:  ", expected_sha
    )
    if (stop_if_diff) stop(msg) else warning(msg)
  }
  invisible(sha)
}

lhcmr_point_only_twostep <- function(SP_list, trait.names, M = 1e7,
                                     write_fullres = TRUE,
                                     fullres_path = NULL,
                                     record_start_times = TRUE) {
  if (!requireNamespace("lhcMR", quietly = TRUE)) {
    stop("Package 'lhcMR' is required.")
  }
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.")
  }

  input.df.filtered <- SP_list$input.df_filtered
  SP.matrix <- as.data.frame(SP_list$sp_mat)

  if (ncol(SP.matrix) != 7L) {
    stop("Point-only wrapper is deliberately restricted to nStep=2 (7 pair parameters).")
  }

  required_sp_cols <- c("sp_h2X", "sp_h2Y", "sp_tX", "sp_tY",
                        "sp_axy", "sp_ayx", "sp_iXY")
  if (!all(required_sp_cols %in% names(SP.matrix))) {
    stop("Unexpected SP_list$sp_mat columns for the two-step model.")
  }

  iX <- as.numeric(SP_list$iX)
  iY <- as.numeric(SP_list$iY)
  piX <- as.numeric(SP_list$piX)
  piY <- as.numeric(SP_list$piY)

  nX <- mean(input.df.filtered$N.x)
  nY <- mean(input.df.filtered$N.y)
  m0 <- mean(input.df.filtered$M_LOCAL)
  bX <- input.df.filtered$TSTAT.x / sqrt(nX)
  bY <- input.df.filtered$TSTAT.y / sqrt(nY)
  betXY <- cbind(bX, bY)
  w8s <- input.df.filtered$WEIGHT
  pi1 <- input.df.filtered$PIK
  sig1 <- input.df.filtered$SIGK

  piU <- 0.1
  bn <- 2^7
  bins <- 10
  parscale2 <- rep(1e-1, 7L)

  likelihood <- getFromNamespace("pairTrait_twoStep_likelihood", "lhcMR")

  one_start <- function(ii) {
    theta <- unlist(SP.matrix[ii, required_sp_cols, drop = FALSE], use.names = FALSE)
    t0 <- proc.time()[[3]]

    fit <- tryCatch(
      stats::optim(
        par = theta,
        fn = likelihood,
        betXY = betXY,
        pi1 = pi1,
        sig1 = sig1,
        w8s = w8s,
        M = M,
        m0 = m0,
        nX = nX,
        nY = nY,
        pi_U = piU,
        pi_X = piX,
        pi_Y = piY,
        i_X = iX,
        i_Y = iY,
        bn = bn,
        bins = bins,
        model = "comp",
        method = "Nelder-Mead",
        control = list(maxit = 5e3, parscale = parscale2)
      ),
      error = function(e) e
    )

    elapsed <- proc.time()[[3]] - t0

    if (inherits(fit, "error")) {
      return(data.table::data.table(
        SP = ii, mLL = NA_real_, piX = piX, piY = piY,
        h2X = NA_real_, h2Y = NA_real_, tX = NA_real_, tY = NA_real_,
        axy = NA_real_, ayx = NA_real_, iXY = NA_real_,
        conv = NA_integer_, elapsed_start_sec = elapsed,
        error_message = conditionMessage(fit)
      ))
    }

    p <- fit$par
    data.table::data.table(
      SP = ii,
      mLL = as.numeric(fit$value),
      piX = piX,
      piY = piY,
      h2X = abs(as.numeric(p[1])),
      h2Y = abs(as.numeric(p[2])),
      tX = abs(as.numeric(p[3])),
      tY = as.numeric(p[4]),
      axy = as.numeric(p[5]),
      ayx = as.numeric(p[6]),
      iXY = as.numeric(p[7]),
      conv = as.integer(fit$convergence),
      elapsed_start_sec = elapsed,
      error_message = ""
    )
  }

  t_all <- proc.time()[[3]]
  rows <- lapply(seq_len(nrow(SP.matrix)), one_start)
  full <- data.table::rbindlist(rows, fill = TRUE)
  total_elapsed <- proc.time()[[3]] - t_all

  # Match the package FullRes column ordering for the scientific columns.
  package_cols <- c("SP", "mLL", "piX", "piY", "h2X", "h2Y", "tX", "tY",
                    "axy", "ayx", "iXY", "conv")
  full_package <- as.data.frame(full[, package_cols, with = FALSE])

  if (write_fullres) {
    if (is.null(fullres_path)) {
      fullres_path <- paste0("FullRes_", trait.names[1], "-", trait.names[2], ".csv")
    }
    utils::write.csv(full_package, fullres_path, row.names = FALSE)
  }

  finite_rows <- full[is.finite(mLL)]
  package_best <- if (nrow(finite_rows)) finite_rows[which.min(finite_rows$mLL)] else NULL
  converged <- finite_rows[!is.na(conv) & conv == 0L]
  best_converged <- if (nrow(converged)) converged[which.min(converged$mLL)] else NULL

  list(
    fullres = full,
    fullres_package_columns = full_package,
    package_best = package_best,
    best_converged = best_converged,
    total_pair_point_sec = total_elapsed,
    n_starts = nrow(SP.matrix),
    n_finite = nrow(finite_rows),
    n_converged = nrow(converged),
    n_failed = sum(!is.finite(full$mLL)),
    record_start_times = record_start_times
  )
}

compare_fullres_tables <- function(point_df, official_df, tol = 1e-8) {
  cols <- c("SP", "mLL", "piX", "piY", "h2X", "h2Y", "tX", "tY",
            "axy", "ayx", "iXY", "conv")

  if (!all(cols %in% names(point_df)) || !all(cols %in% names(official_df))) {
    stop("Cannot validate: expected FullRes columns are missing.")
  }

  # Use base-data.frame selection explicitly. point_df/official_df may be
  # data.tables; DT[, cols, drop=FALSE] is not valid data.table syntax.
  x <- as.data.frame(point_df)[, cols, drop = FALSE]
  y <- as.data.frame(official_df)[, cols, drop = FALSE]
  if (nrow(x) != nrow(y)) {
    return(list(pass = FALSE, max_abs_diff = Inf, details = "Different row counts"))
  }

  # Sort by SP because row order is the natural start identity.
  x <- x[order(x$SP), , drop = FALSE]
  y <- y[order(y$SP), , drop = FALSE]

  numeric_cols <- setdiff(cols, "SP")
  diffs <- sapply(numeric_cols, function(nm) {
    xx <- as.numeric(x[[nm]])
    yy <- as.numeric(y[[nm]])
    ok <- is.finite(xx) & is.finite(yy)
    if (!all(is.finite(xx) == is.finite(yy))) return(Inf)
    if (!any(ok)) return(0)
    max(abs(xx[ok] - yy[ok]))
  })

  list(
    pass = all(diffs <= tol),
    max_abs_diff = max(diffs),
    per_column_max_abs_diff = diffs,
    details = paste(names(diffs), format(diffs, digits = 8), sep = "=", collapse = "; ")
  )
}
  }, envir = envir)
}

lhcmr_functions <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Shared helpers for the final C1/C3 H-JADE vs LHC-MR benchmark
# ============================================================

package_bin_local_ld <- function(pi1, sig1, bins = N_BINS) {
  min_pi1 <- min(pi1) - 1e-10
  max_pi1 <- max(pi1) + 1e-10
  dp <- (max_pi1 - min_pi1) / bins
  pc <- min_pi1 + dp * seq(0.5, bins - 0.5, by = 1)
  pix <- ceiling((pi1 - min_pi1) / dp)
  pix[pix < 1L] <- 1L
  pix[pix > bins] <- bins

  min_sig1 <- min(sig1) - 1e-10
  max_sig1 <- max(sig1) + 1e-10
  ds <- (max_sig1 - min_sig1) / bins
  sc <- min_sig1 + ds * seq(0.5, bins - 0.5, by = 1)
  six <- ceiling((sig1 - min_sig1) / ds)
  six[six < 1L] <- 1L
  six[six > bins] <- bins

  list(pi_center = as.numeric(pc[pix]), sig_center = as.numeric(sc[six]))
}

generate_compound_source <- function(pi_trait, h2_trait, M_full, m0_vec,
                                     pi_center, sig_center) {
  sig_trait <- sqrt(h2_trait / (pi_trait * M_full))
  lambda <- m0_vec * pi_trait * pi_center
  K <- stats::rpois(length(lambda), lambda)
  out <- numeric(length(lambda))
  active <- which(K > 0L)

  if (length(active)) {
    for (j in active) {
      local_r <- stats::rnorm(K[j], 0, sig_center[j])
      direct <- stats::rnorm(K[j], 0, sig_trait)
      out[j] <- sum(local_r * direct)
    }
  }
  out
}

generate_U_source <- function(M_full, m0_vec, pi_center, sig_center) {
  sig_u <- sqrt(1 / (PI_U * M_full))
  lambda <- m0_vec * PI_U * pi_center
  K <- stats::rpois(length(lambda), lambda)
  out <- numeric(length(lambda))
  active <- which(K > 0L)
  if (length(active)) {
    for (j in active) {
      out[j] <- sum(
        stats::rnorm(K[j], 0, sig_u) *
          stats::rnorm(K[j], 0, sig_center[j])
      )
    }
  }
  out
}

make_rep_reference <- function(rep_id, base_rho) {
  set.seed(MASTER_SEED + 1000L + rep_id)
  idx <- sample.int(nrow(base_rho), size = N_INPUT, replace = TRUE)
  ref <- data.table::copy(base_rho[idx])
  ref[, RSID := sprintf("rsCMP_%03d_%05d", rep_id, .I)]
  ref[, CHR := 22L]
  ref[, POS := seq_len(.N) * 1000L]

  idx_lhc_expected <- seq(1L, N_INPUT, by = SNP_FILTER)

  bins_all <- package_bin_local_ld(ref$PIK, ref$SIGK, N_BINS)
  pi_center <- bins_all$pi_center
  sig_center <- bins_all$sig_center

  # calculate_SP() thins first; the pair likelihood then bins the retained
  # PIK/SIGK values. Match that exact retained subset in the C1/C3 DGP.
  bins_lhc <- package_bin_local_ld(
    ref$PIK[idx_lhc_expected], ref$SIGK[idx_lhc_expected], N_BINS
  )
  pi_center[idx_lhc_expected] <- bins_lhc$pi_center
  sig_center[idx_lhc_expected] <- bins_lhc$sig_center

  m0_all <- mean(ref$M_LOCAL)
  m0_lhc <- mean(ref$M_LOCAL[idx_lhc_expected])
  m0_vec <- rep(m0_all, N_INPUT)
  m0_vec[idx_lhc_expected] <- m0_lhc

  ref[, `:=`(PIK_DGP = pi_center, SIGK_DGP = sig_center, M0_DGP = m0_vec)]

  list(ref = ref, idx_lhc_expected = idx_lhc_expected)
}

generate_lhcmr_dataset <- function(rep_id, scenario, base_rho, M_full) {
  ref_obj <- make_rep_reference(rep_id, base_rho)
  ref <- ref_obj$ref

  if (!(scenario %in% c("C1_common", "C3_shared_U"))) {
    stop("Unknown frozen V6 scenario: ", scenario)
  }

  set.seed(MASTER_SEED + 10000L + rep_id)
  z_x <- generate_compound_source(
    PI_X, H2_X, M_full, ref$M0_DGP, ref$PIK_DGP, ref$SIGK_DGP
  )
  set.seed(MASTER_SEED + 20000L + rep_id)
  z_y <- generate_compound_source(
    PI_Y, H2_Y, M_full, ref$M0_DGP, ref$PIK_DGP, ref$SIGK_DGP
  )

  # LHC-MR pair-likelihood parameterisation has diagonal-one mixing:
  # beta_X = z_X + beta12 z_Y; beta_Y = beta21 z_X + z_Y.
  signal_x <- z_x + BETA12_TRUE * z_y
  signal_y <- BETA21_TRUE * z_x + z_y

  z_u <- numeric(N_INPUT)
  if (scenario == "C3_shared_U") {
    set.seed(MASTER_SEED + 50000L + rep_id)
    z_u <- generate_U_source(M_full, ref$M0_DGP, ref$PIK_DGP, ref$SIGK_DGP)
    signal_x <- signal_x + (TX_TRUE + BETA12_TRUE * TY_TRUE) * z_u
    signal_y <- signal_y + (TY_TRUE + BETA21_TRUE * TX_TRUE) * z_u
  }

  set.seed(MASTER_SEED + 60000L + rep_id)
  e_x <- stats::rnorm(N_INPUT, 0, 1 / sqrt(N_X))
  set.seed(MASTER_SEED + 70000L + rep_id)
  e_y <- stats::rnorm(N_INPUT, 0, 1 / sqrt(N_Y))

  beta_x <- signal_x + e_x
  beta_y <- signal_y + e_y
  se_x <- rep(1 / sqrt(N_X), N_INPUT)
  se_y <- rep(1 / sqrt(N_Y), N_INPUT)

  ld_score <- ref$M0_DGP * ref$PIK_DGP * ref$SIGK_DGP^2
  if (any(!is.finite(ld_score)) || any(ld_score <= 0)) {
    stop("Non-positive or non-finite DGP LD score.")
  }

  list(
    scenario = scenario, rep_id = rep_id, ref = ref,
    idx_lhc_expected = ref_obj$idx_lhc_expected,
    z_x = z_x, z_y = z_y, z_u = z_u,
    beta_x = beta_x, beta_y = beta_y,
    se_x = se_x, se_y = se_y, ld_score = ld_score
  )
}

make_lhc_sumstats <- function(dat, idx = seq_len(N_INPUT)) {
  idx <- as.integer(idx)
  ref <- dat$ref[idx]
  X <- data.table::data.table(
    RSID = ref$RSID, CHR = ref$CHR, POS = ref$POS, A1 = "A", A2 = "G",
    BETA = dat$beta_x[idx], SE = dat$se_x[idx], N = N_X
  )
  Y <- data.table::data.table(
    RSID = ref$RSID, CHR = ref$CHR, POS = ref$POS, A1 = "A", A2 = "G",
    BETA = dat$beta_y[idx], SE = dat$se_y[idx], N = N_Y
  )
  X[, TSTAT := BETA / SE]
  Y[, TSTAT := BETA / SE]
  X[, P := 2 * stats::pnorm(-abs(TSTAT))]
  Y[, P := 2 * stats::pnorm(-abs(TSTAT))]
  list(X = X, Y = Y)
}

write_lhc_reference_files <- function(dat, run_dir, idx = seq_len(N_INPUT)) {
  idx <- as.integer(idx)
  ld_path <- file.path(run_dir, "LHC_LD.csv")
  rho_path <- file.path(run_dir, "LHC_RHO.csv")

  if (!file.exists(ld_path)) {
    data.table::fwrite(
      data.table::data.table(
        RSID = dat$ref$RSID[idx], CHR = dat$ref$CHR[idx], POS = dat$ref$POS[idx],
        LDSC = dat$ld_score[idx], WEIGHT = 1
      ),
      ld_path
    )
  }
  if (!file.exists(rho_path)) {
    data.table::fwrite(
      dat$ref[idx, .(RSID, CHR, POS, PIK, SIGK, M_LOCAL)],
      rho_path
    )
  }
  list(ld = normalizePath(ld_path, winslash = "/", mustWork = TRUE),
       rho = normalizePath(rho_path, winslash = "/", mustWork = TRUE))
}

run_hjade_point_final <- function(dat, idx) {
  idx <- as.integer(idx)
  sqrt_l <- sqrt(dat$ld_score[idx])
  X_tilde <- rbind(dat$beta_x[idx] / sqrt_l,
                   dat$beta_y[idx] / sqrt_l)

  Sigmas <- lapply(seq_along(idx), function(k) {
    matrix(c(
      (dat$se_x[idx[k]] / sqrt_l[k])^2, 0,
      0, (dat$se_y[idx[k]] / sqrt_l[k])^2
    ), 2, 2, byrow = TRUE)
  })

  fit <- cjade_hetero(
    X = X_tilde, Sigmas = Sigmas, m = 2, max_iter = HJADE_MAX_ITER,
    whitening_rel_tol = HJADE_WHITENING_REL_TOL,
    fail_on_nonpositive_whitening = TRUE,
    return_diagnostics = TRUE
  )
  if (!isTRUE(fit$jd_converged)) {
    stop("H-JADE joint diagonalisation reached max_iter without convergence.")
  }
  rec <- normalize_A(
    fit$A, diag_rel_tol = HJADE_DIAG_REL_TOL, stability_tol = HJADE_STABILITY_TOL,
    require_unique_stable = TRUE, return_diagnostics = TRUE
  )
  we <- as.numeric(fit$whitening_eigenvalues)
  we_pos <- we[is.finite(we) & we > 0]
  wcond <- if (length(we_pos)) max(we_pos) / min(we_pos) else NA_real_

  list(
    beta21 = as.numeric(rec$beta21),
    beta12 = as.numeric(rec$beta12),
    stability_product = as.numeric(rec$stability_product),
    whitening_min_eigenvalue = if (length(we)) min(we, na.rm = TRUE) else NA_real_,
    whitening_condition_number = as.numeric(wcond),
    jd_converged = isTRUE(fit$jd_converged),
    jd_iterations = as.integer(fit$jd_iterations)
  )
}

compute_synthetic_ivw_start <- function(beta_exp, beta_out, se_exp, se_out, p_threshold = 1e-5) {
  z <- beta_exp / se_exp
  p <- 2 * stats::pnorm(-abs(z))
  keep <- which(is.finite(beta_exp) & is.finite(beta_out) & is.finite(se_out) &
                se_out > 0 & p <= p_threshold)

  # The synthetic focal observations are independent across j, so no external
  # LD clumping is required. Apply the same broad directionality screen used in
  # the LHC-MR smart-start code. If too few SNPs pass, use the strongest 20.
  if (length(keep)) {
    reverse_score <- (abs(beta_exp[keep]) - abs(beta_out[keep])) /
      sqrt(se_exp[keep]^2 + se_out[keep]^2)
    keep <- keep[reverse_score > stats::qnorm(0.05)]
  }
  if (length(keep) < 3L) {
    ord <- order(p)
    keep <- head(ord[is.finite(p[ord])], min(20L, sum(is.finite(p))))
  }
  if (length(keep) < 2L) return(list(beta = 0, n = length(keep), fallback = TRUE))

  w <- 1 / se_out[keep]^2
  den <- sum(w * beta_exp[keep]^2)
  bhat <- if (is.finite(den) && den > 0)
    sum(w * beta_exp[keep] * beta_out[keep]) / den else 0

  list(beta = as.numeric(bhat), n = length(keep), fallback = length(which(p <= p_threshold)) < 3L)
}

recenter_lhcmr_pair_starts <- function(SP_list, dat, idx_lhc) {
  idx_lhc <- as.integer(idx_lhc)
  if (!length(idx_lhc) || anyNA(idx_lhc)) stop("Invalid retained LHC-MR index set for starting-point recentering.")

  # Use ONLY the SNPs actually retained by official calculate_SP(). This avoids
  # giving LHC-MR starting points information from the extra SNPs used only by
  # H-JADE-full.
  ivw_xy <- compute_synthetic_ivw_start(
    dat$beta_x[idx_lhc], dat$beta_y[idx_lhc], dat$se_x[idx_lhc], dat$se_y[idx_lhc]
  )
  ivw_yx <- compute_synthetic_ivw_start(
    dat$beta_y[idx_lhc], dat$beta_x[idx_lhc], dat$se_y[idx_lhc], dat$se_x[idx_lhc]
  )

  old_axy <- as.numeric(SP_list$axy_MR)
  old_ayx <- as.numeric(SP_list$ayx_MR)
  old_ixy <- as.numeric(SP_list$i_XY)

  SP_list$sp_mat[, "sp_axy"] <- SP_list$sp_mat[, "sp_axy"] - old_axy + ivw_xy$beta
  SP_list$sp_mat[, "sp_ayx"] <- SP_list$sp_mat[, "sp_ayx"] - old_ayx + ivw_yx$beta
  SP_list$sp_mat[, "sp_iXY"] <- SP_list$sp_mat[, "sp_iXY"] - old_ixy + 0

  SP_list$axy_MR <- ivw_xy$beta
  SP_list$ayx_MR <- ivw_yx$beta
  SP_list$i_XY <- 0
  SP_list$synthetic_start_diagnostics <- list(
    axy_ivw = ivw_xy$beta, axy_n = ivw_xy$n,
    ayx_ivw = ivw_yx$beta, ayx_n = ivw_yx$n,
    iXY_center = 0
  )
  SP_list
}

prepare_lhc_sp_list <- function(dat, run_dir, M_full, scenario, rep_id) {
  # Follow the official package flow faithfully: merge all N_INPUT rows first,
  # then let calculate_SP() itself retain every SNP_FILTER-th row.
  ss <- make_lhc_sumstats(dat, seq_len(N_INPUT))
  refs <- write_lhc_reference_files(dat, run_dir, seq_len(N_INPUT))

  merge_rds <- file.path(run_dir, "official_merged_input.rds")
  sp_rds <- file.path(run_dir, "official_SP_list_pairstarts.rds")
  merge_time_rds <- file.path(run_dir, "timing_merge_sec.rds")
  sp_time_rds <- file.path(run_dir, "timing_calculateSP_sec.rds")

  t_merge <- if (file.exists(merge_time_rds)) as.numeric(readRDS(merge_time_rds)) else NA_real_
  if (file.exists(merge_rds)) {
    merged <- readRDS(merge_rds)
  } else {
    cat(sprintf("[%s rep %d] merge_sumstats: start (N=%d)\n", scenario, rep_id, N_INPUT))
    t0 <- proc.time()[[3]]
    merged <- suppressMessages(lhcMR::merge_sumstats(
      input.files = list(as.data.frame(ss$X), as.data.frame(ss$Y)),
      trait.names = c("Trait1", "Trait2"),
      LD.filepath = refs$ld, rho.filepath = refs$rho
    ))
    t_merge <- proc.time()[[3]] - t0
    cat(sprintf("[%s rep %d] merge_sumstats: done in %.1f sec\n", scenario, rep_id, t_merge))
    saveRDS(merged, merge_rds, compress = FALSE)
    saveRDS(t_merge, merge_time_rds)
  }

  # Synthetic harmonisation should retain all N_INPUT observations.
  all_ids <- as.character(dat$ref$RSID)
  if (!("RSID" %in% names(merged)) || nrow(merged) != N_INPUT ||
      !setequal(as.character(merged$RSID), all_ids)) {
    stop("Full synthetic LHC panel changed unexpectedly during merge_sumstats().")
  }

  t_sp <- if (file.exists(sp_time_rds)) as.numeric(readRDS(sp_time_rds)) else NA_real_
  if (file.exists(sp_rds)) {
    SP_list <- readRDS(sp_rds)
  } else {
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    setwd(run_dir)
    set.seed(MASTER_SEED + 100000L + rep_id * 100L + match(scenario, SCENARIOS))
    cat(sprintf(
      "[%s rep %d] calculate_SP: start (SP_single=%d, SP_pair=%d, SNP_filter=%d; expected retained N~%d)\n",
      scenario, rep_id, SP_SINGLE, SP_PAIR, SNP_FILTER, ceiling(N_INPUT / SNP_FILTER)
    ))
    t0 <- proc.time()[[3]]
    SP_list <- suppressMessages(lhcMR::calculate_SP(
      input.df = merged,
      trait.names = c("Trait1", "Trait2"),
      run_ldsc = FALSE, run_MR = FALSE, saveRFiles = FALSE,
      hm3 = NA, ld = NA, nStep = 2,
      SP_single = SP_SINGLE, SP_pair = SP_PAIR,
      SNP_filter = SNP_FILTER, SNP_filter_ldsc = SNP_FILTER,
      nCores = 1L, M = M_full
    ))
    t_sp_raw <- proc.time()[[3]] - t0
    cat(sprintf("[%s rep %d] calculate_SP: raw package stage done in %.1f sec\n",
                scenario, rep_id, t_sp_raw))

    # Verify the official retained panel before recentering pair starts.
    if (is.null(SP_list$input.df_filtered) || !("RSID" %in% names(SP_list$input.df_filtered))) {
      stop("calculate_SP() did not return an identifiable filtered SNP panel.")
    }
    idx_lhc <- match(as.character(SP_list$input.df_filtered$RSID), dat$ref$RSID)
    if (anyNA(idx_lhc)) stop("Could not map calculate_SP() retained SNPs back to the synthetic dataset.")

    # The DGP matches the package's documented every-nth thinning.
    # Stop if the actual retained panel differs.
    expected_idx <- as.integer(dat$idx_lhc_expected)
    if (length(idx_lhc) != length(expected_idx) || !identical(as.integer(idx_lhc), expected_idx)) {
      stop("calculate_SP() retained a different SNP order/panel than the expected every-SNP_filter-th design.")
    }

    # Synthetic rsCMP identifiers cannot use the package's run_MR=TRUE external
    # clumping path. Recenter only the pair-start centres at direction-specific
    # IVW estimates calculated on the SAME retained panel. Random offsets from
    # calculate_SP() are preserved. The DGP has no sample overlap, so iXY is
    # centred at zero. This changes optimisation initialization only.
    SP_list <- recenter_lhcmr_pair_starts(SP_list, dat, idx_lhc)

    t_sp <- proc.time()[[3]] - t0
    data.table::fwrite(
      data.table::as.data.table(SP_list$sp_mat),
      file.path(run_dir, "StartingPoints_recentered.csv")
    )
    saveRDS(SP_list, sp_rds, compress = FALSE)
    saveRDS(t_sp, sp_time_rds)
    setwd(old_wd)
  }

  if (is.null(SP_list$input.df_filtered) || !("RSID" %in% names(SP_list$input.df_filtered))) {
    stop("Cached SP_list lacks an identifiable filtered SNP panel.")
  }
  idx_lhc <- match(as.character(SP_list$input.df_filtered$RSID), dat$ref$RSID)
  if (anyNA(idx_lhc)) stop("Cached SP_list retained SNPs cannot be mapped to the dataset.")
  expected_idx <- as.integer(dat$idx_lhc_expected)
  if (length(idx_lhc) != length(expected_idx) || !identical(as.integer(idx_lhc), expected_idx)) {
    stop("Cached calculate_SP() retained panel differs from the expected official thinning panel.")
  }
  if (nrow(SP_list$sp_mat) != SP_PAIR) {
    stop("calculate_SP() did not return the requested number of pair starting points.")
  }

  list(
    SP_list = SP_list,
    merge_sec = t_merge,
    sp_sec = t_sp,
    refs = refs,
    ss = ss,
    idx_lhc = as.integer(idx_lhc)
  )
}

extract_lhc_indices <- function(SP_list, dat) {
  idx <- dat$idx_lhc_expected
  if (!is.null(SP_list$input.df_filtered) &&
      "RSID" %in% names(SP_list$input.df_filtered)) {
    m <- match(as.character(SP_list$input.df_filtered$RSID), dat$ref$RSID)
    if (!anyNA(m)) idx <- m
  }
  as.integer(idx)
}
  }, envir = envir)
}

lhcmr_validate <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Lightweight one-time validation of the point-only wrapper.
# Uses the actual C1/rep1 preparation cache, but validates only the first
# VALIDATION_STARTS pair starts. This is sufficient to verify that the
# wrapper reproduces lhcMR::lhc_mr() full-data optimisation, without paying
# for a full 50-start official+JK validation run.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lhcMR)
})

lhcmr_config()
lhcmr_point_functions()
lhcmr_functions()
assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
validation_root <- file.path(OUT_ROOT, "_point_wrapper_validation")
dir.create(validation_root, recursive = TRUE, showWarnings = FALSE)
marker <- file.path(validation_root, "VALIDATION_PASS.txt")

marker_current <- FALSE
if (file.exists(marker)) {
  marker_lines <- tryCatch(readLines(marker, warn = FALSE), error = function(e) character())
  marker_current <- any(grepl(paste0("Code schema: ", CODE_SCHEMA_VERSION), marker_lines, fixed = TRUE))
}

if (marker_current) {
  cat("LHC-MR point-only validation already passed for current code schema.\n")
} else {
  if (dir.exists(validation_root)) unlink(validation_root, recursive = TRUE, force = TRUE)
  dir.create(validation_root, recursive = TRUE, showWarnings = FALSE)

  base_rho <- fread(RHO_PATH)
  M_full <- nrow(fread(FULL_BIM_PATH))

  # Use the actual C1/rep1 run directory so merge_sumstats/calculate_SP are
  # computed only once and reused by the formal benchmark.
  run_dir <- file.path(OUT_ROOT, VALIDATION_SCENARIO, sprintf("rep_%03d", VALIDATION_REP))
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
  schema_ok <- FALSE
  if (file.exists(schema_marker)) {
    z <- tryCatch(readLines(schema_marker, warn = FALSE), error = function(e) character())
    schema_ok <- length(z) >= 1L && identical(z[1], CODE_SCHEMA_VERSION)
  }
  if (!schema_ok) {
    unlink(run_dir, recursive = TRUE, force = TRUE)
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    writeLines(CODE_SCHEMA_VERSION, file.path(run_dir, "CODE_SCHEMA.txt"))
  }

  dat_path <- file.path(run_dir, "dataset.rds")
  if (file.exists(dat_path)) {
    dat <- readRDS(dat_path)
  } else {
    dat <- generate_lhcmr_dataset(VALIDATION_REP, VALIDATION_SCENARIO, base_rho, M_full)
    saveRDS(dat, dat_path, compress = TRUE)
  }

  cat("Preparing actual C1/rep1 LHC inputs (this cache will be reused by the final batch).\n")
  prep <- prepare_lhc_sp_list(dat, run_dir, M_full, VALIDATION_SCENARIO, VALIDATION_REP)
  SP_full <- prep$SP_list
  if (nrow(SP_full$sp_mat) < VALIDATION_STARTS) stop("Not enough starts for validation.")

  SP_small <- SP_full
  SP_small$sp_mat <- SP_small$sp_mat[seq_len(VALIDATION_STARTS), , drop = FALSE]

  point_dir <- file.path(validation_root, "point_only")
  dir.create(point_dir, recursive = TRUE, showWarnings = FALSE)
  point_path <- file.path(point_dir, "FullRes_Trait1-Trait2.csv")
  cat(sprintf("Validating wrapper with only %d starts.\n", VALIDATION_STARTS))
  point <- lhcmr_point_only_twostep(
    SP_list = SP_small, trait.names = c("Trait1", "Trait2"), M = M_full,
    write_fullres = TRUE, fullres_path = point_path
  )

  official_dir <- file.path(validation_root, "official_nBlock2")
  dir.create(official_dir, recursive = TRUE, showWarnings = FALSE)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(official_dir)
  set.seed(MASTER_SEED + 900000L)
  # lhc_mr() necessarily continues to a minimal block-JK stage after writing
  # FullRes. The JK is irrelevant for this validation and may print mixture-fit
  # warnings with nBlock=2, so capture all console chatter to a provenance log.
  official_console <- capture.output(
    suppressWarnings(suppressMessages(lhcMR::lhc_mr(
      SP_list = SP_small,
      trait.names = c("Trait1", "Trait2"),
      param = "comp", paral_method = "lapply", nCores = 1L,
      nBlock = VALIDATION_NBLOCK, M = M_full
    ))),
    type = "output"
  )
  writeLines(official_console, file.path(validation_root, "OFFICIAL_VALIDATION_CONSOLE.txt"))
  setwd(old_wd)

  official_path <- file.path(official_dir, "FullRes_Trait1-Trait2.csv")
  if (!file.exists(official_path)) stop("Official validation FullRes was not produced.")
  official <- fread(official_path)
  point_df <- fread(point_path)
  cmp <- compare_fullres_tables(point_df, official, VALIDATION_TOL)

  validation_table <- data.table(
    pass = cmp$pass, tolerance = VALIDATION_TOL,
    max_abs_diff = cmp$max_abs_diff, details = cmp$details,
    validation_starts = VALIDATION_STARTS,
    lhcMR_version = as.character(packageVersion("lhcMR")),
    RemoteSha = utils::packageDescription("lhcMR")$RemoteSha
  )
  fwrite(validation_table, file.path(validation_root, "VALIDATION_COMPARISON.csv"))

  if (!isTRUE(cmp$pass)) stop("Point-only wrapper validation failed: ", cmp$details)

  writeLines(c(
    "LHC-MR POINT-ONLY WRAPPER VALIDATION PASSED",
    "==========================================",
    paste0("Validation starts: ", VALIDATION_STARTS),
    paste0("Tolerance: ", VALIDATION_TOL),
    paste0("Maximum absolute difference: ", format(cmp$max_abs_diff, digits = 10)),
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    "",
    "The validation used only a small subset of starts because equivalence of",
    "the optimisation wrapper does not depend on the number of starts.",
    "The formal benchmark uses 50 starts (SP_PAIR=50) and no jackknife."
  ), marker)
  cat("\nVALIDATION PASSED. Formal batch may now run.\n")
}
  }, envir = envir)
}

lhcmr_batch <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Final C1/C3 focused H-JADE vs LHC-MR benchmark
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
  library(lhcMR)
})

lhcmr_config()
lhcmr_point_functions()
lhcmr_functions()

assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
validation_marker <- file.path(OUT_ROOT, "_point_wrapper_validation", "VALIDATION_PASS.txt")
validation_current <- FALSE
if (file.exists(validation_marker)) {
  marker_lines <- tryCatch(readLines(validation_marker, warn = FALSE), error = function(e) character())
  validation_current <- any(grepl(
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    marker_lines, fixed = TRUE
  ))
}
if (REQUIRE_VALIDATION_MARKER && !validation_current) {
  stop(
    "Point-only wrapper validation has not been passed for the current code schema. Run first:\n  ",
    "lhcmr_validate()"
  )
}

base_rho <- fread(RHO_PATH)
full_bim <- fread(FULL_BIM_PATH)
M_FULL <- nrow(full_bim)

scenario_spec <- data.table(
  scenario = c("C1_common", "C3_shared_U"),
  direct_slab = c("Gaussian", "Gaussian"),
  shared_U = c(FALSE, TRUE),
  HJADE_model_status = c("Compatible", "Violated: shared heritable source U"),
  LHCMR_model_status = c("Compatible", "Compatible full model"),
  scientific_role = c("Common intersection", "LHC-MR-favourable sensitivity")
)
fwrite(scenario_spec, file.path(OUT_ROOT, "SCENARIO_SPECIFICATION.csv"))

run_one_lhcmr_task <- function(task_row) {
  scenario <- as.character(task_row$scenario)
  rep_id <- as.integer(task_row$rep)
  run_dir <- file.path(OUT_ROOT, scenario, sprintf("rep_%03d", rep_id))
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)

  schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
  schema_current <- FALSE
  if (file.exists(schema_marker)) {
    old_schema <- tryCatch(readLines(schema_marker, warn = FALSE), error = function(e) character())
    schema_current <- length(old_schema) >= 1L && identical(old_schema[1], CODE_SCHEMA_VERSION)
  }
  if (!schema_current) {
    # Invalidate every cached dataset/SP/point result from an older code schema.
    unlink(run_dir, recursive = TRUE, force = TRUE)
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)
    schema_marker <- file.path(run_dir, "CODE_SCHEMA.txt")
    writeLines(CODE_SCHEMA_VERSION, schema_marker)
  }

  est_checkpoint <- file.path(run_dir, "rep_estimates.csv")
  diag_checkpoint <- file.path(run_dir, "rep_diagnostics.csv")
  if (file.exists(est_checkpoint) && file.exists(diag_checkpoint)) {
    old_est <- tryCatch(fread(est_checkpoint), error = function(e) NULL)
    old_diag <- tryCatch(fread(diag_checkpoint), error = function(e) NULL)
    current <- !is.null(old_est) && !is.null(old_diag) &&
      "code_schema_version" %in% names(old_est) &&
      "code_schema_version" %in% names(old_diag) &&
      all(as.character(old_est$code_schema_version) == as.character(CODE_SCHEMA_VERSION)) &&
      all(as.character(old_diag$code_schema_version) == as.character(CODE_SCHEMA_VERSION))
    if (current) return(invisible(TRUE))
    unlink(c(est_checkpoint, diag_checkpoint))
  }

  # Helpers have been loaded by the master run and explicitly exported to workers.

  dat_path <- file.path(run_dir, "dataset.rds")
  if (file.exists(dat_path)) {
    dat <- readRDS(dat_path)
  } else {
    dat <- generate_lhcmr_dataset(rep_id, scenario, base_rho, M_FULL)
    saveRDS(dat, dat_path, compress = FALSE)
  }

  # H-JADE full point estimate on all N_INPUT observations.
  t0 <- proc.time()[[3]]
  hj_full_error <- ""
  hj_full <- tryCatch(
    run_hjade_point_final(dat, seq_len(N_INPUT)),
    error = function(e) {
      hj_full_error <<- conditionMessage(e)
      NULL
    }
  )
  t_hj_full <- proc.time()[[3]] - t0

  # Prepare the official LHC input and exactly pair starting points.
  prep_error <- ""
  prep <- tryCatch(
    prepare_lhc_sp_list(dat, run_dir, M_FULL, scenario, rep_id),
    error = function(e) {
      prep_error <<- conditionMessage(e)
      NULL
    }
  )

  idx_lhc <- dat$idx_lhc_expected
  hj_match <- NULL
  hj_match_error <- ""
  t_hj_match <- NA_real_
  lhc_point <- NULL
  lhc_error <- ""
  t_pair <- NA_real_
  t_merge <- if (!is.null(prep)) prep$merge_sec else NA_real_
  t_sp <- if (!is.null(prep)) prep$sp_sec else NA_real_

  if (!is.null(prep)) {
    idx_lhc <- extract_lhc_indices(prep$SP_list, dat)

    t0 <- proc.time()[[3]]
    hj_match <- tryCatch(
      run_hjade_point_final(dat, idx_lhc),
      error = function(e) {
        hj_match_error <<- conditionMessage(e)
        NULL
      }
    )
    t_hj_match <- proc.time()[[3]] - t0

    point_path <- file.path(run_dir, "FullRes_point_only_Trait1-Trait2.csv")
    point_rds <- file.path(run_dir, "point_only_pair_start_result.rds")
    if (file.exists(point_rds)) {
      lhc_point <- tryCatch(readRDS(point_rds), error = function(e) NULL)
      if (!is.null(lhc_point)) t_pair <- as.numeric(lhc_point$total_pair_point_sec)
    }
    if (is.null(lhc_point)) {
      lhc_point <- tryCatch(
        lhcmr_point_only_twostep(
          prep$SP_list, c("Trait1", "Trait2"), M = M_FULL,
          write_fullres = TRUE, fullres_path = point_path
        ),
        error = function(e) {
          lhc_error <<- conditionMessage(e)
          NULL
        }
      )
      if (!is.null(lhc_point)) {
        t_pair <- lhc_point$total_pair_point_sec
        saveRDS(lhc_point, point_rds, compress = FALSE)
      }
    }
  }

  # Helper for H-JADE rows.
  hj_row <- function(method, fit, runtime, n_used, beta_name, truth) {
    val <- if (is.null(fit)) NA_real_ else as.numeric(fit[[beta_name]])
    data.table(
      scenario = scenario, rep = rep_id, method = method,
      n_used = n_used, beta_name = beta_name,
      direction = ifelse(beta_name == "beta21", "Trait1 -> Trait2", "Trait2 -> Trait1"),
      truth = truth, estimate = val, error = val - truth,
      abs_error = abs(val - truth), runtime_point_sec = runtime
    )
  }

  estimates <- rbindlist(list(
    hj_row("H-JADE full", hj_full, t_hj_full, N_INPUT, "beta21", BETA21_TRUE),
    hj_row("H-JADE full", hj_full, t_hj_full, N_INPUT, "beta12", BETA12_TRUE),
    hj_row("H-JADE LHC-matched", hj_match, t_hj_match, length(idx_lhc), "beta21", BETA21_TRUE),
    hj_row("H-JADE LHC-matched", hj_match, t_hj_match, length(idx_lhc), "beta12", BETA12_TRUE)
  ), fill = TRUE)

  package_best <- if (!is.null(lhc_point)) lhc_point$package_best else NULL
  best_conv <- if (!is.null(lhc_point)) lhc_point$best_converged else NULL

  if (is.null(package_best)) {
    lhc_beta21 <- lhc_beta12 <- NA_real_
    package_conv <- NA_integer_
    package_mll <- NA_real_
  } else {
    lhc_beta21 <- as.numeric(package_best$axy)
    lhc_beta12 <- as.numeric(package_best$ayx)
    package_conv <- as.integer(package_best$conv)
    package_mll <- as.numeric(package_best$mLL)
  }

  primary_ok <- !is.null(package_best) && is.finite(package_mll) &&
    (!MISSING_CONVERGENCE_IS_FAILURE || (!is.na(package_conv) && package_conv == 0L))

  estimates <- rbindlist(list(
    estimates,
    data.table(
      scenario = scenario, rep = rep_id, method = "LHC-MR",
      n_used = length(idx_lhc), beta_name = c("beta21", "beta12"),
      direction = c("Trait1 -> Trait2", "Trait2 -> Trait1"),
      truth = c(BETA21_TRUE, BETA12_TRUE),
      estimate = c(lhc_beta21, lhc_beta12),
      error = c(lhc_beta21 - BETA21_TRUE, lhc_beta12 - BETA12_TRUE),
      abs_error = abs(c(lhc_beta21 - BETA21_TRUE, lhc_beta12 - BETA12_TRUE)),
      runtime_point_sec = t_pair,
      primary_fit_converged = primary_ok
    )
  ), fill = TRUE)

  # Total LHC point-estimation time. If a checkpoint caused merge/SP timing to
  # be NA on a resumed run, total timing is left NA rather than inventing time.
  total_lhc <- if (all(is.finite(c(t_merge, t_sp, t_pair)))) t_merge + t_sp + t_pair else NA_real_
  estimates[method == "LHC-MR", runtime_end_to_end_sec := total_lhc]

  estimates[, code_schema_version := CODE_SCHEMA_VERSION]
  fwrite(estimates, est_checkpoint)

  diagnostics <- data.table(
    scenario = scenario, rep = rep_id,
    N_input = N_INPUT, LHC_filtered_n = length(idx_lhc),
    SP_single = SP_SINGLE, SP_pair = SP_PAIR,
    LHC_merge_input_n = N_INPUT, SNP_filter_inside_calculateSP = SNP_FILTER,
    runtime_HJADE_full_sec = t_hj_full,
    runtime_HJADE_matched_sec = t_hj_match,
    runtime_merge_sec = t_merge,
    runtime_calculate_SP_sec = t_sp,
    runtime_LHC_pair_start_sec = t_pair,
    runtime_LHC_end_to_end_point_sec = total_lhc,
    HJADE_full_error = hj_full_error,
    HJADE_matched_error = hj_match_error,
    LHC_preparation_error = prep_error,
    LHC_pair_error = lhc_error,
    LHC_n_starts = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_starts,
    LHC_n_finite = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_finite,
    LHC_n_converged = if (is.null(lhc_point)) NA_integer_ else lhc_point$n_converged,
    LHC_package_best_mLL = package_mll,
    LHC_package_best_conv = package_conv,
    LHC_package_best_is_converged = primary_ok,
    LHC_start_axy_ivw = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_real_ else as.numeric(prep$SP_list$synthetic_start_diagnostics$axy_ivw),
    LHC_start_axy_n = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_integer_ else as.integer(prep$SP_list$synthetic_start_diagnostics$axy_n),
    LHC_start_ayx_ivw = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_real_ else as.numeric(prep$SP_list$synthetic_start_diagnostics$ayx_ivw),
    LHC_start_ayx_n = if (is.null(prep) || is.null(prep$SP_list$synthetic_start_diagnostics)) NA_integer_ else as.integer(prep$SP_list$synthetic_start_diagnostics$ayx_n),
    LHC_start_iXY = 0,
    LHC_best_converged_mLL = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$mLL),
    LHC_best_converged_beta21 = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$axy),
    LHC_best_converged_beta12 = if (is.null(best_conv)) NA_real_ else as.numeric(best_conv$ayx),
    HJADE_full_stability_product = if (is.null(hj_full)) NA_real_ else hj_full$stability_product,
    HJADE_match_stability_product = if (is.null(hj_match)) NA_real_ else hj_match$stability_product
  )
  diagnostics[, code_schema_version := CODE_SCHEMA_VERSION]
  fwrite(diagnostics, diag_checkpoint)

  invisible(TRUE)
}

task_grid <- CJ(scenario = SCENARIOS, rep = seq_len(Q), sorted = FALSE)
task_grid[, scenario_order := match(scenario, SCENARIOS)]
setorder(task_grid, scenario_order, rep)
task_grid[, scenario_order := NULL]
fwrite(task_grid, file.path(OUT_ROOT, "TASK_GRID.csv"))

cat("\nFinal LHC-MR comparison batch\n")
cat("Scenarios: ", paste(SCENARIOS, collapse = ", "), "\n", sep = "")
cat("Q per scenario: ", Q, "\n", sep = "")
cat("LHC pair starts: ", SP_PAIR, "\n", sep = "")
cat("Configured outer PSOCK worker cap: ", ifelse(RUN_PARALLEL, MC_WORKERS, 1L), "\n", sep = "")

cat("Lightweight wrapper validation passed; launching formal tasks directly.\n")

if (RUN_PARALLEL && MC_WORKERS > 1L) {
  logical_cores <- parallel::detectCores(logical = TRUE)
  physical_cores <- parallel::detectCores(logical = FALSE)
  physical_cap <- if (is.finite(physical_cores)) max(1L, physical_cores - 2L) else MC_WORKERS
  logical_cap <- if (is.finite(logical_cores)) max(1L, logical_cores - 1L) else MC_WORKERS
  workers <- max(1L, min(as.integer(MC_WORKERS), physical_cap, logical_cap, nrow(task_grid)))
  cl <- makeCluster(workers, outfile = "")
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)

  clusterEvalQ(cl, {
    suppressPackageStartupMessages({library(data.table); library(lhcMR)})
    Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    NULL
  })

  export_names <- c(
    "CODE_ROOT", "REFERENCE_ROOT", "OUT_ROOT", "H_JADE_PATH", "MASTER_SEED", "CODE_SCHEMA_VERSION",
    "Q", "N_INPUT", "N_X", "N_Y", "PI_X", "PI_Y", "H2_X", "H2_Y",
    "BETA21_TRUE", "BETA12_TRUE", "PI_U", "TX_TRUE", "TY_TRUE", "SCENARIOS",
    "SP_SINGLE", "SP_PAIR", "SNP_FILTER", "N_BINS", "MISSING_CONVERGENCE_IS_FAILURE",
    "HJADE_MAX_ITER", "HJADE_WHITENING_REL_TOL", "HJADE_DIAG_REL_TOL", "HJADE_STABILITY_TOL",
    "M_FULL", "base_rho",
    "package_bin_local_ld", "generate_compound_source",
    "generate_U_source", "make_rep_reference", "generate_lhcmr_dataset",
    "compute_synthetic_ivw_start", "recenter_lhcmr_pair_starts",
    "make_lhc_sumstats", "write_lhc_reference_files", "run_hjade_point_final",
    "cjade_hetero", "normalize_A",
    "prepare_lhc_sp_list", "extract_lhc_indices", "lhcmr_point_only_twostep",
    "run_one_lhcmr_task"
  )
  clusterExport(cl, export_names, envir = environment())
  task_list <- split(task_grid, seq_len(nrow(task_grid)))
  invisible(parLapplyLB(cl, task_list, run_one_lhcmr_task))
  stopCluster(cl)
} else {
  for (ii in seq_len(nrow(task_grid))) {
    cat("Running ", task_grid$scenario[ii], " rep ", task_grid$rep[ii], "\n", sep = "")
    run_one_lhcmr_task(task_grid[ii])
  }
}

cat("\nBatch run complete. Run lhcmr_summary() and lhcmr_plot() next.\n")
  }, envir = envir)
}

lhcmr_summary <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Summarise the final C1 and C3 point-estimation benchmark
# ============================================================

suppressPackageStartupMessages(library(data.table))
lhcmr_config()

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

est_files <- list.files(OUT_ROOT, pattern = "^rep_estimates\\.csv$", recursive = TRUE, full.names = TRUE)
diag_files <- list.files(OUT_ROOT, pattern = "^rep_diagnostics\\.csv$", recursive = TRUE, full.names = TRUE)

if (!length(est_files)) stop("No rep_estimates.csv files found.")
all_est <- rbindlist(lapply(est_files, fread), fill = TRUE)
all_diag <- if (length(diag_files)) rbindlist(lapply(diag_files, fread), fill = TRUE) else data.table()

# Include only the current schema and the two specified V6 scenarios
# when assembling the comparison summaries.
if (!("code_schema_version" %in% names(all_est))) {
  stop("Combined estimate files do not contain code_schema_version.")
}
all_est <- all_est[as.character(all_est$code_schema_version) == as.character(CODE_SCHEMA_VERSION) &
                   all_est$scenario %in% SCENARIOS]
if (!nrow(all_est)) stop("No current-schema C1/C3 estimate rows found.")
if (nrow(all_diag)) {
  if (!("code_schema_version" %in% names(all_diag))) {
    stop("Combined diagnostic files do not contain code_schema_version.")
  }
  all_diag <- all_diag[as.character(all_diag$code_schema_version) == as.character(CODE_SCHEMA_VERSION) &
                       all_diag$scenario %in% SCENARIOS]
}

setorder(all_est, scenario, method, beta_name, rep)
fwrite(all_est, file.path(OUT_ROOT, "LHCMR_COMPARISON_ESTIMATES_LONG.csv"))
if (nrow(all_diag)) {
  setorder(all_diag, scenario, rep)
  fwrite(all_diag, file.path(OUT_ROOT, "LHCMR_COMPARISON_DIAGNOSTICS.csv"))
}

# Primary descriptive summaries use the actual package minimum-mLL point
# estimate. Convergence is reported separately rather than silently replacing
# it with another start. With Q=5, these are descriptive benchmark summaries.
point_summary <- all_est[, .(
  Q_requested = Q,
  Q_finite = sum(is.finite(estimate)),
  mean_estimate = mean(estimate, na.rm = TRUE),
  bias = mean(estimate - truth, na.rm = TRUE),
  empirical_SD = sd(estimate, na.rm = TRUE),
  RMSE = sqrt(mean((estimate - truth)^2, na.rm = TRUE)),
  mean_abs_error = mean(abs(estimate - truth), na.rm = TRUE),
  median_abs_error = median(abs(estimate - truth), na.rm = TRUE)
), by = .(scenario, method, beta_name, direction, truth, n_used)]
fwrite(point_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_POINT_SUMMARY.csv"))

# Full five-dataset table: preferred object for the paper/supplement because
# Q=5 is too small for strong Monte Carlo-efficiency claims.
five_dataset <- dcast(
  all_est,
  scenario + rep + beta_name + direction + truth ~ method,
  value.var = "estimate"
)
fwrite(five_dataset, file.path(OUT_ROOT, "LHCMR_COMPARISON_FIVE_DATASETS.csv"))

if (nrow(all_diag)) {
  failure_summary <- all_diag[, .(
    Q = .N,
    HJADE_full_failure_rate = mean(!is.na(HJADE_full_error) & nzchar(HJADE_full_error)),
    HJADE_matched_failure_rate = mean(!is.na(HJADE_matched_error) & nzchar(HJADE_matched_error)),
    LHC_preparation_failure_rate = mean(!is.na(LHC_preparation_error) & nzchar(LHC_preparation_error)),
    LHC_pair_failure_rate = mean(!is.na(LHC_pair_error) & nzchar(LHC_pair_error)),
    LHC_package_best_nonconvergence_rate = mean(!LHC_package_best_is_converged, na.rm = TRUE),
    mean_LHC_converged_starts = mean(LHC_n_converged, na.rm = TRUE),
    min_LHC_converged_starts = if (all(is.na(LHC_n_converged))) NA_real_ else min(LHC_n_converged, na.rm = TRUE)
  ), by = scenario]
  fwrite(failure_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_FAILURE_SUMMARY.csv"))

  runtime_summary <- all_diag[, .(
    Q = .N,
    median_HJADE_full_sec = median(runtime_HJADE_full_sec, na.rm = TRUE),
    median_HJADE_matched_sec = median(runtime_HJADE_matched_sec, na.rm = TRUE),
    median_LHC_merge_sec = median(runtime_merge_sec, na.rm = TRUE),
    median_LHC_calculateSP_sec = median(runtime_calculate_SP_sec, na.rm = TRUE),
    median_LHC_pair50_sec = median(runtime_LHC_pair_start_sec, na.rm = TRUE),
    median_LHC_end_to_end_point_sec = median(runtime_LHC_end_to_end_point_sec, na.rm = TRUE)
  ), by = scenario]
  fwrite(runtime_summary, file.path(OUT_ROOT, "LHCMR_COMPARISON_RUNTIME_SUMMARY.csv"))
}

writeLines(c(
  "FINAL H-JADE vs LHC-MR FOCUSED BENCHMARK",
  "========================================",
  "",
  "Primary scientific outputs:",
  "  LHCMR_COMPARISON_FIVE_DATASETS.csv",
  "  LHCMR_COMPARISON_POINT_SUMMARY.csv",
  "  LHCMR_COMPARISON_FAILURE_SUMMARY.csv",
  "  LHCMR_COMPARISON_RUNTIME_SUMMARY.csv",
  "",
  "Interpretation policy:",
  "  * Q=5 per scenario: show all five estimates; treat bias/RMSE as descriptive.",
  "  * No coverage or SE comparison is made in C1 and C3.",
  "  * LHC timing is point estimation only: merge_sumstats on all 5000 rows + calculate_SP with SNP_filter=10 + 50-start pair fit.",
  "  * H-JADE timing is point fit only and excludes MBB.",
  "  * H-JADE full uses all 5000 observations; H-JADE matched and LHC-MR use",
  "    exactly the same panel retained by official calculate_SP(SNP_filter=10)",
  "    (about 500 observations). merge_sumstats itself receives all 5000 rows.",
  "  * Package-selected non-converged LHC solutions are retained in raw output",
  "    but explicitly flagged; best-converged solutions are diagnostic only."
), file.path(OUT_ROOT, "READ_ME_FIRST_AFTER_RUN.txt"))

cat("Summary files written to:\n  ", OUT_ROOT, "\n", sep = "")
  }, envir = envir)
}

lhcmr_plot <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Plot all five benchmark estimates for C1 and C3, separately by direction.
# Run after lhcmr_summary().
# ============================================================

suppressPackageStartupMessages(library(data.table))
lhcmr_config()

path <- file.path(OUT_ROOT, "LHCMR_COMPARISON_ESTIMATES_LONG.csv")
if (!file.exists(path)) stop("Missing ", path, ". Run lhcmr_summary() first.")
dt <- fread(path)

scenario_levels <- SCENARIOS
scenario_labels <- c(C1_common = "Common model", C3_shared_U = "Shared U")[scenario_levels]
methods <- c("H-JADE full", "H-JADE LHC-matched", "LHC-MR")
method_labels <- c(sprintf("H-JADE (%d)", N_INPUT), "H-JADE (LHC-matched)", "LHC-MR")
method_pch <- c(16, 15, 17)
method_col <- c("#1f77b4", "#ff7f0e", "#2ca02c")
offsets <- c(-0.17, 0, 0.17)

make_plot <- function(target_beta, truth, stub, ylab_expr) {
  d <- dt[dt$beta_name == target_beta]
  if (!nrow(d)) stop("No rows for ", target_beta)

  draw <- function() {
    xr <- c(0.55, length(scenario_levels) + 0.45)
    yr <- range(c(d$estimate[is.finite(d$estimate)], truth), finite = TRUE)
    pad <- max(0.05, diff(yr) * 0.12)
    plot(NA, NA, xlim = xr, ylim = c(yr[1] - pad, yr[2] + pad),
         xaxt = "n", xlab = "", ylab = ylab_expr)
    axis(1, at = seq_along(scenario_levels), labels = scenario_labels)
    abline(h = truth, lty = 2, lwd = 1.4)

    for (ii in seq_along(methods)) {
      z <- d[method == methods[ii]]
      for (ss in seq_along(scenario_levels)) {
        zz <- z[scenario == scenario_levels[ss]][order(rep)]
        if (!nrow(zz)) next
        jitter_rep <- if (nrow(zz) == 1L) 0 else seq(-0.05, 0.05, length.out = nrow(zz))
        xx <- ss + offsets[ii] + jitter_rep
        points(xx, zz$estimate, pch = method_pch[ii], col = method_col[ii], cex = 1.0)

        # Explicitly flag a package-selected non-converged LHC point estimate.
        if (methods[ii] == "LHC-MR" && "primary_fit_converged" %in% names(zz)) {
          bad <- which(!is.na(zz$primary_fit_converged) & !zz$primary_fit_converged & is.finite(zz$estimate))
          if (length(bad)) points(xx[bad], zz$estimate[bad], pch = 4, cex = 1.4, lwd = 1.5)
        }
      }
    }

    legend("bottomleft", legend = c(method_labels, "Truth", "LHC non-converged selected fit"),
           pch = c(method_pch, NA, 4), col = c(method_col, "black", "black"),
           lty = c(NA, NA, NA, 2, NA), lwd = c(NA, NA, NA, 1.4, NA),
           bty = "n", cex = 0.9)
  }

  pdf(file.path(OUT_ROOT, paste0(stub, ".pdf")), width = 8.4, height = 5.2, useDingbats = FALSE)
  draw(); dev.off()
  png(file.path(OUT_ROOT, paste0(stub, ".png")), width = 1500, height = 900, res = 160)
  draw(); dev.off()
}

make_plot(
  "beta12", BETA12_TRUE, "lhcmr_focused_beta12_estimates_final",
  expression(hat(beta)[12]~" (Trait 2 -> Trait 1)")
)
make_plot(
  "beta21", BETA21_TRUE, "lhcmr_focused_beta21_estimates_final",
  expression(hat(beta)[21]~" (Trait 1 -> Trait 2)")
)

cat("LHC-MR comparison figures written to:\n  ", OUT_ROOT, "\n", sep = "")
  }, envir = envir)
}

lhcmr_suite <- function(envir = .GlobalEnv) {
  evalq({
# Complete LHC-MR comparison batch.
# Safe to rerun: current-schema validation and per-dataset results are checkpointed.
# Formal LHC-MR point fits use SP_pair=50; no 30->50 sensitivity stage exists.

lhcmr_config()

validation_marker <- file.path(
  OUT_ROOT, "_point_wrapper_validation", "VALIDATION_PASS.txt"
)
validation_current <- FALSE
if (file.exists(validation_marker)) {
  marker_lines <- tryCatch(readLines(validation_marker, warn = FALSE), error = function(e) character())
  validation_current <- any(grepl(
    paste0("Code schema: ", CODE_SCHEMA_VERSION),
    marker_lines, fixed = TRUE
  ))
}
if (!validation_current) {
  lhcmr_validate()
} else {
  cat("Current-schema LHC point-wrapper validation marker found; skipping validation rerun.\n")
}

lhcmr_batch()
lhcmr_summary()
lhcmr_plot()
  }, envir = envir)
}

lhcmr_check <- function(envir = .GlobalEnv) {
  evalq({
lhcmr_config()

required_pkgs <- c("data.table", "parallel", "lhcMR")
missing <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

required_files <- c(
  file.path(.project_dir, c("helpers.R", "hjade.R", "simulation_lhcmr.R")),
  RHO_PATH, FULL_BIM_PATH
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Missing file(s):\n", paste(missing_files, collapse = "\n"))

lhcmr_point_functions()
sha <- assert_lhcmr_commit(EXPECTED_REMOTE_SHA, STOP_IF_SHA_DIFF)

cat("Environment check passed.\n")
cat("R: ", R.version.string, "\n", sep = "")
cat("lhcMR: ", as.character(packageVersion("lhcMR")), "\n", sep = "")
cat("RemoteSha: ", sha, "\n", sep = "")
cat("Logical cores: ", parallel::detectCores(logical = TRUE), "\n", sep = "")
cat("Physical cores: ", parallel::detectCores(logical = FALSE), "\n", sep = "")
cat("Configured outer workers: ", MC_WORKERS, "\n", sep = "")
cat("Causal truths: beta12=", BETA12_TRUE, ", beta21=", BETA21_TRUE, "\n", sep = "")
cat("LHC official flow: merge N=", N_INPUT, "; calculate_SP SNP_filter=", SNP_FILTER,
    " (retained ~", ceiling(N_INPUT / SNP_FILTER), "); SP_single=", SP_SINGLE,
    "; SP_pair=", SP_PAIR, "\n", sep = "")
  }, envir = envir)
}
