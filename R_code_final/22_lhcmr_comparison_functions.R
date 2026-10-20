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

    # Our DGP was implementation-matched to the package's documented every-nth
    # thinning. Fail loudly if the actual retained panel differs.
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
