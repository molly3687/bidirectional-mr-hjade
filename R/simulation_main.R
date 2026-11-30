# Load with source("simulation_main.R"); then call main_suite()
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

# Primary simulations, estimates, and summary tables.

main_config <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Main simulation configuration for the bi-directional MR paper
# Setups 1--6 + H-JADE + directional MR/RAPS + Li--Ye focusing
# ============================================================

CODE_DIR <- getwd()

# Each setup/N combination is written to its own subdirectory here.
OUTPUT_ROOT <- file.path(getwd(), "outputs", "simulations", "main")

# Monte Carlo and H-JADE bootstrap repetitions used in the paper.
Q_MC <- 200L
B_BOOT <- 200L

# Parallelisation is over Monte Carlo replications.
# On the target 8-physical-core/16-thread Windows laptop, cap PSOCK workers at 6
# and leave two physical cores free to reduce oversubscription/thermal throttling.
RUN_PARALLEL <- TRUE
MAX_CORES <- 6L
VERBOSE <- TRUE
PRINT_EVERY <- 10L

# Checkpoint schema. Any older checkpoint is automatically discarded.
CHECKPOINT_SCHEMA_VERSION <- "main-v3-datatable-fix-20260908"

# Main simulation dimensions.
N_VALUES <- c(2000L, 5000L)
GWAS_N1 <- 30000L
GWAS_N2 <- 30000L

# Synthetic LD blocks.
# LD block size is fixed across N and the six primary setups, so N=2000
# is a prefix experiment of N=5000 under the same LD construction.
LD_BLOCK_SIZE <- 250L
LD_SEED <- 20260523L
USE_BANDED_LD <- FALSE
LD_BAND_LAG <- 50L

# Direction-specific conventional-MR/RAPS instrument selection.
P_THRESHOLD <- 1e-5
CLUMP_R2 <- 0.001

# H-JADE numerical settings.
HJADE_MAX_ITER <- 500L
HJADE_WHITENING_REL_TOL <- 1e-10
HJADE_DIAG_REL_TOL <- 1e-10
HJADE_STABILITY_TOL <- 1e-8

# Moving block bootstrap.
# l_N = round(c * N^(1/3)); c=2 is the value used in the existing simulations.
BOOT_BLOCK_LENGTH_MULTIPLIER <- 2
MIN_BOOT_SUCCESS_RATE <- 0.90

# The direct-effect distribution is deliberately NOT rescaled with N.
# This matches the asymptotic theory: alpha_j are iid from a fixed distribution.
# No target-h2 calibration is applied.

# MR-RAPS uses the current TwoSampleMR robust default specification explicitly.
RAPS_OVER_DISPERSION <- TRUE
RAPS_LOSS_FUNCTION <- "huber"
RAPS_SHRINKAGE <- FALSE

# Li--Ye focusing comparison.
# The Li--Ye reference functions are included in focusing.R. The comparison
# uses the three specified focused testing procedures.
RUN_LIYE_FOCUSING <- TRUE
FOCUS_ROUGH_SCREEN_P <- 0.05
FOCUS_CLUMP_P1 <- 1e-5
FOCUS_CLUMP_R2 <- 0.001
FOCUS_CONFIDENCE_LEVEL <- 0.95
FOCUS_MEDIAN_NBS <- 300L
FOCUS_METHOD_SPECS <- data.frame(
  method = c("Focused IVW", "Focused IVW", "Focused Median"),
  method_label = c("Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)"),
  tau_f = c(1.2, 1.5, 1.5),
  stringsAsFactors = FALSE
)

# Six designs reported in the manuscript.
MAIN_SETUP_TABLE <- data.frame(
  setup = 1:6,
  ld_scenario = c("homogeneous", "homogeneous", "homogeneous", "hotspot", "hotspot", "hotspot"),
  rho_ld = c(0.70, 0.40, 0.80, 0.80, 0.80, 0.80),
  beta12 = c(0.00, -0.40, -0.40, -0.40, -0.40, -0.40),
  beta21 = c(0.50, 0.50, 0.50, 0.50, 0.50, 0.50),
  pi_large = c(0.09, 0.09, 0.09, 0.09, 0.05, 0.05),
  sd_small_1 = c(0.000, 0.000, 0.000, 0.000, 0.000, 0.003),
  sd_large_1 = c(0.060, 0.060, 0.060, 0.060, 0.030, 0.030),
  sd_small_2 = c(0.000, 0.000, 0.000, 0.000, 0.000, 0.003),
  sd_large_2 = c(0.050, 0.050, 0.050, 0.050, 0.025, 0.025),
  stringsAsFactors = FALSE
)
  }, envir = envir)
}

main_functions <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Shared functions for primary bi-directional MR simulations
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(Matrix)
  library(parallel)
  library(foreach)
  library(doParallel)
})

quiet_value <- function(expr) {
  zz <- file(base::nullfile(), open = "wt")
  sink(zz)
  on.exit({
    sink()
    close(zz)
  }, add = TRUE)
  suppressMessages(suppressWarnings(force(expr)))
}

check_required_packages <- function() {
  required <- c("data.table", "TwoSampleMR", "mr.raps", "Matrix", "foreach", "doParallel")
  ok <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
  if (!all(ok)) {
    stop(
      "Missing required package(s): ",
      paste(required[!ok], collapse = ", "),
      ". Run 00_check_environment.R first."
    )
  }
  invisible(TRUE)
}

pval_from_z <- function(beta, se) {
  out <- rep(NA_real_, length(beta))
  ok <- is.finite(beta) & is.finite(se) & se > 0
  out[ok] <- 2 * pnorm(-abs(beta[ok] / se[ok]))
  out
}

# Generate a mixture N(0, sd_small^2) / N(0, sd_large^2) using separate
# RNG streams for mixture indicators and Gaussian draws. This guarantees that
# the N=2000 draw is exactly a prefix of the N=5000 draw when seed_base is fixed.
rmixture_norm_nested <- function(n, pi_large, sd_small, sd_large, seed_base) {
  set.seed(seed_base + 1L)
  is_large <- rbinom(n, size = 1L, prob = pi_large)
  set.seed(seed_base + 2L)
  z_small <- rnorm(n)
  set.seed(seed_base + 3L)
  z_large <- rnorm(n)
  sd_small * z_small * (1 - is_large) + sd_large * z_large * is_large
}

runif_nested <- function(n, min, max, seed_value) {
  set.seed(seed_value)
  runif(n, min = min, max = max)
}

rnorm_nested <- function(n, seed_value) {
  set.seed(seed_value)
  rnorm(n)
}

get_ar1_matrix <- function(block_size, rho) {
  d <- abs(outer(seq_len(block_size), seq_len(block_size), "-"))
  rho^d
}

get_banded_ar1_matrix <- function(block_size, rho, m_lag) {
  d <- abs(outer(seq_len(block_size), seq_len(block_size), "-"))
  R_raw <- rho^d
  R_raw[d > m_lag] <- 0
  as.matrix(Matrix::nearPD(R_raw, corr = TRUE)$mat)
}

make_block_indices <- function(N, block_size) {
  list(
    block_id = (seq_len(N) - 1L) %/% block_size + 1L,
    pos_in_block = (seq_len(N) - 1L) %% block_size + 1L,
    n_blocks = ceiling(N / block_size)
  )
}

generate_rho_blocks_nested <- function(n_blocks, ld_scenario, rho_ld,
                                       ld_seed, n_blocks_reference) {
  if (ld_scenario == "homogeneous") {
    return(rep(rho_ld, n_blocks))
  }

  set.seed(ld_seed)
  if (ld_scenario == "random") {
    rho_ref <- runif(n_blocks_reference, min = 0.10, max = 0.95)
  } else if (ld_scenario == "hotspot") {
    rho_ref <- sample(
      x = c(0.20, 0.40, 0.60, 0.80),
      size = n_blocks_reference,
      replace = TRUE,
      prob = rep(0.25, 4)
    )
  } else {
    stop("Unknown ld_scenario: ", ld_scenario)
  }

  rho_ref[seq_len(n_blocks)]
}

build_R_blocks <- function(N, block_size, n_blocks, rho_blocks,
                           use_banded_ld = FALSE, m_lag = 50L) {
  R_blocks <- vector("list", n_blocks)
  for (b in seq_len(n_blocks)) {
    start <- (b - 1L) * block_size + 1L
    end <- min(b * block_size, N)
    Lb <- end - start + 1L

    R_full <- if (use_banded_ld) {
      get_banded_ar1_matrix(block_size, rho_blocks[b], m_lag)
    } else {
      get_ar1_matrix(block_size, rho_blocks[b])
    }

    R_blocks[[b]] <- R_full[seq_len(Lb), seq_len(Lb), drop = FALSE]
  }
  R_blocks
}

compute_ld_score <- function(N, block_size, n_blocks, R_blocks) {
  ell <- numeric(N)
  for (b in seq_len(n_blocks)) {
    start <- (b - 1L) * block_size + 1L
    end <- min(b * block_size, N)
    ell[start:end] <- rowSums(R_blocks[[b]]^2)
  }
  ell
}

initialize_fixed_ld_environment <- function(N, block_size, ld_scenario, rho_ld,
                                            use_banded_ld, m_lag, ld_seed,
                                            max_N_reference = 5000L) {
  idx <- make_block_indices(N, block_size)
  n_blocks_reference <- ceiling(max_N_reference / block_size)

  rho_blocks <- generate_rho_blocks_nested(
    n_blocks = idx$n_blocks,
    ld_scenario = ld_scenario,
    rho_ld = rho_ld,
    ld_seed = ld_seed,
    n_blocks_reference = n_blocks_reference
  )

  R_blocks <- build_R_blocks(
    N = N,
    block_size = block_size,
    n_blocks = idx$n_blocks,
    rho_blocks = rho_blocks,
    use_banded_ld = use_banded_ld,
    m_lag = m_lag
  )

  ell <- compute_ld_score(N, block_size, idx$n_blocks, R_blocks)
  L_blocks <- lapply(R_blocks, function(R_sub) t(chol(R_sub)))

  list(
    block_id = idx$block_id,
    pos_in_block = idx$pos_in_block,
    n_blocks = idx$n_blocks,
    rho_blocks = rho_blocks,
    R_blocks = R_blocks,
    L_blocks = L_blocks,
    ld_score = ell
  )
}

r2_synth <- function(i, j, block_id, pos_in_block, R_blocks) {
  if (block_id[i] != block_id[j]) return(0)
  b <- block_id[i]
  R_blocks[[b]][pos_in_block[i], pos_in_block[j]]^2
}

ld_clump_greedy <- function(candidates, pvals, block_id, pos_in_block,
                            R_blocks, r2_thresh) {
  if (length(candidates) == 0L) return(integer(0))

  ord <- candidates[order(pvals[candidates], candidates)]
  kept <- integer(0)

  for (idx in ord) {
    if (length(kept) == 0L) {
      kept <- idx
      next
    }

    kept_same_block <- kept[block_id[kept] == block_id[idx]]
    if (length(kept_same_block) == 0L) {
      kept <- c(kept, idx)
      next
    }

    too_close <- any(vapply(
      kept_same_block,
      function(j) r2_synth(idx, j, block_id, pos_in_block, R_blocks) > r2_thresh,
      logical(1)
    ))

    if (!too_close) kept <- c(kept, idx)
  }

  kept
}

calc_F <- function(beta, se, inst_idx) {
  if (length(inst_idx) == 0L) return(NA_real_)
  mean((beta[inst_idx] / se[inst_idx])^2)
}

make_tsmr_harmonised <- function(inst_idx, bx, bxse, bx_p, by, byse, by_p,
                                 exposure_id, outcome_id,
                                 exposure_lab, outcome_lab,
                                 eaf_vec, n_exposure, n_outcome) {
  ns <- length(inst_idx)
  if (ns == 0L) return(data.frame())

  pick_by_inst <- function(x) {
    if (length(x) == 1L) rep(x, ns) else x[inst_idx]
  }

  data.frame(
    SNP = sprintf("rs%06d", inst_idx),
    beta.exposure = bx[inst_idx],
    se.exposure = bxse[inst_idx],
    pval.exposure = bx_p[inst_idx],
    effect_allele.exposure = rep("A", ns),
    other_allele.exposure = rep("G", ns),
    eaf.exposure = eaf_vec[inst_idx],
    samplesize.exposure = pick_by_inst(n_exposure),
    beta.outcome = by[inst_idx],
    se.outcome = byse[inst_idx],
    pval.outcome = by_p[inst_idx],
    effect_allele.outcome = rep("A", ns),
    other_allele.outcome = rep("G", ns),
    eaf.outcome = eaf_vec[inst_idx],
    samplesize.outcome = pick_by_inst(n_outcome),
    id.exposure = rep(exposure_id, ns),
    id.outcome = rep(outcome_id, ns),
    exposure = rep(exposure_lab, ns),
    outcome = rep(outcome_lab, ns),
    mr_keep = rep(TRUE, ns),
    remove = rep(FALSE, ns),
    palindromic = rep(FALSE, ns),
    ambiguous = rep(FALSE, ns),
    stringsAsFactors = FALSE
  )
}

MR_METHOD_TABLE <- data.table(
  obj = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_raps"),
  method = c("IVW", "MR-Egger", "Weighted median", "MR-RAPS"),
  seed_offset = c(11L, 12L, 13L, 14L)
)

safe_mr_methods <- function(dat, direction, beta_name, beta_true,
                            seed_base, parameters) {
  ns <- nrow(dat)

  out_list <- lapply(seq_len(nrow(MR_METHOD_TABLE)), function(ii) {
    method_obj <- MR_METHOD_TABLE$obj[ii]
    method_lab <- MR_METHOD_TABLE$method[ii]

    # MR-Egger requires at least three instruments. The same minimum applies
    # to all four direction-specific comparators so they are evaluated
    # on exactly the same selected/clumped panel.
    if (ns < 3L) {
      return(data.table(
        method = method_lab, direction = direction, beta_name = beta_name,
        beta_true = beta_true, nsnp = ns, estimate = NA_real_, se = NA_real_,
        pval = NA_real_, fit_success = FALSE,
        failure_reason = "fewer than 3 selected/clumped instruments",
        runtime_sec = NA_real_
      ))
    }

    set.seed(seed_base + MR_METHOD_TABLE$seed_offset[ii])
    t0 <- proc.time()[["elapsed"]]

    ans <- tryCatch({
      res <- quiet_value(TwoSampleMR::mr(
        dat,
        parameters = parameters,
        method_list = method_obj
      ))
      runtime_sec <- proc.time()[["elapsed"]] - t0
      res <- as.data.table(res)
      if (nrow(res) < 1L) stop("TwoSampleMR returned no result row")

      data.table(
        method = method_lab,
        direction = direction,
        beta_name = beta_name,
        beta_true = beta_true,
        nsnp = res$nsnp[1],
        estimate = res$b[1],
        se = res$se[1],
        pval = res$pval[1],
        fit_success = is.finite(res$b[1]),
        failure_reason = NA_character_,
        runtime_sec = runtime_sec
      )
    }, error = function(e) {
      runtime_sec <- proc.time()[["elapsed"]] - t0
      data.table(
        method = method_lab, direction = direction, beta_name = beta_name,
        beta_true = beta_true, nsnp = ns, estimate = NA_real_, se = NA_real_,
        pval = NA_real_, fit_success = FALSE,
        failure_reason = conditionMessage(e),
        runtime_sec = runtime_sec
      )
    })

    ans
  })

  rbindlist(out_list, fill = TRUE)
}

run_HJADE <- function(dt_use, max_iter, whitening_rel_tol,
                      diag_rel_tol, stability_tol) {
  N_use <- nrow(dt_use)
  if (N_use < 10L) stop("Too few valid SNPs for H-JADE.")

  X <- rbind(dt_use$beta_tilde_trait1, dt_use$beta_tilde_trait2)
  Sigma_arr <- array(0, dim = c(2L, 2L, N_use))
  Sigma_arr[1, 1, ] <- dt_use$se_tilde_trait1^2
  Sigma_arr[2, 2, ] <- dt_use$se_tilde_trait2^2

  fit <- cjade_hetero(
    X = X,
    Sigmas = Sigma_arr,
    m = 2L,
    max_iter = max_iter,
    whitening_rel_tol = whitening_rel_tol,
    fail_on_nonpositive_whitening = TRUE,
    return_diagnostics = TRUE
  )

  if (!isTRUE(fit$jd_converged)) {
    stop("H-JADE joint diagonalisation reached max_iter without convergence.")
  }

  rec <- normalize_A(
    fit$A,
    diag_rel_tol = diag_rel_tol,
    stability_tol = stability_tol,
    require_unique_stable = TRUE,
    return_diagnostics = TRUE
  )

  list(
    estimate = c(beta12 = rec$beta12, beta21 = rec$beta21),
    diagnostics = data.table(
      whitening_eig_min = min(fit$whitening_eigenvalues),
      whitening_eig_max = max(fit$whitening_eigenvalues),
      whitening_condition = max(fit$whitening_eigenvalues) / min(fit$whitening_eigenvalues),
      jd_iterations = fit$jd_iterations,
      max_imaginary_mixing = fit$max_imaginary_mixing,
      stability_product = rec$stability_product,
      recovery_permutation = paste(rec$permutation, collapse = "-")
    )
  )
}

make_ld_moving_block_boot_indices <- function(dt_use, boot_block_length) {
  n_total <- nrow(dt_use)
  if (n_total < 10L) stop("Too few SNPs for moving block bootstrap.")

  idx_dt <- data.table(
    row_id = seq_len(n_total),
    block_id = dt_use$block_id,
    pos_in_block = dt_use$pos_in_block
  )
  setorder(idx_dt, block_id, pos_in_block)

  boot_idx_all <- integer(0)
  for (bb in sort(unique(idx_dt$block_id))) {
    rows_bb <- idx_dt[block_id == bb, row_id]
    nb <- length(rows_bb)
    if (nb == 0L) next

    l_b <- min(as.integer(boot_block_length), nb)
    starts <- seq_len(nb - l_b + 1L)
    boot_idx_b <- integer(0)

    while (length(boot_idx_b) < nb) {
      ss <- sample(starts, size = 1L)
      boot_idx_b <- c(boot_idx_b, rows_bb[ss:(ss + l_b - 1L)])
    }

    boot_idx_all <- c(boot_idx_all, boot_idx_b[seq_len(nb)])
  }

  if (length(boot_idx_all) != n_total) {
    stop("Bootstrap sample size does not match original sample size.")
  }
  boot_idx_all
}

bootstrap_HJADE <- function(dt_use, B_boot, boot_block_length,
                            max_iter, whitening_rel_tol,
                            diag_rel_tol, stability_tol,
                            min_success_rate, seed_base) {
  boot_mat <- matrix(NA_real_, nrow = B_boot, ncol = 2L,
                     dimnames = list(NULL, c("beta12", "beta21")))
  fail_reason <- rep(NA_character_, B_boot)

  for (bb in seq_len(B_boot)) {
    set.seed(seed_base + bb)
    ans <- tryCatch({
      boot_idx <- make_ld_moving_block_boot_indices(dt_use, boot_block_length)
      dt_boot <- copy(dt_use[boot_idx])
      fit <- run_HJADE(
        dt_boot, max_iter, whitening_rel_tol, diag_rel_tol, stability_tol
      )
      boot_mat[bb, ] <- fit$estimate[c("beta12", "beta21")]
      TRUE
    }, error = function(e) {
      fail_reason[bb] <<- conditionMessage(e)
      FALSE
    })
  }

  joint_ok <- is.finite(boot_mat[, 1]) & is.finite(boot_mat[, 2])
  n_success <- sum(joint_ok)
  success_rate <- n_success / B_boot

  V <- matrix(NA_real_, nrow = 2L, ncol = 2L,
              dimnames = list(c("beta12", "beta21"), c("beta12", "beta21")))
  inference_success <- success_rate >= min_success_rate && n_success >= 5L
  if (inference_success) {
    V <- stats::cov(boot_mat[joint_ok, , drop = FALSE])
  }

  fail_dt <- data.table(reason = fail_reason[!is.na(fail_reason)])
  if (nrow(fail_dt) > 0L) {
    fail_dt <- fail_dt[, .N, by = reason][order(-N)]
  }

  list(
    covariance = V,
    se = sqrt(diag(V)),
    boot_estimates = boot_mat,
    n_success = n_success,
    n_failure = B_boot - n_success,
    success_rate = success_rate,
    inference_success = inference_success,
    failure_summary = fail_dt
  )
}

source_moment_diagnostics <- function(alpha, S_norm) {
  safe_kurt <- function(x) {
    v <- mean((x - mean(x))^2)
    if (!is.finite(v) || v <= 0) return(NA_real_)
    mean((x - mean(x))^4) / v^2 - 3
  }

  data.table(
    mean_alpha1 = mean(alpha[, 1]),
    mean_alpha2 = mean(alpha[, 2]),
    var_alpha1 = var(alpha[, 1]),
    var_alpha2 = var(alpha[, 2]),
    cor_alpha12 = cor(alpha[, 1], alpha[, 2]),
    excess_kurt_alpha1 = safe_kurt(alpha[, 1]),
    excess_kurt_alpha2 = safe_kurt(alpha[, 2]),
    var_ldnorm_source1 = var(S_norm[, 1]),
    var_ldnorm_source2 = var(S_norm[, 2]),
    cor_ldnorm_sources = cor(S_norm[, 1], S_norm[, 2])
  )
}

simulate_one_rep <- function(rep_id, cfg, FIXED_LD, mr_parameters,
                             return_boot_estimates = FALSE) {
  N <- cfg$N
  rep_seed <- 100000000L + as.integer(rep_id) * 10000L

  # Primitive direct effects: fixed distribution, no heritability/N scaling.
  alpha1 <- rmixture_norm_nested(
    N, cfg$pi_large, cfg$sd_small_1, cfg$sd_large_1,
    seed_base = rep_seed + 100L
  )
  alpha2 <- rmixture_norm_nested(
    N, cfg$pi_large, cfg$sd_small_2, cfg$sd_large_2,
    seed_base = rep_seed + 200L
  )
  alpha <- cbind(alpha1, alpha2)

  # LD aggregation S_raw = R alpha.
  S_raw <- matrix(0, nrow = N, ncol = 2L)
  for (b in seq_len(FIXED_LD$n_blocks)) {
    start <- (b - 1L) * cfg$block_size + 1L
    end <- min(b * cfg$block_size, N)
    S_raw[start:end, ] <- FIXED_LD$R_blocks[[b]] %*%
      alpha[start:end, , drop = FALSE]
  }

  B_true <- matrix(c(0, cfg$beta12, cfg$beta21, 0), nrow = 2L, byrow = TRUE)
  A_true <- solve(diag(2L) - B_true)
  Gamma_true <- S_raw %*% t(A_true)

  # EAF is metadata only. The simulation itself is on the standardized-genotype
  # scale used in the theoretical model Z_j with Var(Z_j)=1.
  eaf <- runif_nested(N, 0.05, 0.50, rep_seed + 301L)
  n_eff1 <- runif_nested(N, 8000, cfg$n1, rep_seed + 302L)
  n_eff2 <- runif_nested(N, 8000, cfg$n2, rep_seed + 303L)
  info_score <- runif_nested(N, 0.40, 1.00, rep_seed + 304L)

  # Summary-statistic error scale for standardized genotype associations.
  se1 <- 1 / sqrt(n_eff1 * info_score)
  se2 <- 1 / sqrt(n_eff2 * info_score)

  # Locally LD-correlated GWAS errors with the specified marginal SEs.
  z1_raw <- rnorm_nested(N, rep_seed + 401L)
  z2_raw <- rnorm_nested(N, rep_seed + 402L)
  z1 <- numeric(N)
  z2 <- numeric(N)
  for (b in seq_len(FIXED_LD$n_blocks)) {
    start <- (b - 1L) * cfg$block_size + 1L
    end <- min(b * cfg$block_size, N)
    z1[start:end] <- as.numeric(FIXED_LD$L_blocks[[b]] %*% z1_raw[start:end])
    z2[start:end] <- as.numeric(FIXED_LD$L_blocks[[b]] %*% z2_raw[start:end])
  }

  beta_hat1 <- Gamma_true[, 1] + z1 * se1
  beta_hat2 <- Gamma_true[, 2] + z2 * se2
  p1 <- pval_from_z(beta_hat1, se1)
  p2 <- pval_from_z(beta_hat2, se2)

  # ----------------------------------------------------------
  # Direction-specific conventional MR and MR-RAPS
  # ----------------------------------------------------------
  inst_t1_to_t2 <- ld_clump_greedy(
    which(p1 < cfg$p_threshold), p1,
    FIXED_LD$block_id, FIXED_LD$pos_in_block,
    FIXED_LD$R_blocks, cfg$clump_r2
  )
  inst_t2_to_t1 <- ld_clump_greedy(
    which(p2 < cfg$p_threshold), p2,
    FIXED_LD$block_id, FIXED_LD$pos_in_block,
    FIXED_LD$R_blocks, cfg$clump_r2
  )

  dat_t1_to_t2 <- make_tsmr_harmonised(
    inst_t1_to_t2, beta_hat1, se1, p1, beta_hat2, se2, p2,
    "trait1", "trait2", "Trait1", "Trait2", eaf, n_eff1, n_eff2
  )
  dat_t2_to_t1 <- make_tsmr_harmonised(
    inst_t2_to_t1, beta_hat2, se2, p2, beta_hat1, se1, p1,
    "trait2", "trait1", "Trait2", "Trait1", eaf, n_eff2, n_eff1
  )

  mr1 <- safe_mr_methods(
    dat_t1_to_t2, "Trait1 -> Trait2", "beta21", cfg$beta21,
    seed_base = rep_seed + 1000L, parameters = mr_parameters
  )
  mr2 <- safe_mr_methods(
    dat_t2_to_t1, "Trait2 -> Trait1", "beta12", cfg$beta12,
    seed_base = rep_seed + 2000L, parameters = mr_parameters
  )
  mr_res <- rbind(mr1, mr2, fill = TRUE)
  mr_res[, rep := rep_id]
  setcolorder(mr_res, c("rep", setdiff(names(mr_res), "rep")))

  # ----------------------------------------------------------
  # Li--Ye focusing: same GWAS realization, direction-specific
  # screening/clumping, authors' released focusing functions.
  # ----------------------------------------------------------
  focusing_res <- run_liye_focusing_both_directions(
    rep_id = rep_id,
    rep_seed = rep_seed,
    beta_hat1 = beta_hat1, se1 = se1, p1 = p1,
    beta_hat2 = beta_hat2, se2 = se2, p2 = p2,
    FIXED_LD = FIXED_LD,
    cfg = cfg
  )

  # ----------------------------------------------------------
  # H-JADE point estimate and moving-block-bootstrap inference
  # ----------------------------------------------------------
  sqrt_ell <- sqrt(FIXED_LD$ld_score)
  S_norm <- S_raw / sqrt_ell

  dt_use <- data.table(
    block_id = FIXED_LD$block_id,
    pos_in_block = FIXED_LD$pos_in_block,
    beta_tilde_trait1 = beta_hat1 / sqrt_ell,
    se_tilde_trait1 = se1 / sqrt_ell,
    beta_tilde_trait2 = beta_hat2 / sqrt_ell,
    se_tilde_trait2 = se2 / sqrt_ell
  )

  t0 <- proc.time()[["elapsed"]]
  point_fit <- tryCatch(
    run_HJADE(
      dt_use,
      cfg$max_iter_hjade,
      cfg$whitening_rel_tol,
      cfg$diag_rel_tol,
      cfg$stability_tol
    ),
    error = function(e) e
  )
  hjade_point_runtime_sec <- proc.time()[["elapsed"]] - t0

  point_success <- !inherits(point_fit, "error")
  point_error <- if (point_success) NA_character_ else conditionMessage(point_fit)

  if (point_success) {
    hj_est <- point_fit$estimate[c("beta12", "beta21")]
    hj_diag <- copy(point_fit$diagnostics)
  } else {
    hj_est <- c(beta12 = NA_real_, beta21 = NA_real_)
    hj_diag <- data.table(
      whitening_eig_min = NA_real_, whitening_eig_max = NA_real_,
      whitening_condition = NA_real_, jd_iterations = NA_integer_,
      max_imaginary_mixing = NA_real_, stability_product = NA_real_,
      recovery_permutation = NA_character_
    )
  }

  if (point_success) {
    t0 <- proc.time()[["elapsed"]]
    boot <- bootstrap_HJADE(
      dt_use = dt_use,
      B_boot = cfg$B_boot,
      boot_block_length = cfg$boot_block_length,
      max_iter = cfg$max_iter_hjade,
      whitening_rel_tol = cfg$whitening_rel_tol,
      diag_rel_tol = cfg$diag_rel_tol,
      stability_tol = cfg$stability_tol,
      min_success_rate = cfg$min_boot_success_rate,
      seed_base = rep_seed + 100000L
    )
    hjade_boot_runtime_sec <- proc.time()[["elapsed"]] - t0
  } else {
    hjade_boot_runtime_sec <- NA_real_
    boot <- list(
      covariance = matrix(NA_real_, 2, 2),
      se = c(beta12 = NA_real_, beta21 = NA_real_),
      boot_estimates = matrix(NA_real_, nrow = cfg$B_boot, ncol = 2,
                              dimnames = list(NULL, c("beta12", "beta21"))),
      n_success = 0L,
      n_failure = cfg$B_boot,
      success_rate = 0,
      inference_success = FALSE,
      failure_summary = data.table(reason = "point H-JADE fit failed", N = cfg$B_boot)
    )
  }

  hj_se <- boot$se[c("beta12", "beta21")]
  hj_p <- 2 * pnorm(-abs(hj_est / hj_se))
  hj_p[!is.finite(hj_p)] <- NA_real_

  inference_failure_reason <- if (!point_success) {
    point_error
  } else if (!isTRUE(boot$inference_success)) {
    sprintf(
      "bootstrap success rate %.3f below required %.3f",
      boot$success_rate, cfg$min_boot_success_rate
    )
  } else {
    NA_character_
  }

  hj_res <- data.table(
    rep = rep_id,
    method = "H-JADE",
    direction = c("Trait2 -> Trait1", "Trait1 -> Trait2"),
    beta_name = c("beta12", "beta21"),
    beta_true = c(cfg$beta12, cfg$beta21),
    nsnp = N,
    estimate = as.numeric(hj_est),
    se = as.numeric(hj_se),
    pval = as.numeric(hj_p),
    fit_success = point_success,
    inference_success = boot$inference_success,
    failure_reason = inference_failure_reason,
    boot_success = boot$n_success,
    boot_failure = boot$n_failure,
    boot_success_rate = boot$success_rate,
    point_runtime_sec = hjade_point_runtime_sec,
    bootstrap_runtime_sec = hjade_boot_runtime_sec,
    total_runtime_sec = hjade_point_runtime_sec + hjade_boot_runtime_sec
  )
  hj_res[, ci_lower := estimate - qnorm(0.975) * se]
  hj_res[, ci_upper := estimate + qnorm(0.975) * se]
  hj_res[inference_success == FALSE, c("se", "pval", "ci_lower", "ci_upper") :=
           .(NA_real_, NA_real_, NA_real_, NA_real_)]

  source_diag <- source_moment_diagnostics(alpha, S_norm)
  diag_res <- cbind(
    data.table(
      rep = rep_id,
      mean_ld_score = mean(FIXED_LD$ld_score),
      cv_ld_score = sd(FIXED_LD$ld_score) / mean(FIXED_LD$ld_score),
      max_min_ld_score = max(FIXED_LD$ld_score) / min(FIXED_LD$ld_score),
      mean_se_trait1 = mean(se1),
      mean_se_trait2 = mean(se2),
      n_inst_trait1_to_trait2 = length(inst_t1_to_t2),
      n_inst_trait2_to_trait1 = length(inst_t2_to_t1),
      mean_F_trait1_to_trait2 = calc_F(beta_hat1, se1, inst_t1_to_t2),
      mean_F_trait2_to_trait1 = calc_F(beta_hat2, se2, inst_t2_to_t1),
      hjade_point_success = point_success,
      hjade_boot_success_rate = boot$success_rate,
      hjade_point_runtime_sec = hjade_point_runtime_sec,
      hjade_bootstrap_runtime_sec = hjade_boot_runtime_sec
    ),
    source_diag,
    hj_diag
  )

  boot_fail <- copy(boot$failure_summary)
  if (nrow(boot_fail) > 0L) {
    boot_fail[, rep := rep_id]
    setcolorder(boot_fail, c("rep", "reason", "N"))
  }

  out <- list(
    mr_res = mr_res,
    hjade_res = hj_res,
    focusing_res = focusing_res,
    diag_res = diag_res,
    bootstrap_failures = boot_fail,
    pipeline_error = NULL
  )

  if (return_boot_estimates) {
    boot_dt <- as.data.table(boot$boot_estimates)
    boot_dt[, `:=`(rep = rep_id, boot_id = seq_len(.N))]
    setcolorder(boot_dt, c("rep", "boot_id", "beta12", "beta21"))
    out$bootstrap_estimates <- boot_dt
  }

  out
}

summarise_outputs <- function(results, cfg, out_dir, elapsed_min,
                              store_all_boot_draws = FALSE) {
  wilson_interval <- function(x, n, conf = 0.95) {
    if (!is.finite(x) || !is.finite(n) || n <= 0L) return(c(NA_real_, NA_real_))
    z <- qnorm(1 - (1 - conf) / 2)
    phat <- x / n
    denom <- 1 + z^2 / n
    centre <- (phat + z^2 / (2 * n)) / denom
    half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / denom
    c(max(0, centre - half), min(1, centre + half))
  }

  pipeline_errors <- rbindlist(lapply(results, function(x) x$pipeline_error), fill = TRUE)
  valid <- results[vapply(results, function(x) is.null(x$pipeline_error), logical(1))]
  if (length(valid) == 0L) stop("All Monte Carlo replications failed in the replication pipeline. See mc_pipeline_errors.csv or the preflight error.")

  mr_res <- rbindlist(lapply(valid, `[[`, "mr_res"), fill = TRUE)
  hj_res <- rbindlist(lapply(valid, `[[`, "hjade_res"), fill = TRUE)
  focus_res <- rbindlist(lapply(valid, function(x) x$focusing_res), fill = TRUE)
  diag_res <- rbindlist(lapply(valid, `[[`, "diag_res"), fill = TRUE)
  boot_fail <- rbindlist(lapply(valid, `[[`, "bootstrap_failures"), fill = TRUE)

  # ----------------------------------------------------------
  # Point estimation / interval table: conventional MR, RAPS, H-JADE.
  # Li--Ye focusing is a directional testing procedure and is deliberately
  # kept out of bias/RMSE/coverage summaries.
  # ----------------------------------------------------------
  est_all <- rbind(
    mr_res[, .(
      rep, method, direction, beta_name, beta_true, nsnp,
      estimate, se, pval, fit_success,
      inference_success = is.finite(se), failure_reason,
      boot_success = NA_integer_, boot_failure = NA_integer_,
      boot_success_rate = NA_real_,
      point_runtime_sec = runtime_sec,
      bootstrap_runtime_sec = NA_real_,
      total_runtime_sec = runtime_sec
    )],
    hj_res[, .(
      rep, method, direction, beta_name, beta_true, nsnp,
      estimate, se, pval, fit_success, inference_success,
      failure_reason, boot_success, boot_failure, boot_success_rate,
      point_runtime_sec, bootstrap_runtime_sec, total_runtime_sec
    )],
    fill = TRUE
  )

  est_all[, `:=`(
    design_label = cfg$design_label,
    setup = cfg$setup,
    N = cfg$N,
    bias = estimate - beta_true,
    squared_error = (estimate - beta_true)^2,
    ci_lower = estimate - qnorm(0.975) * se,
    ci_upper = estimate + qnorm(0.975) * se
  )]
  est_all[, ci_length := ci_upper - ci_lower]
  est_all[, covered := as.integer(is.finite(ci_lower) & ci_lower <= beta_true & beta_true <= ci_upper)]
  est_all[!is.finite(ci_lower) | !is.finite(ci_upper), covered := NA_integer_]

  mc_summary <- est_all[, .(
    Q_requested = cfg$Q,
    n_fit_success = sum(is.finite(estimate)),
    fit_failure_rate = mean(!is.finite(estimate)),
    mean_estimate = mean(estimate, na.rm = TRUE),
    mean_bias = mean(bias, na.rm = TRUE),
    sd_estimate = sd(estimate, na.rm = TRUE),
    mse = mean(squared_error, na.rm = TRUE),
    rmse = sqrt(mean(squared_error, na.rm = TRUE))
  ), by = .(design_label, setup, N, method, direction, beta_name, beta_true)]
  setorder(mc_summary, beta_name, method)

  ci_summary <- est_all[, .(
    n_ci_success = sum(is.finite(se) & se > 0),
    ci_failure_rate = mean(!(is.finite(se) & se > 0)),
    avg_se = mean(se, na.rm = TRUE),
    avg_ci_length = mean(ci_length, na.rm = TRUE),
    coverage_probability = mean(covered, na.rm = TRUE),
    rejection_probability_005 = mean(pval < 0.05, na.rm = TRUE),
    avg_boot_success_rate = mean(boot_success_rate, na.rm = TRUE)
  ), by = .(design_label, setup, N, method, direction, beta_name, beta_true)]
  setorder(ci_summary, beta_name, method)

  se_sd_compare <- merge(
    mc_summary[, .(design_label, setup, N, method, direction, beta_name, beta_true,
                   empirical_sd = sd_estimate)],
    ci_summary[, .(design_label, setup, N, method, direction, beta_name, beta_true,
                   avg_se, coverage_probability)],
    by = c("design_label", "setup", "N", "method", "direction", "beta_name", "beta_true"),
    all = TRUE
  )
  se_sd_compare[, ratio_avg_se_to_empirical_sd := avg_se / empirical_sd]

  estimation_runtime_summary <- est_all[, .(
    n_runtime = sum(is.finite(total_runtime_sec)),
    median_point_runtime_sec = median(point_runtime_sec, na.rm = TRUE),
    mean_point_runtime_sec = mean(point_runtime_sec, na.rm = TRUE),
    median_bootstrap_runtime_sec = median(bootstrap_runtime_sec, na.rm = TRUE),
    median_total_runtime_sec = median(total_runtime_sec, na.rm = TRUE),
    mean_total_runtime_sec = mean(total_runtime_sec, na.rm = TRUE)
  ), by = .(method, direction)][order(method, direction)]

  method_failures <- est_all[!is.na(failure_reason) & nzchar(failure_reason),
                             .N, by = .(method, direction, failure_reason)][order(method, direction, -N)]

  fwrite(est_all, file.path(out_dir, "mc_all_methods_estimates_long.csv"))
  fwrite(mc_summary, file.path(out_dir, "mc_all_methods_summary_bias_sd_rmse.csv"))
  fwrite(ci_summary, file.path(out_dir, "mc_all_methods_ci_summary.csv"))
  fwrite(se_sd_compare, file.path(out_dir, "mc_se_vs_empirical_sd.csv"))
  fwrite(estimation_runtime_summary, file.path(out_dir, "method_runtime_summary.csv"))
  fwrite(diag_res, file.path(out_dir, "mc_diagnostics.csv"))
  fwrite(method_failures, file.path(out_dir, "method_failure_summary.csv"))
  if (nrow(boot_fail) > 0L) fwrite(boot_fail, file.path(out_dir, "hjade_bootstrap_failure_summary.csv"))
  if (nrow(pipeline_errors) > 0L) fwrite(pipeline_errors, file.path(out_dir, "mc_pipeline_errors.csv"))

  # ----------------------------------------------------------
  # Li--Ye focusing raw results and rejection summaries.
  # ----------------------------------------------------------
  focus_summary <- data.table()
  focus_failures <- data.table()

  if (nrow(focus_res) > 0L) {
    focus_res[, `:=`(
      design_label = cfg$design_label,
      setup = cfg$setup,
      N = cfg$N,
      metric_role = ifelse(beta_true == 0, "type_I_error", "power")
    )]

    focus_summary <- focus_res[, {
      valid_rej <- !is.na(reject_005)
      n_valid <- sum(valid_rej)
      n_reject <- sum(reject_005[valid_rej])
      rate <- if (n_valid > 0L) n_reject / n_valid else NA_real_
      ci <- wilson_interval(n_reject, n_valid)
      list(
        Q_requested = cfg$Q,
        Q_valid = n_valid,
        Q_failed = cfg$Q - n_valid,
        rejection_count = n_reject,
        rejection_rate = rate,
        mc_se = if (n_valid > 0L) sqrt(rate * (1 - rate) / n_valid) else NA_real_,
        wilson_lower = ci[1],
        wilson_upper = ci[2],
        mean_rough_screen_n = mean(rough_screen_n, na.rm = TRUE),
        mean_index_eligible_n = mean(index_eligible_n, na.rm = TRUE),
        mean_candidate_p = mean(candidate_p, na.rm = TRUE),
        min_candidate_p = min(candidate_p, na.rm = TRUE),
        max_candidate_p = max(candidate_p, na.rm = TRUE),
        mean_strong_exp_n = mean(strong_exp_n, na.rm = TRUE),
        mean_focused_n = mean(focused_n, na.rm = TRUE),
        min_focused_n = min(focused_n, na.rm = TRUE),
        max_focused_n = max(focused_n, na.rm = TRUE),
        small_focused_rule_rate = mean(small_focused_rule_trigger, na.rm = TRUE),
        empty_candidate_panel_rate = mean(empty_candidate_panel, na.rm = TRUE),
        median_preprocess_runtime_sec = median(preprocess_runtime_sec, na.rm = TRUE),
        median_method_runtime_sec = median(method_runtime_sec, na.rm = TRUE),
        median_total_runtime_sec = median(total_runtime_sec, na.rm = TRUE)
      )
    }, by = .(design_label, setup, N, direction, beta_name, beta_true,
              metric_role, method, method_family, tau_f)]
    setorder(focus_summary, beta_name, method, tau_f)

    focus_failures <- focus_res[!is.na(failure_reason) & nzchar(failure_reason),
                                .N, by = .(method, direction, failure_reason)][order(method, direction, -N)]

    fwrite(focus_res, file.path(out_dir, "li_ye_focusing_raw.csv"))
    fwrite(focus_summary, file.path(out_dir, "li_ye_focusing_rejection_summary.csv"))
    fwrite(focus_failures, file.path(out_dir, "li_ye_focusing_failure_summary.csv"))
  }

  # ----------------------------------------------------------
  # Common H-JADE versus focusing directional-test table.
  # This is the source for the manuscript Type-I-error/power comparison.
  # ----------------------------------------------------------
  hj_tests <- hj_res[, .(
    rep,
    method = "H-JADE",
    method_family = "H-JADE",
    tau_f = NA_real_,
    direction, beta_name, beta_true,
    pval,
    reject_005 = ifelse(is.finite(pval), pval < 0.05, NA),
    fit_success = inference_success,
    failure_reason,
    total_runtime_sec = point_runtime_sec + bootstrap_runtime_sec
  )]

  if (nrow(focus_res) > 0L) {
    focus_tests <- focus_res[, .(
      rep, method, method_family, tau_f,
      direction, beta_name, beta_true,
      pval, reject_005, fit_success, failure_reason, total_runtime_sec
    )]
    directional_tests <- rbind(hj_tests, focus_tests, fill = TRUE)
  } else {
    directional_tests <- hj_tests
  }

  directional_tests[, `:=`(
    design_label = cfg$design_label,
    setup = cfg$setup,
    N = cfg$N,
    metric_role = ifelse(beta_true == 0, "type_I_error", "power")
  )]

  directional_test_summary <- directional_tests[, {
    ok <- !is.na(reject_005)
    n_valid <- sum(ok)
    n_reject <- sum(reject_005[ok])
    rate <- if (n_valid > 0L) n_reject / n_valid else NA_real_
    ci <- wilson_interval(n_reject, n_valid)
    list(
      Q_requested = cfg$Q,
      Q_valid = n_valid,
      Q_failed = cfg$Q - n_valid,
      rejection_count = n_reject,
      rejection_rate = rate,
      mc_se = if (n_valid > 0L) sqrt(rate * (1 - rate) / n_valid) else NA_real_,
      wilson_lower = ci[1],
      wilson_upper = ci[2],
      median_total_runtime_sec = median(total_runtime_sec, na.rm = TRUE)
    )
  }, by = .(design_label, setup, N, direction, beta_name, beta_true,
            metric_role, method, method_family, tau_f)]

  fwrite(directional_tests, file.path(out_dir, "directional_test_results_long.csv"))
  fwrite(directional_test_summary, file.path(out_dir, "directional_test_rejection_summary.csv"))

  if (store_all_boot_draws) {
    boot_draws <- rbindlist(lapply(valid, `[[`, "bootstrap_estimates"), fill = TRUE)
    fwrite(boot_draws, file.path(out_dir, "hjade_bootstrap_draws_all_reps.csv"))
  }

  focused_md5 <- if (file.exists(file.path(.project_dir, "focusing.R"))) {
    code_checksum("focusing.R")
  } else {
    NA_character_
  }

  settings <- data.table(
    design_label = cfg$design_label,
    setup = cfg$setup,
    N = cfg$N,
    Q = cfg$Q,
    B_boot = cfg$B_boot,
    n1 = cfg$n1,
    n2 = cfg$n2,
    ld_scenario = cfg$ld_scenario,
    rho_ld = cfg$rho_ld,
    block_size = cfg$block_size,
    ld_seed = cfg$ld_seed,
    nested_across_N = TRUE,
    beta12 = cfg$beta12,
    beta21 = cfg$beta21,
    p_threshold = cfg$p_threshold,
    clump_r2 = cfg$clump_r2,
    pi_large = cfg$pi_large,
    sd_small_1 = cfg$sd_small_1,
    sd_large_1 = cfg$sd_large_1,
    sd_small_2 = cfg$sd_small_2,
    sd_large_2 = cfg$sd_large_2,
    direct_effect_rescaled_with_N = FALSE,
    target_h2_used = FALSE,
    summary_scale = "standardized genotype",
    se_formula = "1/sqrt(n_eff*info_score)",
    raps_over_dispersion = cfg$raps_over_dispersion,
    raps_loss_function = cfg$raps_loss_function,
    raps_shrinkage = cfg$raps_shrinkage,
    run_liye_focusing = cfg$run_liye_focusing,
    focus_rough_screen_p = cfg$focus_rough_screen_p,
    focus_clump_p1 = cfg$focus_clump_p1,
    focus_clump_r2 = cfg$focus_clump_r2,
    focus_confidence_level = cfg$focus_confidence_level,
    focus_median_Nbs = cfg$focus_median_Nbs,
    focused_main_md5 = focused_md5,
    boot_block_length_multiplier = cfg$boot_block_length_multiplier,
    boot_block_length = cfg$boot_block_length,
    min_boot_success_rate = cfg$min_boot_success_rate,
    elapsed_min = elapsed_min,
    checkpoint_schema_version = cfg$checkpoint_schema_version,
    n_valid_pipeline_reps = length(valid),
    n_pipeline_failed_reps = nrow(pipeline_errors)
  )
  fwrite(settings, file.path(out_dir, "mc_settings.csv"))

  pkg_names <- c("data.table", "TwoSampleMR", "mr.raps", "Matrix", "foreach", "doParallel")
  pkg_versions <- data.table(
    package = pkg_names,
    version = vapply(pkg_names, function(p) as.character(utils::packageVersion(p)), character(1))
  )
  fwrite(pkg_versions, file.path(out_dir, "package_versions.csv"))
  capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

  writeLines(c(
    "Li--Ye focusing implementation provenance",
    paste0("focusing.R path: ", file.path(CODE_DIR, "focusing.R")),
    paste0("focusing.R MD5: ", focused_md5),
    "Li--Ye reference functions are loaded from the bundled focusing module.",
    "Primary methods: Fo-IVW(tau_f=1.2), Fo-IVW(tau_f=1.5), Fo-Median(tau_f=1.5).",
    paste0("tau_s = qnorm(1 - 1/p), where p is the direction-specific post-clumping candidate-panel size."),
    paste0("Practical preprocessing analogue: exposure p<", cfg$focus_rough_screen_p,
           "; clump-index p<=", cfg$focus_clump_p1,
           "; exact simulated-LD clumping r^2<=", cfg$focus_clump_r2, "."),
    "No physical-kb window is imposed because the synthetic DGP has block-diagonal LD but no genomic coordinates.",
    "The released <=2 focused-set direct-rejection rule and x1.2 finite-sample adjustments are preserved.",
    "Direction mapping: Trait1 -> Trait2 estimates/tests beta21; Trait2 -> Trait1 estimates/tests beta12."
  ), file.path(out_dir, "li_ye_implementation_provenance.txt"))

  list(
    estimates = est_all,
    mc_summary = mc_summary,
    ci_summary = ci_summary,
    se_sd_compare = se_sd_compare,
    focusing_summary = focus_summary,
    directional_test_summary = directional_test_summary,
    diagnostics = diag_res
  )
}

run_main_simulation <- function(setup_id, N,
                                design_label = "primary",
                                beta12_override = NULL,
                                beta21_override = NULL,
                                store_all_boot_draws = FALSE,
                                run_parallel = RUN_PARALLEL) {
  check_required_packages()

  if (!(setup_id %in% MAIN_SETUP_TABLE$setup)) stop("setup_id must be 1,...,6")
  if (!(N %in% N_VALUES)) stop("N must be one of: ", paste(N_VALUES, collapse = ", "))

  row <- MAIN_SETUP_TABLE[MAIN_SETUP_TABLE$setup == setup_id, , drop = FALSE]
  beta12_now <- if (is.null(beta12_override)) row$beta12 else as.numeric(beta12_override)
  beta21_now <- if (is.null(beta21_override)) row$beta21 else as.numeric(beta21_override)

  cfg <- list(
    design_label = as.character(design_label),
    setup = as.integer(setup_id),
    N = as.integer(N),
    Q = as.integer(Q_MC),
    B_boot = as.integer(B_BOOT),
    n1 = as.integer(GWAS_N1),
    n2 = as.integer(GWAS_N2),
    block_size = as.integer(LD_BLOCK_SIZE),
    ld_seed = as.integer(LD_SEED),
    use_banded_ld = USE_BANDED_LD,
    m_lag = as.integer(LD_BAND_LAG),
    ld_scenario = row$ld_scenario,
    rho_ld = row$rho_ld,
    beta12 = beta12_now,
    beta21 = beta21_now,
    p_threshold = P_THRESHOLD,
    clump_r2 = CLUMP_R2,
    pi_large = row$pi_large,
    sd_small_1 = row$sd_small_1,
    sd_large_1 = row$sd_large_1,
    sd_small_2 = row$sd_small_2,
    sd_large_2 = row$sd_large_2,
    max_iter_hjade = as.integer(HJADE_MAX_ITER),
    whitening_rel_tol = HJADE_WHITENING_REL_TOL,
    diag_rel_tol = HJADE_DIAG_REL_TOL,
    stability_tol = HJADE_STABILITY_TOL,
    boot_block_length_multiplier = BOOT_BLOCK_LENGTH_MULTIPLIER,
    boot_block_length = max(1L, round(BOOT_BLOCK_LENGTH_MULTIPLIER * N^(1/3))),
    min_boot_success_rate = MIN_BOOT_SUCCESS_RATE,
    raps_over_dispersion = RAPS_OVER_DISPERSION,
    raps_loss_function = RAPS_LOSS_FUNCTION,
    raps_shrinkage = RAPS_SHRINKAGE,
    run_liye_focusing = RUN_LIYE_FOCUSING,
    focus_rough_screen_p = FOCUS_ROUGH_SCREEN_P,
    focus_clump_p1 = FOCUS_CLUMP_P1,
    focus_clump_r2 = FOCUS_CLUMP_R2,
    focus_confidence_level = FOCUS_CONFIDENCE_LEVEL,
    focus_median_Nbs = as.integer(FOCUS_MEDIAN_NBS),
    focus_method_specs = FOCUS_METHOD_SPECS,
    checkpoint_schema_version = CHECKPOINT_SCHEMA_VERSION
  )

  stopifnot(abs(cfg$beta12 * cfg$beta21) < 1)

  out_name <- if (identical(cfg$design_label, "primary")) {
    sprintf("setup%d_N%d", setup_id, N)
  } else {
    sprintf("setup%d_%s_N%d", setup_id, cfg$design_label, N)
  }
  out_dir <- file.path(OUTPUT_ROOT, out_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  FIXED_LD <- initialize_fixed_ld_environment(
    N = N,
    block_size = cfg$block_size,
    ld_scenario = cfg$ld_scenario,
    rho_ld = cfg$rho_ld,
    use_banded_ld = cfg$use_banded_ld,
    m_lag = cfg$m_lag,
    ld_seed = cfg$ld_seed,
    max_N_reference = max(N_VALUES)
  )

  fwrite(data.table(
    block = seq_len(FIXED_LD$n_blocks),
    rho_block = FIXED_LD$rho_blocks,
    block_size_actual = vapply(FIXED_LD$R_blocks, nrow, integer(1))
  ), file.path(out_dir, "fixed_ld_block_summary.csv"))

  fwrite(data.table(
    design_label = cfg$design_label,
    setup = setup_id,
    N = N,
    ld_scenario = cfg$ld_scenario,
    rho_ld = cfg$rho_ld,
    block_size = cfg$block_size,
    ld_seed = cfg$ld_seed,
    nested_across_N = TRUE,
    mean_ld_score = mean(FIXED_LD$ld_score),
    cv_ld_score = sd(FIXED_LD$ld_score) / mean(FIXED_LD$ld_score),
    max_min_ld_score = max(FIXED_LD$ld_score) / min(FIXED_LD$ld_score)
  ), file.path(out_dir, "fixed_ld_diagnostics.csv"))

  mr_parameters <- TwoSampleMR::default_parameters()
  mr_parameters$over.dispersion <- cfg$raps_over_dispersion
  mr_parameters$loss.function <- cfg$raps_loss_function
  mr_parameters$shrinkage <- cfg$raps_shrinkage

  log_file <- file.path(out_dir, "progress.log")
  cat(sprintf("%s: Setup %d, N=%d started at %s\n",
              cfg$design_label, setup_id, N, Sys.time()),
      file = log_file, append = FALSE)

  start_time <- Sys.time()

  # Per-replication checkpoints make the expensive Q x B runs safely resumable.
  # A checkpoint contains the complete result object for one Monte Carlo draw.
  checkpoint_dir <- file.path(out_dir, "checkpoints")
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

  run_one_checkpointed <- function(q) {
    cp <- file.path(checkpoint_dir, sprintf("rep_%04d.rds", q))

    if (file.exists(cp)) {
      old <- tryCatch(readRDS(cp), error = function(e) NULL)
      is_current <- !is.null(old) &&
        !is.null(old$checkpoint_schema_version) &&
        identical(as.character(old$checkpoint_schema_version),
                  as.character(cfg$checkpoint_schema_version))
      if (is_current) return(old)
      # Discard checkpoints that do not match the current schema.
      unlink(cp)
    }

    ans <- tryCatch(
      simulate_one_rep(q, cfg, FIXED_LD, mr_parameters, store_all_boot_draws),
      error = function(e) list(
        mr_res = NULL, hjade_res = NULL, focusing_res = NULL,
        diag_res = NULL, bootstrap_failures = NULL,
        pipeline_error = data.table(
          rep = q,
          error_stage = "replication_pipeline",
          error_class = class(e)[1],
          error_message = conditionMessage(e)
        )
      )
    )
    ans$checkpoint_schema_version <- cfg$checkpoint_schema_version

    tmp_cp <- paste0(cp, ".tmp_", Sys.getpid())
    saveRDS(ans, tmp_cp, compress = TRUE)
    if (!file.rename(tmp_cp, cp)) {
      unlink(tmp_cp)
      stop("Could not atomically write checkpoint: ", cp)
    }
    ans
  }

  # Sequential preflight: run one complete paper-specification replication before
  # creating the PSOCK cluster. The resulting checkpoint is reused, so this is
  # not an extra Monte Carlo draw. It prevents 200 workers from repeating a
  # deterministic coding error.
  if (VERBOSE) cat("Running sequential preflight replication 1 ...\n")
  preflight <- run_one_checkpointed(1L)
  if (!is.null(preflight$pipeline_error)) {
    pe <- preflight$pipeline_error
    stop(
      "Main-simulation preflight failed [", pe$error_stage[1], "]: ",
      pe$error_message[1],
      "\nThe checkpoint has recorded the error; fix it before launching PSOCK workers."
    )
  }
  if (VERBOSE) cat("Preflight replication 1 passed; launching/resuming full batch.\n")

  if (run_parallel) {
    logical_cores <- parallel::detectCores(logical = TRUE)
    physical_cores <- parallel::detectCores(logical = FALSE)
    physical_cap <- if (is.finite(physical_cores)) max(1L, physical_cores - 2L) else as.integer(MAX_CORES)
    logical_cap <- if (is.finite(logical_cores)) max(1L, logical_cores - 1L) else as.integer(MAX_CORES)
    cores_to_use <- max(1L, min(as.integer(MAX_CORES), physical_cap, logical_cap, cfg$Q))

    cl <- parallel::makeCluster(cores_to_use)
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    doParallel::registerDoParallel(cl)

    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(data.table)
        library(TwoSampleMR)
        library(Matrix)
        library(foreach)
      })
      Sys.setenv(
        OMP_NUM_THREADS = "1",
        OPENBLAS_NUM_THREADS = "1",
        MKL_NUM_THREADS = "1",
        VECLIB_MAXIMUM_THREADS = "1",
        NUMEXPR_NUM_THREADS = "1"
      )
      NULL
    })

    # Everything needed by workers is exported explicitly. The authors'
    # focusing functions are already sourced on the master and exported here.
    export_names <- c(
      "cfg", "FIXED_LD", "mr_parameters", "store_all_boot_draws", "checkpoint_dir",
      "quiet_value", "pval_from_z", "rmixture_norm_nested", "runif_nested", "rnorm_nested",
      "r2_synth", "ld_clump_greedy", "calc_F", "make_tsmr_harmonised",
      "MR_METHOD_TABLE", "safe_mr_methods", "run_HJADE",
      "make_ld_moving_block_boot_indices", "bootstrap_HJADE",
      "source_moment_diagnostics", "simulate_one_rep", "run_one_checkpointed",
      "max_pairwise_r2_kept", "make_liye_directional_panel", "liye_pval_display",
      "run_one_liye_focusing", "run_liye_focusing_both_directions",
      "Focused.ivw.test", "Focused.med.test", "Boot.med",
      "cjade_hetero", "normalize_A"
    )
    parallel::clusterExport(cl, export_names, envir = environment())

    if (VERBOSE) cat(sprintf("%s: Setup %d N=%d: %d reps on %d PSOCK workers.\n",
                             cfg$design_label, setup_id, N, cfg$Q, cores_to_use))

    results <- foreach(
      q = seq_len(cfg$Q),
      .packages = c("data.table", "TwoSampleMR", "Matrix"),
      .errorhandling = "stop"
    ) %dopar% {
      run_one_checkpointed(q)
    }

    parallel::stopCluster(cl)
    on.exit(NULL, add = FALSE)
  } else {
    if (VERBOSE) cat(sprintf("%s: Setup %d N=%d: %d reps sequentially.\n",
                             cfg$design_label, setup_id, N, cfg$Q))
    results <- vector("list", cfg$Q)
    for (q in seq_len(cfg$Q)) {
      results[[q]] <- run_one_checkpointed(q)
      if (VERBOSE && (q %% PRINT_EVERY == 0L || q == cfg$Q)) {
        cat(sprintf("Finished rep %d / %d\n", q, cfg$Q))
      }
    }
  }

  elapsed_min <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
  ans <- summarise_outputs(results, cfg, out_dir, elapsed_min, store_all_boot_draws)

  cat(sprintf("Finished at %s; elapsed %.2f min\n", Sys.time(), elapsed_min),
      file = log_file, append = TRUE)

  if (VERBOSE) {
    cat("\nMonte Carlo point-estimation summary\n")
    print(ans$mc_summary)
    cat("\nCI / rejection summary\n")
    print(ans$ci_summary)
    if (nrow(ans$directional_test_summary) > 0L) {
      cat("\nH-JADE / Li--Ye directional-test summary\n")
      print(ans$directional_test_summary)
    }
    cat("\nOutputs saved in: ", out_dir, "\n", sep = "")
  }

  invisible(ans)
}
  }, envir = envir)
}

main_single <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Entry point. Wrapper scripts define SETUP_ID and N_SNP, and may optionally
# define DESIGN_LABEL / BETA12_OVERRIDE / BETA21_OVERRIDE.
# ============================================================

if (!exists("SETUP_ID") || !exists("N_SNP")) {
  stop("Set SETUP_ID and N_SNP before calling main_single().")
}

main_config()
main_functions()
focusing_simulation()

if (!exists("DESIGN_LABEL")) DESIGN_LABEL <- "primary"
if (!exists("BETA12_OVERRIDE")) BETA12_OVERRIDE <- NULL
if (!exists("BETA21_OVERRIDE")) BETA21_OVERRIDE <- NULL

run_main_simulation(
  setup_id = SETUP_ID,
  N = N_SNP,
  design_label = DESIGN_LABEL,
  beta12_override = BETA12_OVERRIDE,
  beta21_override = BETA21_OVERRIDE,
  store_all_boot_draws = FALSE,
  run_parallel = RUN_PARALLEL
)
  }, envir = envir)
}

main_summarize <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Combine the 12 primary Setup 1--6 simulations into paper-ready tables.
# Run only after all 12 primary setup/N jobs are complete.
# ============================================================

main_config()
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined_main_results")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

primary_dirs <- unlist(lapply(1:6, function(s) {
  file.path(OUTPUT_ROOT, sprintf("setup%d_N%d", s, N_VALUES))
}))

required <- c(
  "mc_all_methods_estimates_long.csv",
  "mc_all_methods_summary_bias_sd_rmse.csv",
  "mc_all_methods_ci_summary.csv",
  "mc_se_vs_empirical_sd.csv",
  "method_runtime_summary.csv",
  "method_failure_summary.csv",
  "mc_diagnostics.csv",
  "mc_settings.csv"
)

missing <- unlist(lapply(primary_dirs, function(d) {
  p <- file.path(d, required)
  p[!file.exists(p)]
}))
if (length(missing)) {
  stop("Not all 12 primary simulations are complete. Missing:\n", paste(missing, collapse = "\n"))
}

read_bind <- function(fname) {
  rbindlist(lapply(primary_dirs, function(d) fread(file.path(d, fname))), fill = TRUE)
}

est <- read_bind("mc_all_methods_estimates_long.csv")
point <- read_bind("mc_all_methods_summary_bias_sd_rmse.csv")
ci <- read_bind("mc_all_methods_ci_summary.csv")
se_sd <- read_bind("mc_se_vs_empirical_sd.csv")
runtime <- read_bind("method_runtime_summary.csv")
diag <- read_bind("mc_diagnostics.csv")
settings <- read_bind("mc_settings.csv")

# Failure files can legitimately be empty but are always written by the final code.
fail <- read_bind("method_failure_summary.csv")

setorder(est, setup, N, beta_name, method, rep)
setorder(point, setup, N, beta_name, method)
setorder(ci, setup, N, beta_name, method)

fwrite(est, file.path(combined_dir, "MAIN_ESTIMATES_LONG.csv"))
fwrite(point, file.path(combined_dir, "MAIN_POINT_ESTIMATION_TABLE.csv"))
fwrite(ci, file.path(combined_dir, "MAIN_CI_TABLE.csv"))
fwrite(se_sd, file.path(combined_dir, "MAIN_SE_VS_SD_TABLE.csv"))
fwrite(fail, file.path(combined_dir, "MAIN_FAILURE_DETAILS.csv"))
fwrite(diag, file.path(combined_dir, "MAIN_MC_DIAGNOSTICS.csv"))
fwrite(settings, file.path(combined_dir, "MAIN_SETTINGS_SNAPSHOT.csv"))

# Merge point-estimation and interval-inference summaries.
merge_keys <- c("design_label", "setup", "N", "method", "direction", "beta_name", "beta_true")
paper <- merge(point, ci, by = merge_keys, all = TRUE)
setorder(paper, setup, N, beta_name, method)
fwrite(paper, file.path(combined_dir, "MAIN_PAPER_TABLE_ALL_METHODS.csv"))
fwrite(paper[method == "H-JADE"], file.path(combined_dir, "MAIN_HJADE_PAPER_TABLE.csv"))

# Compact global summaries used for prose such as median/max absolute bias and
# coverage ranges. These are descriptive across the 12 setup-direction cells.

safe_min <- function(x) if (any(is.finite(x))) min(x, na.rm = TRUE) else NA_real_
safe_max <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
safe_mean <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
safe_median <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA_real_
global <- paper[, .(
  n_design_directions = .N,
  median_abs_bias = safe_median(abs(mean_bias)),
  max_abs_bias = safe_max(abs(mean_bias)),
  mean_empirical_SD = safe_mean(sd_estimate),
  mean_CI_length = safe_mean(avg_ci_length),
  median_rmse = safe_median(rmse),
  max_rmse = safe_max(rmse),
  min_coverage = safe_min(coverage_probability),
  median_coverage = safe_median(coverage_probability),
  max_coverage = safe_max(coverage_probability),
  min_ci_success = safe_min(n_ci_success),
  max_fit_failure_rate = safe_max(fit_failure_rate),
  max_ci_failure_rate = safe_max(ci_failure_rate)
), by = .(N, method)]
setorder(global, N, method)
fwrite(global, file.path(combined_dir, "MAIN_METHOD_GLOBAL_SUMMARY.csv"))

# Runtime table needs setup/N identifiers, which the per-setting runtime files do
# not carry. Reconstruct them from the source directory while binding.
runtime_rows <- list()
kk <- 1L
for (s in 1:6) {
  for (nn in N_VALUES) {
    d <- file.path(OUTPUT_ROOT, sprintf("setup%d_N%d", s, nn))
    rr <- fread(file.path(d, "method_runtime_summary.csv"))
    rr[, `:=`(setup = s, N = nn)]
    runtime_rows[[kk]] <- rr
    kk <- kk + 1L
  }
}
runtime2 <- rbindlist(runtime_rows, fill = TRUE)
setorder(runtime2, setup, N, method, direction)
fwrite(runtime2, file.path(combined_dir, "MAIN_RUNTIME_TABLE.csv"))

# Data for the normal Q-Q diagnostics used in the supplement: H-JADE, Setups 3
# and 6, N=5000, centred by the Monte Carlo mean and scaled by the empirical SD.
qq <- est[
  method == "H-JADE" & setup %in% c(3L, 6L) & N == 5000L &
    fit_success & is.finite(estimate),
  {
    x <- estimate
    sx <- stats::sd(x)
    if (!is.finite(sx) || sx <= 0) {
      .(rep = rep, normal_quantile = NA_real_, standardized_estimate = NA_real_)
    } else {
      ord <- order(x)
      z <- (x[ord] - mean(x)) / sx
      .(rep = rep[ord], normal_quantile = stats::qnorm(stats::ppoints(length(x))),
        standardized_estimate = z)
    }
  },
  by = .(setup, beta_name, direction, beta_true)
]
setorder(qq, setup, beta_name, normal_quantile)
fwrite(qq, file.path(combined_dir, "MAIN_QQ_PLOT_DATA.csv"))

writeLines(c(
  "FINAL PRIMARY-SIMULATION COMBINED OUTPUTS",
  "========================================",
  "",
  "Use first when revising the paper:",
  "  MAIN_PAPER_TABLE_ALL_METHODS.csv",
  "  MAIN_HJADE_PAPER_TABLE.csv",
  "  MAIN_METHOD_GLOBAL_SUMMARY.csv",
  "  MAIN_SE_VS_SD_TABLE.csv",
  "  MAIN_FAILURE_DETAILS.csv",
  "  MAIN_QQ_PLOT_DATA.csv",
  "",
  "Li--Ye focusing summaries are written separately under:",
  "  _combined_main_focusing/",
  "",
  "Values are computed from the fixed-alpha-scale data-generating process."
), file.path(combined_dir, "READ_ME_FIRST_MAIN_RESULTS.txt"))

cat("Combined primary simulation tables written to:\n", combined_dir, "\n", sep = "")
  }, envir = envir)
}

main_focusing_summary <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Aggregate the 12 primary simulation runs plus the two mirrored-null runs.
# Run this only after those per-setting simulations have completed.
# ============================================================

main_config()
suppressPackageStartupMessages(library(data.table))

# Set TRUE only for diagnostic aggregation while some runs are still pending.
# Paper tables/figures should be generated with the default FALSE.
ALLOW_PARTIAL_AGGREGATION <- FALSE

combined_dir <- file.path(OUTPUT_ROOT, "_combined_main_focusing")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

expected_dirs <- c(
  as.vector(outer(1:6, N_VALUES, function(s, n) sprintf("setup%d_N%d", s, n))),
  sprintf("setup1_mirrored_null_N%d", N_VALUES)
)

read_if_exists <- function(path) {
  if (!file.exists(path)) return(NULL)
  fread(path)
}

all_test_summaries <- list()
all_focus_summaries <- list()
missing_dirs <- character(0)
kk_test <- 1L
kk_focus <- 1L

for (dd in expected_dirs) {
  dpath <- file.path(OUTPUT_ROOT, dd)
  if (!dir.exists(dpath)) {
    missing_dirs <- c(missing_dirs, dd)
    next
  }

  tt <- read_if_exists(file.path(dpath, "directional_test_rejection_summary.csv"))
  if (!is.null(tt)) {
    tt[, source_dir := dd]
    all_test_summaries[[kk_test]] <- tt
    kk_test <- kk_test + 1L
  }

  ff <- read_if_exists(file.path(dpath, "li_ye_focusing_rejection_summary.csv"))
  if (!is.null(ff)) {
    ff[, source_dir := dd]
    all_focus_summaries[[kk_focus]] <- ff
    kk_focus <- kk_focus + 1L
  }
}

if (length(all_test_summaries) == 0L) {
  stop("No directional_test_rejection_summary.csv files were found under ", OUTPUT_ROOT)
}
if (length(missing_dirs) > 0L && !ALLOW_PARTIAL_AGGREGATION) {
  stop(
    "Aggregation is incomplete. Missing expected simulation directories: ",
    paste(missing_dirs, collapse = ", "),
    ". Run the missing simulations first, or set ALLOW_PARTIAL_AGGREGATION=TRUE for diagnostics only."
  )
}

tests <- rbindlist(all_test_summaries, fill = TRUE)
fwrite(tests, file.path(combined_dir, "ALL_directional_test_rejection_summaries.csv"))

if (length(all_focus_summaries) > 0L) {
  focus <- rbindlist(all_focus_summaries, fill = TRUE)
  fwrite(focus, file.path(combined_dir, "ALL_li_ye_focusing_summaries.csv"))
} else {
  focus <- data.table()
}

# ------------------------------------------------------------
# Manuscript-style compact summary:
# Setting-1 null, mirrored null, and median/range over the 11 non-null
# primary setting-direction combinations at each N.
# ------------------------------------------------------------
methods_expected <- c("H-JADE", "Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)")
rows <- list()
kk <- 1L

for (meth in methods_expected) {
  for (nn in N_VALUES) {
    null1 <- tests[
      design_label == "primary" & setup == 1L & N == nn &
        beta_true == 0 & method == meth,
      rejection_rate
    ]
    null2 <- tests[
      design_label == "mirrored_null" & setup == 1L & N == nn &
        beta_true == 0 & method == meth,
      rejection_rate
    ]
    alt <- tests[
      design_label == "primary" & N == nn & beta_true != 0 & method == meth,
      rejection_rate
    ]

    rows[[kk]] <- data.table(
      method = meth,
      N = nn,
      setting1_null = if (length(null1)) null1[1] else NA_real_,
      mirrored_null = if (length(null2)) null2[1] else NA_real_,
      n_nonnull_combinations = sum(is.finite(alt)),
      nonnull_median = if (any(is.finite(alt))) median(alt, na.rm = TRUE) else NA_real_,
      nonnull_min = if (any(is.finite(alt))) min(alt, na.rm = TRUE) else NA_real_,
      nonnull_max = if (any(is.finite(alt))) max(alt, na.rm = TRUE) else NA_real_
    )
    kk <- kk + 1L
  }
}

main_summary <- rbindlist(rows)
if (!ALLOW_PARTIAL_AGGREGATION) {
  bad_alt <- main_summary[n_nonnull_combinations != 11L]
  if (nrow(bad_alt) > 0L) {
    stop("Expected 11 non-null primary setting-direction combinations per method and N; aggregation check failed.")
  }
}
fwrite(main_summary, file.path(combined_dir, "focusing_main_table_summary.csv"))

# Complete primary setting-direction rejection table used for the supplement.
primary_table <- tests[design_label == "primary",
  .(setup, N, direction, beta_name, beta_true, metric_role, method,
    Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
    wilson_lower, wilson_upper, median_total_runtime_sec)
]
setorder(primary_table, setup, N, beta_name, method)
fwrite(primary_table, file.path(combined_dir, "focusing_primary_complete_table.csv"))

# Mirrored-null complete table.
mirror_table <- tests[design_label == "mirrored_null",
  .(setup, N, direction, beta_name, beta_true, metric_role, method,
    Q_requested, Q_valid, Q_failed, rejection_rate, mc_se,
    wilson_lower, wilson_upper, median_total_runtime_sec)
]
setorder(mirror_table, N, beta_name, method)
fwrite(mirror_table, file.path(combined_dir, "focusing_mirrored_null_complete_table.csv"))

# Plot-ready data: the 11 non-null primary combinations per N.
power_plot_data <- tests[
  design_label == "primary" & beta_true != 0,
  .(setup, N, direction, beta_name, beta_true, method,
    power = rejection_rate, mc_se, wilson_lower, wilson_upper)
]
power_plot_data[, direction_short := ifelse(beta_name == "beta21", "1->2", "2->1")]
power_plot_data[, design_direction := paste0("S", setup, " ", direction_short)]
setorder(power_plot_data, N, setup, beta_name, method)
fwrite(power_plot_data, file.path(combined_dir, "focusing_power_plot_data.csv"))

# Null calibration only, with Monte Carlo uncertainty explicit.
null_calibration <- tests[beta_true == 0,
  .(design_label, setup, N, direction, beta_name, method,
    Q_valid, rejection_rate, mc_se, wilson_lower, wilson_upper, Q_failed)
]
setorder(null_calibration, N, design_label, method)
fwrite(null_calibration, file.path(combined_dir, "focusing_null_calibration.csv"))

# Focusing panel and released small-set-rule diagnostics.
if (nrow(focus) > 0L) {
  focus_diag <- focus[, .(
    mean_candidate_p = mean(mean_candidate_p, na.rm = TRUE),
    min_candidate_p = min(min_candidate_p, na.rm = TRUE),
    max_candidate_p = max(max_candidate_p, na.rm = TRUE),
    mean_focused_n = mean(mean_focused_n, na.rm = TRUE),
    min_focused_n = min(min_focused_n, na.rm = TRUE),
    max_focused_n = max(max_focused_n, na.rm = TRUE),
    mean_small_rule_rate = mean(small_focused_rule_rate, na.rm = TRUE),
    max_small_rule_rate = max(small_focused_rule_rate, na.rm = TRUE),
    mean_empty_candidate_rate = mean(empty_candidate_panel_rate, na.rm = TRUE),
    median_total_runtime_sec = median(median_total_runtime_sec, na.rm = TRUE)
  ), by = .(design_label, N, method)]
  setorder(focus_diag, design_label, N, method)
  fwrite(focus_diag, file.path(combined_dir, "li_ye_panel_smallset_runtime_diagnostics.csv"))
}

# Like-for-like directional-test runtime summaries. For H-JADE this is point
# estimation plus its MBB inference because the comparison is based on a test;
# focusing runtime includes directional preprocessing and the released test.
runtime_summary <- tests[, .(
  median_across_design_directions_sec = median(median_total_runtime_sec, na.rm = TRUE),
  min_across_design_directions_sec = min(median_total_runtime_sec, na.rm = TRUE),
  max_across_design_directions_sec = max(median_total_runtime_sec, na.rm = TRUE)
), by = .(design_label, N, method)]
setorder(runtime_summary, design_label, N, method)
fwrite(runtime_summary, file.path(combined_dir, "directional_test_runtime_summary.csv"))

writeLines(c(
  "Combined main + Li--Ye focusing summary",
  paste0("Generated: ", Sys.time()),
  paste0("Output root: ", OUTPUT_ROOT),
  paste0("Missing expected directories at aggregation time: ",
         if (length(missing_dirs)) paste(missing_dirs, collapse = ", ") else "none"),
  "The compact main-table summary expects 11 non-null primary setting-direction combinations at each N.",
  "Do not treat power comparisons as calibrated until the null-calibration table has also been inspected."
), file.path(combined_dir, "aggregation_notes.txt"))

cat("Combined summaries written to:\n", combined_dir, "\n", sep = "")
if (length(missing_dirs)) {
  cat("Missing directories (aggregation was partial):\n  ",
      paste(missing_dirs, collapse = "\n  "), "\n", sep = "")
}
  }, envir = envir)
}

main_focusing_plot <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Reproduce the two supplementary Li--Ye/H-JADE power figures.
# Run after 04_make_main_focusing_summaries.R.
# ============================================================

main_config()
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined_main_focusing")
in_file <- file.path(combined_dir, "focusing_power_plot_data.csv")
if (!file.exists(in_file)) {
  stop("Missing ", in_file, ". Run 04_make_main_focusing_summaries.R first.")
}

dat <- fread(in_file)
methods <- c("H-JADE", "Fo-IVW(1.2)", "Fo-IVW(1.5)", "Fo-Median(1.5)")
method_cols <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")
method_pch <- c(16, 15, 17, 18)

# Order within each setup as 1->2 first, then 2->1; Setting 1 contributes
# only the non-null 1->2 direction.
order_key <- data.table(
  setup = c(1L, 2L,2L, 3L,3L, 4L,4L, 5L,5L, 6L,6L),
  beta_name = c("beta21", rep(c("beta21", "beta12"), 5L))
)
order_key[, x := .I]
order_key[, label := paste0("S", setup, " ", ifelse(beta_name == "beta21", "1\u21922", "2\u21921"))]

dat <- merge(dat, order_key, by = c("setup", "beta_name"), all.x = TRUE)
if (anyNA(dat$x)) stop("Unexpected setting/direction in focusing power data.")

for (nn in N_VALUES) {
  dd <- dat[N == nn]
  expected <- nrow(order_key) * length(methods)
  if (nrow(dd) != expected) {
    stop("Expected ", expected, " power rows for N=", nn, "; found ", nrow(dd), ".")
  }

  png_file <- file.path(combined_dir, sprintf("power_comparison_N%d.png", nn))
  pdf_file <- file.path(combined_dir, sprintf("power_comparison_N%d.pdf", nn))

  draw_plot <- function() {
    par(mar = c(8.0, 4.8, 2.6, 1.2), xpd = NA)
    plot(
      NA, NA,
      xlim = c(0.5, nrow(order_key) + 0.5), ylim = c(0, 1.05),
      xaxt = "n", xlab = "", ylab = "Empirical power",
      cex.lab = 1.25, cex.axis = 1.05
    )
    axis(1, at = order_key$x, labels = order_key$label, las = 2, cex.axis = 0.95)
    mtext("Simulation setting and causal direction", side = 1, line = 6.2, cex = 1.15)

    for (ii in seq_along(methods)) {
      z <- dd[method == methods[ii]][order(x)]
      if (nrow(z) != nrow(order_key)) stop("Missing method rows for ", methods[ii], ", N=", nn)
      lines(z$x, z$power, type = "o", lwd = 2, pch = method_pch[ii],
            col = method_cols[ii], cex = 1.05)
    }
    legend(
      "top", inset = c(0, -0.12), horiz = TRUE, bty = "n",
      legend = methods, col = method_cols, pch = method_pch,
      lwd = 2, pt.cex = 1.05, cex = 1.05
    )
  }

  png(png_file, width = 1800, height = 800, res = 150)
  draw_plot()
  dev.off()

  pdf(pdf_file, width = 12, height = 5.4, useDingbats = FALSE)
  draw_plot()
  dev.off()
}

cat("Power figures written to:\n", combined_dir, "\n", sep = "")
  }, envir = envir)
}

main_batch <- function(envir = .GlobalEnv) {
  evalq({
# Run all 12 primary setup/N combinations sequentially at the outer level.
# Each individual simulation can still parallelise over Monte Carlo replications.
main_config()
main_functions()
focusing_simulation()

for (setup_id in 1:6) {
  for (N in N_VALUES) {
    run_main_simulation(
      setup_id = setup_id,
      N = N,
      design_label = "primary",
      store_all_boot_draws = FALSE,
      run_parallel = RUN_PARALLEL
    )
    gc()
  }
}
  }, envir = envir)
}

main_mirrored <- function(envir = .GlobalEnv) {
  evalq({
# Run the two mirrored-null calibration designs used in the focusing comparison.
main_config()
main_functions()
focusing_simulation()

for (N in N_VALUES) {
  run_main_simulation(
    setup_id = 1L,
    N = N,
    design_label = "mirrored_null",
    beta12_override = 0.50,
    beta21_override = 0.00,
    store_all_boot_draws = FALSE,
    run_parallel = RUN_PARALLEL
  )
  gc()
}
  }, envir = envir)
}

main_suite <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Complete primary simulation batch.
# Expensive: 12 primary Setup/N runs + 2 mirrored-null focusing calibrations.
# Each individual run uses per-replication checkpoints and PSOCK parallelism.
# ============================================================

main_batch()
main_mirrored()

# Point-estimation and interval-inference summaries.
main_summarize()

# H-JADE vs Li--Ye directional-test summaries and power figures.
main_focusing_summary()
main_focusing_plot()
  }, envir = envir)
}

main_check <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# One-time environment and provenance check
# ============================================================
main_config()

needed_files <- c("helpers.R", "hjade.R", "focusing.R", "simulation_main.R")
missing_code <- needed_files[!file.exists(file.path(.project_dir, needed_files))]
if (length(missing_code)) stop("Missing source file(s): ", paste(missing_code, collapse = ", "))

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
test_file <- file.path(OUTPUT_ROOT, ".__main_write_test__")
writeLines("ok", test_file); unlink(test_file)

required <- c("data.table", "TwoSampleMR", "mr.raps", "Matrix", "foreach", "doParallel")
installed <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))

cat("Required packages:\n")
print(data.frame(package = required, installed = installed, row.names = NULL))

if (!installed["mr.raps"]) {
  cat("\nInstall mr.raps with:\n")
  cat("install.packages('mr.raps', repos=c('https://mrcieu.r-universe.dev','https://cloud.r-project.org'))\n")
}

current_md5 <- code_checksum("focusing.R")
cat("\nLi--Ye implementation: focusing.R\n")
cat("Source checksum: ", current_md5, "\n", sep = "")

if (all(installed)) {
  cat("\nTwoSampleMR methods containing RAPS:\n")
  raps_methods <- subset(TwoSampleMR::mr_method_list(), grepl("raps", obj, ignore.case = TRUE))
  print(raps_methods)
  if (!any(raps_methods$obj == "mr_raps")) {
    stop("This TwoSampleMR installation does not expose method id 'mr_raps'.")
  }
  cat("\nEnvironment and comparator-provenance checks passed.\n")
} else {
  stop("Install the missing package(s) above before running the simulations.")
}
  }, envir = envir)
}
