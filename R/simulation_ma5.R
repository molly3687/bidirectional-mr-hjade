# Load with source("simulation_ma5.R"); then call ma5_suite()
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

# MA(5) dependence-sensitivity experiments.

ma5_config <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Final MA(5) local-dependence sensitivity configuration
# Bi-directional MR manuscript
# ============================================================

CODE_DIR <- getwd()

# This is a separate simulation batch from the primary Setup 1--6 runs
# and the focused LHC-MR comparison.
OUTPUT_ROOT <- file.path(getwd(), "outputs", "simulations", "ma5")

# Paper design
Q_MC <- 200L
B_BOOT <- 200L
N_VALUES <- c(2000L, 5000L)

# Windows laptop: parallelise across independent Monte Carlo replications.
# Six PSOCK workers is a conservative default for an 8-physical-core machine.
RUN_PARALLEL <- TRUE
MAX_WORKERS <- 6L
VERBOSE <- TRUE
PRINT_EVERY <- 10L

# Checkpoint schema. Any older checkpoint is automatically discarded.
CHECKPOINT_SCHEMA_VERSION <- "ma5-v3-datatable-fix-20260908"

# Baseline = primary simulation Setup 6
GWAS_N1 <- 30000L
GWAS_N2 <- 30000L
BETA12 <- -0.40
BETA21 <- 0.50

PI_LARGE <- 0.05
SD_SMALL_1 <- 0.003
SD_LARGE_1 <- 0.030
SD_SMALL_2 <- 0.003
SD_LARGE_2 <- 0.025

# Hotspot LD, fixed 250-SNP blocks across N.
LD_SCENARIO <- "hotspot"
LD_BLOCK_SIZE <- 250L
LD_SEED <- 20260523L
USE_BANDED_LD <- FALSE
LD_BAND_LAG <- 50L

# Four sensitivity configurations used in the manuscript.
MA5_SETTINGS <- data.frame(
  theta1 = c(0.00, 0.20, 0.50, 0.80),
  theta2 = c(0.00, 0.50, 0.50, 0.50),
  stringsAsFactors = FALSE
)

# H-JADE numerical settings are shared with the primary simulations.
HJADE_MAX_ITER <- 500L
HJADE_WHITENING_REL_TOL <- 1e-10
HJADE_DIAG_REL_TOL <- 1e-10
HJADE_STABILITY_TOL <- 1e-8

# LD-block-stratified moving-block bootstrap.
# l_N = round(2 N^(1/3)); this exceeds the MA(5) dependence horizon and
# satisfies the rate conditions used in the manuscript.
BOOT_BLOCK_LENGTH_MULTIPLIER <- 2
MIN_BOOT_SUCCESS_RATE <- 0.90

# Save all 200 bootstrap draws for every MC replication only if needed.
# FALSE keeps the final batch much smaller; SE/CI/failure diagnostics are
# always saved.
STORE_BOOT_DRAWS <- FALSE

# Simulation design and replication conditions
# 1) No target-h2 or any N-dependent rescaling of alpha.
# 2) GWAS associations are on the standardized-genotype scale:
#       SE_jk = 1 / sqrt(n_eff_jk * information_j).
#    EAF/2p(1-p) does not enter the DGP.
# 3) N=2000 is a true prefix of N=5000 under the same LD law, primitive
#    innovations, heteroscedasticity draws and GWAS-noise streams.
# 4) For a fixed rep/N, all theta settings use the same innovations and
#    GWAS noise. Only the MA(5) filter changes. Thus the sensitivity
#    configurations are paired at the Monte Carlo level.
# 5) theta=(0,0) reproduces the revised Setup-6 H-JADE DGP exactly.
  }, envir = envir)
}

ma5_functions <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Shared functions for final MA(5) local-dependence sensitivity
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(parallel)
})

# Avoid nested BLAS/OpenMP oversubscription when PSOCK workers are used.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

# ------------------------------------------------------------
# RNG helpers shared with the primary simulations
# ------------------------------------------------------------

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

# ------------------------------------------------------------
# Fixed synthetic LD
# ------------------------------------------------------------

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
  if (ld_scenario == "homogeneous") return(rep(rho_ld, n_blocks))

  set.seed(ld_seed)
  if (ld_scenario == "random") {
    rho_ref <- runif(n_blocks_reference, min = 0.10, max = 0.95)
  } else if (ld_scenario == "hotspot") {
    rho_ref <- sample(
      c(0.20, 0.40, 0.60, 0.80),
      size = n_blocks_reference,
      replace = TRUE,
      prob = rep(0.25, 4L)
    )
  } else {
    stop("Unknown LD scenario: ", ld_scenario)
  }
  rho_ref[seq_len(n_blocks)]
}

build_R_blocks <- function(N, block_size, n_blocks, rho_blocks,
                           use_banded_ld = FALSE, m_lag = 50L) {
  out <- vector("list", n_blocks)
  for (b in seq_len(n_blocks)) {
    start <- (b - 1L) * block_size + 1L
    end <- min(b * block_size, N)
    Lb <- end - start + 1L
    R_full <- if (use_banded_ld) {
      get_banded_ar1_matrix(block_size, rho_blocks[b], m_lag)
    } else {
      get_ar1_matrix(block_size, rho_blocks[b])
    }
    out[[b]] <- R_full[seq_len(Lb), seq_len(Lb), drop = FALSE]
  }
  out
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

initialize_fixed_ld_environment <- function(N, cfg) {
  idx <- make_block_indices(N, cfg$block_size)
  n_blocks_reference <- ceiling(max(cfg$N_values) / cfg$block_size)

  rho_blocks <- generate_rho_blocks_nested(
    n_blocks = idx$n_blocks,
    ld_scenario = cfg$ld_scenario,
    rho_ld = cfg$rho_ld,
    ld_seed = cfg$ld_seed,
    n_blocks_reference = n_blocks_reference
  )

  R_blocks <- build_R_blocks(
    N = N,
    block_size = cfg$block_size,
    n_blocks = idx$n_blocks,
    rho_blocks = rho_blocks,
    use_banded_ld = cfg$use_banded_ld,
    m_lag = cfg$m_lag
  )

  list(
    block_id = idx$block_id,
    pos_in_block = idx$pos_in_block,
    n_blocks = idx$n_blocks,
    rho_blocks = rho_blocks,
    R_blocks = R_blocks,
    L_blocks = lapply(R_blocks, function(R) t(chol(R))),
    ld_score = compute_ld_score(N, cfg$block_size, idx$n_blocks, R_blocks)
  )
}

# ------------------------------------------------------------
# MA(5) primitive direct-effect process
# ------------------------------------------------------------

ma5_coefficients <- function(theta) {
  if (!is.finite(theta) || theta < 0 || theta >= 1) {
    stop("MA(5) theta must satisfy 0 <= theta < 1.")
  }
  cc <- theta^(0:5)
  cc / sqrt(sum(cc^2))
}

ma5_lag_correlations <- function(theta) {
  cc <- ma5_coefficients(theta)
  out <- numeric(5L)
  for (h in 1:5) {
    out[h] <- sum(cc[seq_len(6L - h)] * cc[(1L + h):6L])
  }
  names(out) <- paste0("lag", 1:5)
  out
}

# Generate one column from a blockwise MA(5) filter.
#
# Crucial pairing property:
#   eps_main is exactly the primitive direct-effect draw used by revised
#   Setup 6. At theta=0, alpha == eps_main exactly. Five independent
#   pre-block innovations are supplied only to avoid boundary variance loss.
#   They are generated from deterministic block-specific streams, so N=2000
#   is a literal prefix of N=5000.
generate_one_ma5_column <- function(N, block_size, n_blocks, theta,
                                    pi_large, sd_small, sd_large,
                                    main_seed_base, pre_seed_base) {
  cc <- ma5_coefficients(theta)

  eps_main <- rmixture_norm_nested(
    N, pi_large, sd_small, sd_large,
    seed_base = main_seed_base
  )

  alpha <- numeric(N)

  for (b in seq_len(n_blocks)) {
    start <- (b - 1L) * block_size + 1L
    end <- min(b * block_size, N)
    Lb <- end - start + 1L

    pre <- rmixture_norm_nested(
      5L, pi_large, sd_small, sd_large,
      seed_base = pre_seed_base + 100L * b
    )

    ext <- c(pre, eps_main[start:end])
    a <- numeric(Lb)

    for (h in 0:5) {
      idx <- (6L - h):(Lb + 5L - h)
      a <- a + cc[h + 1L] * ext[idx]
    }
    alpha[start:end] <- a
  }

  alpha
}

generate_alpha_blockwise_ma5_nested <- function(N, cfg, FIXED_LD,
                                                theta1, theta2, rep_seed) {
  a1 <- generate_one_ma5_column(
    N = N,
    block_size = cfg$block_size,
    n_blocks = FIXED_LD$n_blocks,
    theta = theta1,
    pi_large = cfg$pi_large,
    sd_small = cfg$sd_small_1,
    sd_large = cfg$sd_large_1,
    main_seed_base = rep_seed + 100L,
    pre_seed_base = rep_seed + 1010000L
  )

  a2 <- generate_one_ma5_column(
    N = N,
    block_size = cfg$block_size,
    n_blocks = FIXED_LD$n_blocks,
    theta = theta2,
    pi_large = cfg$pi_large,
    sd_small = cfg$sd_small_2,
    sd_large = cfg$sd_large_2,
    main_seed_base = rep_seed + 200L,
    pre_seed_base = rep_seed + 2020000L
  )

  cbind(alpha1 = a1, alpha2 = a2)
}

within_block_lag_cor <- function(x, pos_in_block, lag) {
  keep <- which(pos_in_block > lag)
  if (length(keep) < 3L) return(NA_real_)
  suppressWarnings(cor(x[keep], x[keep - lag], use = "complete.obs"))
}

sample_excess_kurtosis <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 5L) return(NA_real_)
  xc <- x - mean(x)
  v <- mean(xc^2)
  if (!is.finite(v) || v <= 0) return(NA_real_)
  mean(xc^4) / v^2 - 3
}

# Var(s_jk)/Var(alpha_jk) after the ORIGINAL LD-score normalisation.
# This is exactly 1 for theta=0.
compute_effective_source_variance_factor <- function(N, cfg, FIXED_LD, theta) {
  rho_ma <- ma5_lag_correlations(theta)
  ans <- numeric(N)

  for (b in seq_len(FIXED_LD$n_blocks)) {
    start <- (b - 1L) * cfg$block_size + 1L
    end <- min(b * cfg$block_size, N)
    R <- FIXED_LD$R_blocks[[b]]
    Lb <- nrow(R)

    denom <- rowSums(R^2)
    numer <- denom

    for (h in 1:5) {
      if (Lb > h && abs(rho_ma[h]) > 0) {
        cross_h <- rowSums(
          R[, seq_len(Lb - h), drop = FALSE] *
            R[, (1L + h):Lb, drop = FALSE]
        )
        numer <- numer + 2 * rho_ma[h] * cross_h
      }
    }
    ans[start:end] <- numer / denom
  }

  ans
}

make_dependence_diagnostics <- function(N, cfg, FIXED_LD, theta1, theta2) {
  f1 <- compute_effective_source_variance_factor(N, cfg, FIXED_LD, theta1)
  f2 <- compute_effective_source_variance_factor(N, cfg, FIXED_LD, theta2)
  ratio <- f1 / f2
  r1 <- ma5_lag_correlations(theta1)
  r2 <- ma5_lag_correlations(theta2)

  by_snp <- data.table(
    snp_index = seq_len(N),
    block_id = FIXED_LD$block_id,
    pos_in_block = FIXED_LD$pos_in_block,
    ld_score = FIXED_LD$ld_score,
    source1_variance_factor = f1,
    source2_variance_factor = f2,
    relative_source_variance_ratio = ratio
  )

  safe_cv <- function(x) {
    if (!is.finite(mean(x)) || mean(x) == 0) return(NA_real_)
    sd(x) / mean(x)
  }

  summary <- data.table(
    theta1 = theta1,
    theta2 = theta2,
    N = N,

    rho1_lag1 = r1[1],
    rho1_lag2 = r1[2],
    rho1_lag3 = r1[3],
    rho1_lag4 = r1[4],
    rho1_lag5 = r1[5],
    rho2_lag1 = r2[1],
    rho2_lag2 = r2[2],
    rho2_lag3 = r2[3],
    rho2_lag4 = r2[4],
    rho2_lag5 = r2[5],

    source1_factor_mean = mean(f1),
    source1_factor_cv = safe_cv(f1),
    source1_factor_min = min(f1),
    source1_factor_max = max(f1),

    source2_factor_mean = mean(f2),
    source2_factor_cv = safe_cv(f2),
    source2_factor_min = min(f2),
    source2_factor_max = max(f2),

    ratio_factor_mean = mean(ratio),
    ratio_factor_cv = safe_cv(ratio),
    ratio_factor_min = min(ratio),
    ratio_factor_max = max(ratio)
  )

  list(by_snp = by_snp, summary = summary)
}

# ------------------------------------------------------------
# H-JADE and MBB implementation used in the primary batch
# ------------------------------------------------------------

run_HJADE <- function(dt_use, cfg) {
  N_use <- nrow(dt_use)
  if (N_use < 10L) stop("Too few SNPs for H-JADE.")

  X <- rbind(dt_use$beta_tilde_trait1, dt_use$beta_tilde_trait2)
  Sigma_arr <- array(0, dim = c(2L, 2L, N_use))
  Sigma_arr[1, 1, ] <- dt_use$se_tilde_trait1^2
  Sigma_arr[2, 2, ] <- dt_use$se_tilde_trait2^2

  fit <- cjade_hetero(
    X = X,
    Sigmas = Sigma_arr,
    m = 2L,
    max_iter = cfg$max_iter_hjade,
    whitening_rel_tol = cfg$whitening_rel_tol,
    fail_on_nonpositive_whitening = TRUE,
    return_diagnostics = TRUE
  )

  if (!isTRUE(fit$jd_converged)) {
    stop("H-JADE joint diagonalisation reached max_iter without convergence.")
  }

  rec <- normalize_A(
    fit$A,
    diag_rel_tol = cfg$diag_rel_tol,
    stability_tol = cfg$stability_tol,
    require_unique_stable = TRUE,
    return_diagnostics = TRUE
  )

  list(
    estimate = c(beta12 = rec$beta12, beta21 = rec$beta21),
    diagnostics = data.table(
      whitening_eig_min = min(fit$whitening_eigenvalues),
      whitening_eig_max = max(fit$whitening_eigenvalues),
      whitening_condition = max(fit$whitening_eigenvalues) /
        min(fit$whitening_eigenvalues),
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

  ans <- integer(0)

  for (bb in sort(unique(idx_dt$block_id))) {
    rows <- idx_dt[block_id == bb, row_id]
    nb <- length(rows)
    if (nb == 0L) next

    l_b <- min(as.integer(boot_block_length), nb)
    starts <- seq_len(nb - l_b + 1L)
    draw <- integer(0)

    while (length(draw) < nb) {
      ss <- sample(starts, 1L)
      draw <- c(draw, rows[ss:(ss + l_b - 1L)])
    }
    ans <- c(ans, draw[seq_len(nb)])
  }

  if (length(ans) != n_total) stop("Bootstrap sample size mismatch.")
  ans
}

bootstrap_HJADE <- function(dt_use, cfg, seed_base) {
  B <- cfg$B_boot
  boot_mat <- matrix(
    NA_real_, nrow = B, ncol = 2L,
    dimnames = list(NULL, c("beta12", "beta21"))
  )
  fail_reason <- rep(NA_character_, B)

  for (bb in seq_len(B)) {
    set.seed(seed_base + bb)
    tryCatch({
      idx <- make_ld_moving_block_boot_indices(dt_use, cfg$boot_block_length)
      fit <- run_HJADE(copy(dt_use[idx]), cfg)
      boot_mat[bb, ] <- fit$estimate[c("beta12", "beta21")]
    }, error = function(e) {
      fail_reason[bb] <<- conditionMessage(e)
    })
  }

  ok <- is.finite(boot_mat[, 1]) & is.finite(boot_mat[, 2])
  n_success <- sum(ok)
  success_rate <- n_success / B
  inference_success <- success_rate >= cfg$min_boot_success_rate &&
    n_success >= 5L

  V <- matrix(
    NA_real_, 2L, 2L,
    dimnames = list(c("beta12", "beta21"), c("beta12", "beta21"))
  )
  if (inference_success) V <- stats::cov(boot_mat[ok, , drop = FALSE])

  fail_dt <- data.table(reason = fail_reason[!is.na(fail_reason)])
  if (nrow(fail_dt)) {
    fail_dt <- fail_dt[, .(count = .N), by = reason][order(-count)]
  }

  list(
    covariance = V,
    se = sqrt(diag(V)),
    boot_estimates = boot_mat,
    n_success = n_success,
    n_failure = B - n_success,
    success_rate = success_rate,
    inference_success = inference_success,
    failure_summary = fail_dt
  )
}

# ------------------------------------------------------------
# One Monte Carlo replication
# ------------------------------------------------------------

simulate_one_ma5_rep <- function(rep_id, cfg, FIXED_LD,
                                 theta1, theta2,
                                 return_boot_estimates = FALSE) {
  N <- cfg$N
  rep_seed <- 100000000L + as.integer(rep_id) * 10000L

  alpha <- generate_alpha_blockwise_ma5_nested(
    N, cfg, FIXED_LD, theta1, theta2, rep_seed
  )

  # LD aggregation S_raw = R alpha.
  S_raw <- matrix(0, nrow = N, ncol = 2L)
  for (b in seq_len(FIXED_LD$n_blocks)) {
    start <- (b - 1L) * cfg$block_size + 1L
    end <- min(b * cfg$block_size, N)
    S_raw[start:end, ] <- FIXED_LD$R_blocks[[b]] %*%
      alpha[start:end, , drop = FALSE]
  }

  B_true <- matrix(
    c(0, cfg$beta12, cfg$beta21, 0),
    nrow = 2L, byrow = TRUE
  )
  A_true <- solve(diag(2L) - B_true)
  Gamma_true <- S_raw %*% t(A_true)

  # Heteroscedasticity and noise streams follow primary Setup 6.
  n_eff1 <- runif_nested(N, 8000, cfg$n1, rep_seed + 302L)
  n_eff2 <- runif_nested(N, 8000, cfg$n2, rep_seed + 303L)
  info_score <- runif_nested(N, 0.40, 1.00, rep_seed + 304L)

  se1 <- 1 / sqrt(n_eff1 * info_score)
  se2 <- 1 / sqrt(n_eff2 * info_score)

  z1_raw <- rnorm_nested(N, rep_seed + 401L)
  z2_raw <- rnorm_nested(N, rep_seed + 402L)
  z1 <- numeric(N)
  z2 <- numeric(N)

  for (b in seq_len(FIXED_LD$n_blocks)) {
    start <- (b - 1L) * cfg$block_size + 1L
    end <- min(b * cfg$block_size, N)
    z1[start:end] <- as.numeric(
      FIXED_LD$L_blocks[[b]] %*% z1_raw[start:end]
    )
    z2[start:end] <- as.numeric(
      FIXED_LD$L_blocks[[b]] %*% z2_raw[start:end]
    )
  }

  beta_hat1 <- Gamma_true[, 1] + z1 * se1
  beta_hat2 <- Gamma_true[, 2] + z2 * se2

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

  # Point fit
  t0 <- proc.time()[["elapsed"]]
  point_fit <- tryCatch(run_HJADE(dt_use, cfg), error = function(e) e)
  point_runtime <- proc.time()[["elapsed"]] - t0

  point_success <- !inherits(point_fit, "error")
  point_error <- if (point_success) NA_character_ else conditionMessage(point_fit)

  if (point_success) {
    est <- point_fit$estimate[c("beta12", "beta21")]
    fit_diag <- copy(point_fit$diagnostics)
  } else {
    est <- c(beta12 = NA_real_, beta21 = NA_real_)
    fit_diag <- data.table(
      whitening_eig_min = NA_real_,
      whitening_eig_max = NA_real_,
      whitening_condition = NA_real_,
      jd_iterations = NA_integer_,
      max_imaginary_mixing = NA_real_,
      stability_product = NA_real_,
      recovery_permutation = NA_character_
    )
  }

  # MBB inference
  if (point_success) {
    t0 <- proc.time()[["elapsed"]]
    boot <- bootstrap_HJADE(
      dt_use, cfg,
      seed_base = rep_seed + 100000L
    )
    boot_runtime <- proc.time()[["elapsed"]] - t0
  } else {
    boot_runtime <- NA_real_
    boot <- list(
      covariance = matrix(NA_real_, 2, 2),
      se = c(beta12 = NA_real_, beta21 = NA_real_),
      boot_estimates = matrix(
        NA_real_, cfg$B_boot, 2,
        dimnames = list(NULL, c("beta12", "beta21"))
      ),
      n_success = 0L,
      n_failure = cfg$B_boot,
      success_rate = 0,
      inference_success = FALSE,
      failure_summary = data.table(
        reason = "point H-JADE fit failed",
        count = cfg$B_boot
      )
    )
  }

  se <- boot$se[c("beta12", "beta21")]
  ci_lo <- est - qnorm(0.975) * se
  ci_hi <- est + qnorm(0.975) * se

  infer_fail <- if (!point_success) {
    point_error
  } else if (!isTRUE(boot$inference_success)) {
    sprintf(
      "bootstrap success rate %.3f below required %.3f",
      boot$success_rate, cfg$min_boot_success_rate
    )
  } else {
    NA_character_
  }

  result <- data.table(
    rep = rep_id,
    theta1 = theta1,
    theta2 = theta2,
    N = N,
    beta_name = c("beta12", "beta21"),
    direction = c("Trait2 -> Trait1", "Trait1 -> Trait2"),
    truth = c(cfg$beta12, cfg$beta21),
    estimate = as.numeric(est),
    se = as.numeric(se),
    ci_lower = as.numeric(ci_lo),
    ci_upper = as.numeric(ci_hi),
    fit_success = point_success,
    inference_success = boot$inference_success,
    failure_reason = infer_fail,
    boot_success = boot$n_success,
    boot_failure = boot$n_failure,
    boot_success_rate = boot$success_rate,
    point_runtime_sec = point_runtime,
    bootstrap_runtime_sec = boot_runtime,
    total_runtime_sec = point_runtime + boot_runtime
  )

  result[inference_success == FALSE,
         c("se", "ci_lower", "ci_upper") :=
           .(NA_real_, NA_real_, NA_real_)]
  result[, `:=`(
    error = estimate - truth,
    abs_error = abs(estimate - truth),
    covered = as.integer(
      is.finite(ci_lower) & ci_lower <= truth & truth <= ci_upper
    ),
    ci_length = ci_upper - ci_lower,
    sign_reversal = as.integer(
      is.finite(estimate) & sign(estimate) != sign(truth)
    )
  )]

  # Replication diagnostics
  lag1_a1 <- within_block_lag_cor(
    alpha[, 1], FIXED_LD$pos_in_block, 1L
  )
  lag5_a1 <- within_block_lag_cor(
    alpha[, 1], FIXED_LD$pos_in_block, 5L
  )
  lag1_a2 <- within_block_lag_cor(
    alpha[, 2], FIXED_LD$pos_in_block, 1L
  )
  lag5_a2 <- within_block_lag_cor(
    alpha[, 2], FIXED_LD$pos_in_block, 5L
  )

  rep_diag <- cbind(
    data.table(
      rep = rep_id,
      theta1 = theta1,
      theta2 = theta2,
      N = N,
      mean_alpha1 = mean(alpha[, 1]),
      mean_alpha2 = mean(alpha[, 2]),
      var_alpha1 = var(alpha[, 1]),
      var_alpha2 = var(alpha[, 2]),
      cor_alpha12 = cor(alpha[, 1], alpha[, 2]),
      excess_kurt_alpha1 = sample_excess_kurtosis(alpha[, 1]),
      excess_kurt_alpha2 = sample_excess_kurtosis(alpha[, 2]),
      empirical_alpha1_lag1 = lag1_a1,
      empirical_alpha1_lag5 = lag5_a1,
      empirical_alpha2_lag1 = lag1_a2,
      empirical_alpha2_lag5 = lag5_a2,
      var_ldnorm_source1 = var(S_norm[, 1]),
      var_ldnorm_source2 = var(S_norm[, 2]),
      cor_ldnorm_sources = cor(S_norm[, 1], S_norm[, 2]),
      excess_kurt_ldnorm_source1 = sample_excess_kurtosis(S_norm[, 1]),
      excess_kurt_ldnorm_source2 = sample_excess_kurtosis(S_norm[, 2]),
      mean_se_trait1 = mean(se1),
      mean_se_trait2 = mean(se2),
      hjade_point_success = point_success,
      hjade_boot_success_rate = boot$success_rate,
      hjade_point_runtime_sec = point_runtime,
      hjade_bootstrap_runtime_sec = boot_runtime
    ),
    fit_diag
  )

  fail <- copy(boot$failure_summary)
  if (nrow(fail)) {
    fail[, `:=`(
      rep = rep_id,
      theta1 = theta1,
      theta2 = theta2,
      sample_N = N
    )]
    setcolorder(
      fail,
      c("rep", "theta1", "theta2", "sample_N", "reason", "count")
    )
  }

  ans <- list(
    result = result,
    diagnostics = rep_diag,
    bootstrap_failures = fail
  )

  if (return_boot_estimates) {
    bd <- as.data.table(boot$boot_estimates)
    bd[, `:=`(
      rep = rep_id,
      boot_id = seq_len(.N),
      theta1 = theta1,
      theta2 = theta2,
      N = N
    )]
    setcolorder(bd, c(
      "rep", "boot_id", "theta1", "theta2", "N", "beta12", "beta21"
    ))
    ans$bootstrap_estimates <- bd
  }

  ans
}

# ------------------------------------------------------------
# Summaries
# ------------------------------------------------------------

summarise_ma5_setting <- function(results_dt, diag_dt, fail_dt, cfg,
                                  dep_summary, elapsed_min, out_dir) {
  # Point / inference summary by target
  summary <- results_dt[
    ,
    .(
      Q_requested = cfg$Q,
      Q_point_success = sum(fit_success & is.finite(estimate)),
      Q_inference_success = sum(inference_success & is.finite(se)),
      point_failure_rate = mean(!fit_success),
      inference_failure_rate = mean(!inference_success),

      mean_estimate = mean(estimate, na.rm = TRUE),
      median_estimate = median(estimate, na.rm = TRUE),
      bias = mean(estimate - truth, na.rm = TRUE),
      empirical_SD = sd(estimate, na.rm = TRUE),
      RMSE = sqrt(mean((estimate - truth)^2, na.rm = TRUE)),
      mean_abs_error = mean(abs(estimate - truth), na.rm = TRUE),

      mean_boot_SE = mean(se, na.rm = TRUE),
      median_boot_SE = median(se, na.rm = TRUE),
      SE_to_empirical_SD =
        mean(se, na.rm = TRUE) / sd(estimate, na.rm = TRUE),

      coverage = mean(covered[inference_success], na.rm = TRUE),
      coverage_MCSE = {
        p <- mean(covered[inference_success], na.rm = TRUE)
        n <- sum(inference_success & is.finite(covered))
        if (is.finite(p) && n > 0) sqrt(p * (1 - p) / n) else NA_real_
      },

      mean_CI_length = mean(ci_length, na.rm = TRUE),
      sign_reversal_rate = mean(sign_reversal, na.rm = TRUE),

      mean_boot_success_rate = mean(boot_success_rate, na.rm = TRUE),
      min_boot_success_rate = min(boot_success_rate, na.rm = TRUE),

      mean_point_runtime_sec = mean(point_runtime_sec, na.rm = TRUE),
      mean_bootstrap_runtime_sec = mean(bootstrap_runtime_sec, na.rm = TRUE),
      mean_total_runtime_sec = mean(total_runtime_sec, na.rm = TRUE)
    ),
    by = .(theta1, theta2, N, beta_name, direction, truth)
  ]

  # Average moment/dependence diagnostics over MC reps
  diag_summary <- diag_dt[
    ,
    .(
      Q = .N,
      mean_var_alpha1 = mean(var_alpha1, na.rm = TRUE),
      mean_var_alpha2 = mean(var_alpha2, na.rm = TRUE),
      mean_cor_alpha12 = mean(cor_alpha12, na.rm = TRUE),
      mean_excess_kurt_alpha1 = mean(excess_kurt_alpha1, na.rm = TRUE),
      mean_excess_kurt_alpha2 = mean(excess_kurt_alpha2, na.rm = TRUE),
      mean_empirical_alpha1_lag1 = mean(empirical_alpha1_lag1, na.rm = TRUE),
      mean_empirical_alpha1_lag5 = mean(empirical_alpha1_lag5, na.rm = TRUE),
      mean_empirical_alpha2_lag1 = mean(empirical_alpha2_lag1, na.rm = TRUE),
      mean_empirical_alpha2_lag5 = mean(empirical_alpha2_lag5, na.rm = TRUE),
      mean_var_ldnorm_source1 = mean(var_ldnorm_source1, na.rm = TRUE),
      mean_var_ldnorm_source2 = mean(var_ldnorm_source2, na.rm = TRUE),
      mean_cor_ldnorm_sources = mean(cor_ldnorm_sources, na.rm = TRUE),
      mean_excess_kurt_ldnorm_source1 =
        mean(excess_kurt_ldnorm_source1, na.rm = TRUE),
      mean_excess_kurt_ldnorm_source2 =
        mean(excess_kurt_ldnorm_source2, na.rm = TRUE),
      mean_whitening_condition =
        mean(whitening_condition, na.rm = TRUE),
      median_jd_iterations = median(jd_iterations, na.rm = TRUE)
    ),
    by = .(theta1, theta2, N)
  ]

  fwrite(results_dt, file.path(out_dir, "ma5_hjade_estimates_long.csv"))
  fwrite(summary, file.path(out_dir, "ma5_hjade_inference_summary.csv"))
  fwrite(diag_dt, file.path(out_dir, "ma5_mc_diagnostics.csv"))
  fwrite(diag_summary, file.path(out_dir, "ma5_mc_diagnostics_summary.csv"))
  fwrite(dep_summary, file.path(out_dir, "ma5_dependence_diagnostics_summary.csv"))

  if (nrow(fail_dt)) {
    fwrite(fail_dt, file.path(out_dir, "ma5_bootstrap_failures_raw.csv"))
    fs <- fail_dt[, .(count = sum(count)), by = reason][order(-count)]
  } else {
    fs <- data.table(reason = character(), count = integer())
  }
  fwrite(fs, file.path(out_dir, "ma5_bootstrap_failure_summary.csv"))

  settings <- data.table(
    theta1 = cfg$theta1,
    theta2 = cfg$theta2,
    N = cfg$N,
    Q = cfg$Q,
    B_boot = cfg$B_boot,
    beta12 = cfg$beta12,
    beta21 = cfg$beta21,
    pi_large = cfg$pi_large,
    sd_small_1 = cfg$sd_small_1,
    sd_large_1 = cfg$sd_large_1,
    sd_small_2 = cfg$sd_small_2,
    sd_large_2 = cfg$sd_large_2,
    n1 = cfg$n1,
    n2 = cfg$n2,
    ld_scenario = cfg$ld_scenario,
    block_size = cfg$block_size,
    ld_seed = cfg$ld_seed,
    boot_block_length = cfg$boot_block_length,
    boot_block_length_multiplier = cfg$boot_block_length_multiplier,
    min_boot_success_rate = cfg$min_boot_success_rate,
    no_target_h2_scaling = TRUE,
    standardized_genotype_scale = TRUE,
    paired_across_theta = TRUE,
    nested_across_N = TRUE,
    elapsed_minutes = elapsed_min
  )
  fwrite(settings, file.path(out_dir, "ma5_settings.csv"))

  list(summary = summary, diagnostics_summary = diag_summary)
}
  }, envir = envir)
}

ma5_single <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Run one final MA(5) sensitivity setting
#
# The calling environment supplies these three configuration values:
#   THETA1_RUN, THETA2_RUN, N_RUN
# ============================================================

ma5_config()
ma5_functions()

if (!exists("THETA1_RUN") || !exists("THETA2_RUN") || !exists("N_RUN")) {
  stop("Set THETA1_RUN, THETA2_RUN and N_RUN before sourcing this runner.")
}

theta1 <- as.numeric(THETA1_RUN)
theta2 <- as.numeric(THETA2_RUN)
N <- as.integer(N_RUN)

if (!(N %in% N_VALUES)) stop("N_RUN must be one of: ", paste(N_VALUES, collapse = ", "))

valid_pair <- any(
  abs(MA5_SETTINGS$theta1 - theta1) < 1e-12 &
    abs(MA5_SETTINGS$theta2 - theta2) < 1e-12
)
if (!valid_pair) stop("Requested theta pair is not in MA5_SETTINGS.")

theta_tag <- function(x) gsub("\\.", "p", format(x, trim = TRUE, scientific = FALSE))
out_dir <- file.path(
  OUTPUT_ROOT,
  sprintf(
    "N%d_theta1_%s_theta2_%s_Q%d_B%d",
    N, theta_tag(theta1), theta_tag(theta2), Q_MC, B_BOOT
  )
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_dir <- file.path(out_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- list(
  N = N,
  N_values = N_VALUES,
  Q = Q_MC,
  B_boot = B_BOOT,
  beta12 = BETA12,
  beta21 = BETA21,
  n1 = GWAS_N1,
  n2 = GWAS_N2,
  pi_large = PI_LARGE,
  sd_small_1 = SD_SMALL_1,
  sd_large_1 = SD_LARGE_1,
  sd_small_2 = SD_SMALL_2,
  sd_large_2 = SD_LARGE_2,
  ld_scenario = LD_SCENARIO,
  rho_ld = 0.8,
  block_size = LD_BLOCK_SIZE,
  ld_seed = LD_SEED,
  use_banded_ld = USE_BANDED_LD,
  m_lag = LD_BAND_LAG,
  max_iter_hjade = HJADE_MAX_ITER,
  whitening_rel_tol = HJADE_WHITENING_REL_TOL,
  diag_rel_tol = HJADE_DIAG_REL_TOL,
  stability_tol = HJADE_STABILITY_TOL,
  boot_block_length_multiplier = BOOT_BLOCK_LENGTH_MULTIPLIER,
  boot_block_length = max(
    1L,
    round(BOOT_BLOCK_LENGTH_MULTIPLIER * N^(1 / 3))
  ),
  min_boot_success_rate = MIN_BOOT_SUCCESS_RATE,
  theta1 = theta1,
  theta2 = theta2,
  checkpoint_schema_version = CHECKPOINT_SCHEMA_VERSION
)

stopifnot(abs(cfg$beta12 * cfg$beta21) < 1)

FIXED_LD <- initialize_fixed_ld_environment(N, cfg)

# Fixed LD and deterministic dependence diagnostics.
fwrite(
  data.table(
    block = seq_len(FIXED_LD$n_blocks),
    rho_block = FIXED_LD$rho_blocks,
    block_size_actual = vapply(FIXED_LD$R_blocks, nrow, integer(1))
  ),
  file.path(out_dir, "fixed_ld_block_summary.csv")
)

fwrite(
  data.table(
    N = N,
    theta1 = theta1,
    theta2 = theta2,
    mean_ld_score = mean(FIXED_LD$ld_score),
    cv_ld_score = sd(FIXED_LD$ld_score) / mean(FIXED_LD$ld_score),
    min_ld_score = min(FIXED_LD$ld_score),
    max_ld_score = max(FIXED_LD$ld_score)
  ),
  file.path(out_dir, "fixed_ld_diagnostics.csv")
)

dep <- make_dependence_diagnostics(N, cfg, FIXED_LD, theta1, theta2)
fwrite(dep$by_snp, file.path(out_dir, "ma5_dependence_diagnostics_by_snp.csv"))
fwrite(dep$summary, file.path(out_dir, "ma5_dependence_diagnostics_summary.csv"))

run_one_checkpointed <- function(rep_id) {
  cp <- file.path(checkpoint_dir, sprintf("rep_%04d.rds", rep_id))

  if (file.exists(cp)) {
    old <- tryCatch(readRDS(cp), error = function(e) NULL)
    is_current <- !is.null(old) &&
      !is.null(old$checkpoint_schema_version) &&
      identical(as.character(old$checkpoint_schema_version),
                as.character(cfg$checkpoint_schema_version))
    if (is_current) return(old)
    unlink(cp)
  }

  ans <- tryCatch(
    simulate_one_ma5_rep(
      rep_id = rep_id,
      cfg = cfg,
      FIXED_LD = FIXED_LD,
      theta1 = theta1,
      theta2 = theta2,
      return_boot_estimates = STORE_BOOT_DRAWS
    ),
    error = function(e) {
      list(
        result = data.table(
          rep = rep_id,
          theta1 = theta1,
          theta2 = theta2,
          N = N,
          beta_name = c("beta12", "beta21"),
          direction = c("Trait2 -> Trait1", "Trait1 -> Trait2"),
          truth = c(cfg$beta12, cfg$beta21),
          estimate = NA_real_,
          se = NA_real_,
          ci_lower = NA_real_,
          ci_upper = NA_real_,
          fit_success = FALSE,
          inference_success = FALSE,
          failure_reason = paste0("replication-level error: ", conditionMessage(e)),
          boot_success = 0L,
          boot_failure = cfg$B_boot,
          boot_success_rate = 0,
          point_runtime_sec = NA_real_,
          bootstrap_runtime_sec = NA_real_,
          total_runtime_sec = NA_real_,
          error = NA_real_,
          abs_error = NA_real_,
          covered = NA_integer_,
          ci_length = NA_real_,
          sign_reversal = NA_integer_
        ),
        diagnostics = data.table(
          rep = rep_id,
          theta1 = theta1,
          theta2 = theta2,
          N = N,
          mean_alpha1 = NA_real_,
          mean_alpha2 = NA_real_,
          var_alpha1 = NA_real_,
          var_alpha2 = NA_real_,
          cor_alpha12 = NA_real_,
          excess_kurt_alpha1 = NA_real_,
          excess_kurt_alpha2 = NA_real_,
          empirical_alpha1_lag1 = NA_real_,
          empirical_alpha1_lag5 = NA_real_,
          empirical_alpha2_lag1 = NA_real_,
          empirical_alpha2_lag5 = NA_real_,
          var_ldnorm_source1 = NA_real_,
          var_ldnorm_source2 = NA_real_,
          cor_ldnorm_sources = NA_real_,
          excess_kurt_ldnorm_source1 = NA_real_,
          excess_kurt_ldnorm_source2 = NA_real_,
          mean_se_trait1 = NA_real_,
          mean_se_trait2 = NA_real_,
          hjade_point_success = FALSE,
          hjade_boot_success_rate = 0,
          hjade_point_runtime_sec = NA_real_,
          hjade_bootstrap_runtime_sec = NA_real_,
          whitening_eig_min = NA_real_,
          whitening_eig_max = NA_real_,
          whitening_condition = NA_real_,
          jd_iterations = NA_integer_,
          max_imaginary_mixing = NA_real_,
          stability_product = NA_real_,
          recovery_permutation = NA_character_,
          replication_error = conditionMessage(e)
        ),
        bootstrap_failures = data.table(
          rep = rep_id, theta1 = theta1, theta2 = theta2, sample_N = N,
          reason = paste0("replication-level error: ", conditionMessage(e)),
          count = cfg$B_boot
        )
      )
    }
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

log_file <- file.path(out_dir, "progress.log")
cat(
  sprintf(
    "MA(5) theta=(%.2f, %.2f), N=%d, Q=%d, B=%d started at %s\n",
    theta1, theta2, N, cfg$Q, cfg$B_boot, Sys.time()
  ),
  file = log_file,
  append = FALSE
)

t_start <- Sys.time()

# Sequential preflight at the full paper specification. The result becomes
# replication 1's normal checkpoint and is reused by the parallel run.
if (VERBOSE) cat("Running sequential MA(5) preflight replication 1 ...\n")
preflight <- run_one_checkpointed(1L)
preflight_bad <- any(
  grepl("replication-level error:", preflight$result$failure_reason, fixed = TRUE),
  na.rm = TRUE
)
if (preflight_bad) {
  msg <- unique(na.omit(preflight$result$failure_reason))
  stop(
    "MA(5) preflight failed: ", paste(msg, collapse = " | "),
    "\nFix this deterministic pipeline error before launching PSOCK workers."
  )
}
if (VERBOSE) cat("MA(5) preflight replication 1 passed; launching/resuming full batch.\n")

if (RUN_PARALLEL) {
  logical_cores <- parallel::detectCores(logical = TRUE)
  physical_cores <- parallel::detectCores(logical = FALSE)
  physical_cap <- if (is.finite(physical_cores)) max(1L, physical_cores - 2L) else MAX_WORKERS
  workers <- max(
    1L,
    min(as.integer(MAX_WORKERS), as.integer(physical_cap),
        as.integer(logical_cores - 1L), cfg$Q)
  )

  if (VERBOSE) {
    cat(sprintf(
      "Running %d MC replications on %d PSOCK workers.\n",
      cfg$Q, workers
    ))
  }

  cl <- parallel::makeCluster(workers)

  results <- tryCatch(
    {
      parallel::clusterEvalQ(cl, {
        suppressPackageStartupMessages({
          library(data.table)
          library(Matrix)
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

      export_names <- c(
        "cfg", "FIXED_LD", "theta1", "theta2", "N",
        "checkpoint_dir", "STORE_BOOT_DRAWS",
        "rmixture_norm_nested", "runif_nested", "rnorm_nested",
        "ma5_coefficients", "ma5_lag_correlations",
        "generate_one_ma5_column", "generate_alpha_blockwise_ma5_nested",
        "within_block_lag_cor", "sample_excess_kurtosis",
        "run_HJADE", "make_ld_moving_block_boot_indices", "bootstrap_HJADE",
        "simulate_one_ma5_rep", "run_one_checkpointed",
        "cjade_hetero", "normalize_A"
      )
      parallel::clusterExport(cl, export_names, envir = environment())

      parallel::parLapply(
        cl,
        as.list(seq_len(cfg$Q)),
        run_one_checkpointed
      )
    },
    finally = {
      try(parallel::stopCluster(cl), silent = TRUE)
    }
  )
} else {
  results <- vector("list", cfg$Q)
  for (q in seq_len(cfg$Q)) {
    results[[q]] <- run_one_checkpointed(q)
    if (VERBOSE && (q %% PRINT_EVERY == 0L || q == cfg$Q)) {
      cat(sprintf("Finished rep %d / %d\n", q, cfg$Q))
    }
  }
}

elapsed_min <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))

res_dt <- rbindlist(lapply(results, `[[`, "result"), fill = TRUE)
diag_dt <- rbindlist(lapply(results, `[[`, "diagnostics"), fill = TRUE)
fail_dt <- rbindlist(lapply(results, `[[`, "bootstrap_failures"), fill = TRUE)

if (STORE_BOOT_DRAWS) {
  boot_dt <- rbindlist(lapply(results, function(x) x$bootstrap_estimates), fill = TRUE)
  fwrite(boot_dt, file.path(out_dir, "ma5_bootstrap_estimates_long.csv"))
}

ans <- summarise_ma5_setting(
  results_dt = res_dt,
  diag_dt = diag_dt,
  fail_dt = fail_dt,
  cfg = cfg,
  dep_summary = dep$summary,
  elapsed_min = elapsed_min,
  out_dir = out_dir
)

cat(
  sprintf("Finished at %s; elapsed %.2f min\n", Sys.time(), elapsed_min),
  file = log_file, append = TRUE
)

# Reproducibility snapshot.
writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)

if (VERBOSE) {
  cat("\nMA(5) inference summary:\n")
  print(ans$summary)
  cat("\nOutputs: ", out_dir, "\n", sep = "")
}
  }, envir = envir)
}

ma5_summary <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Combine all eight MA(5) sensitivity settings
# Run after all theta/N batches have completed.
# ============================================================

ma5_config()
suppressPackageStartupMessages(library(data.table))

theta_tag <- function(x) gsub("\\.", "p", format(x, trim = TRUE, scientific = FALSE))

dirs <- list()
for (ii in seq_len(nrow(MA5_SETTINGS))) {
  for (N in N_VALUES) {
    t1 <- MA5_SETTINGS$theta1[ii]
    t2 <- MA5_SETTINGS$theta2[ii]
    dirs[[length(dirs) + 1L]] <- file.path(
      OUTPUT_ROOT,
      sprintf(
        "N%d_theta1_%s_theta2_%s_Q%d_B%d",
        N, theta_tag(t1), theta_tag(t2), Q_MC, B_BOOT
      )
    )
  }
}

required_files <- c(
  "ma5_hjade_estimates_long.csv",
  "ma5_hjade_inference_summary.csv",
  "ma5_mc_diagnostics_summary.csv",
  "ma5_dependence_diagnostics_summary.csv",
  "ma5_bootstrap_failure_summary.csv"
)

missing <- unlist(lapply(dirs, function(d) {
  p <- file.path(d, required_files)
  p[!file.exists(p)]
}))

if (length(missing)) {
  stop(
    "Not all eight MA(5) settings are complete. Missing:\n",
    paste(missing, collapse = "\n")
  )
}

combined_dir <- file.path(OUTPUT_ROOT, "_combined")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

read_bind <- function(fname) {
  rbindlist(lapply(dirs, function(d) fread(file.path(d, fname))), fill = TRUE)
}

est <- read_bind("ma5_hjade_estimates_long.csv")
inf <- read_bind("ma5_hjade_inference_summary.csv")
mom <- read_bind("ma5_mc_diagnostics_summary.csv")
dep <- read_bind("ma5_dependence_diagnostics_summary.csv")
fail <- read_bind("ma5_bootstrap_failure_summary.csv")

setorder(est, theta1, theta2, N, beta_name, rep)
setorder(inf, theta1, theta2, N, beta_name)
setorder(dep, theta1, theta2, N)
setorder(mom, theta1, theta2, N)

fwrite(est, file.path(combined_dir, "MA5_ESTIMATES_LONG.csv"))
fwrite(inf, file.path(combined_dir, "MA5_HJADE_INFERENCE_TABLE.csv"))
fwrite(dep, file.path(combined_dir, "MA5_DEPENDENCE_DIAGNOSTICS_TABLE.csv"))
fwrite(mom, file.path(combined_dir, "MA5_MOMENT_DIAGNOSTICS_TABLE.csv"))
fwrite(fail, file.path(combined_dir, "MA5_BOOTSTRAP_FAILURES.csv"))

# Compact table closely matching the manuscript's sensitivity table.
paper_table <- inf[
  ,
  .(
    theta1, theta2, N, beta_name, truth,
    Mean = mean_estimate,
    Median = median_estimate,
    Bias = bias,
    Emp_SD = empirical_SD,
    Boot_SE = mean_boot_SE,
    SE_SD_ratio = SE_to_empirical_SD,
    CP = coverage,
    CP_MCSE = coverage_MCSE,
    CI_length = mean_CI_length,
    Sign_reversal_pct = 100 * sign_reversal_rate,
    Point_failure_pct = 100 * point_failure_rate,
    Inference_failure_pct = 100 * inference_failure_rate
  )
]
fwrite(paper_table, file.path(combined_dir, "MA5_PAPER_TABLE.csv"))

# Data used by the two publication boxplots.
plot_data <- est[
  fit_success & is.finite(estimate),
  .(
    theta1, theta2, N, beta_name, truth, rep, estimate
  )
]
plot_data[, theta_label := sprintf("(%.1f, %.1f)", theta1, theta2)]
fwrite(plot_data, file.path(combined_dir, "MA5_PLOT_DATA.csv"))

cat("Combined MA(5) outputs written to:\n", combined_dir, "\n", sep = "")
print(paper_table)
  }, envir = envir)
}

ma5_plot <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Publication-style boxplots for final MA(5) sensitivity
# Base R only; no additional plotting package required.
# ============================================================

ma5_config()
suppressPackageStartupMessages(library(data.table))

combined_dir <- file.path(OUTPUT_ROOT, "_combined")
plot_path <- file.path(combined_dir, "MA5_PLOT_DATA.csv")
if (!file.exists(plot_path)) {
  stop("Run 04_combine_ma5_results.R first.")
}
dt <- fread(plot_path)

theta_levels <- c("(0.0, 0.0)", "(0.2, 0.5)", "(0.5, 0.5)", "(0.8, 0.5)")

make_one <- function(target_beta, truth, file_stub, ylab) {
  d <- dt[dt$beta_name == target_beta]
  d[, theta_label := factor(theta_label, levels = theta_levels)]

  # Pair N=2000 and N=5000 within each theta setting, matching the
  # manuscript display and making the increasing-N comparison immediate.
  group_levels <- as.vector(rbind(
    paste0("2000_", theta_levels),
    paste0("5000_", theta_levels)
  ))
  groups <- factor(
    paste0(d$N, "_", as.character(d$theta_label)),
    levels = group_levels
  )

  pdf(file.path(combined_dir, paste0(file_stub, ".pdf")), width = 9.2, height = 5.4)
  op <- par(mar = c(8, 4.5, 1.2, 1), las = 2)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)

  boxplot(
    d$estimate ~ groups,
    outline = TRUE,
    ylab = ylab,
    xlab = "",
    xaxt = "n"
  )
  abline(h = truth, lty = 2, lwd = 1.5)

  labs <- c(
    "(0,0)\nN=2000", "(0,0)\nN=5000",
    "(0.2,0.5)\nN=2000", "(0.2,0.5)\nN=5000",
    "(0.5,0.5)\nN=2000", "(0.5,0.5)\nN=5000",
    "(0.8,0.5)\nN=2000", "(0.8,0.5)\nN=5000"
  )
  axis(1, at = seq_along(labs), labels = labs, cex.axis = 0.82)

  invisible(NULL)
}

make_one("beta12", BETA12, "fig_local_dependence_beta12_final",
         expression(hat(beta)[12]))
make_one("beta21", BETA21, "fig_local_dependence_beta21_final",
         expression(hat(beta)[21]))

cat("MA(5) figures written to:\n", combined_dir, "\n", sep = "")
  }, envir = envir)
}

ma5_crosscheck <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Cross-batch validation:
# At theta=(0,0), the MA(5) experiment reproduces primary Setup 6 H-JADE,
# including point estimates and MBB inference, replication by replication.
# Run only AFTER the primary batch and the MA(5) batch are complete.
# ============================================================

ma5_config()
suppressPackageStartupMessages(library(data.table))

out <- list()

for (N in N_VALUES) {
  ma_dir <- file.path(
    OUTPUT_ROOT,
    sprintf("N%d_theta1_0_theta2_0_Q%d_B%d", N, Q_MC, B_BOOT)
  )
  ma_path <- file.path(ma_dir, "ma5_hjade_estimates_long.csv")

  main_dir <- file.path(getwd(), "outputs", "simulations", "main", sprintf("setup6_N%d", N))
  main_path <- file.path(main_dir, "mc_all_methods_estimates_long.csv")

  if (!file.exists(ma_path) || !file.exists(main_path)) {
    warning("Missing one of the cross-batch comparison files for N=", N)
    next
  }

  ma <- fread(ma_path)[, .(
    rep, beta_name,
    ma_estimate = estimate,
    ma_se = se,
    ma_ci_lower = ci_lower,
    ma_ci_upper = ci_upper,
    ma_boot_success_rate = boot_success_rate,
    ma_fit_success = fit_success,
    ma_inference_success = inference_success
  )]

  mn <- fread(main_path)[method == "H-JADE", .(
    rep, beta_name,
    main_estimate = estimate,
    main_se = se,
    main_ci_lower = ci_lower,
    main_ci_upper = ci_upper,
    main_boot_success_rate = boot_success_rate,
    main_fit_success = fit_success,
    main_inference_success = inference_success
  )]

  z <- merge(ma, mn, by = c("rep", "beta_name"), all = TRUE)
  z[, `:=`(
    estimate_difference = ma_estimate - main_estimate,
    se_difference = ma_se - main_se,
    ci_lower_difference = ma_ci_lower - main_ci_lower,
    ci_upper_difference = ma_ci_upper - main_ci_upper,
    boot_success_rate_difference = ma_boot_success_rate - main_boot_success_rate,
    fit_success_match = ma_fit_success == main_fit_success,
    inference_success_match = ma_inference_success == main_inference_success,
    N = N
  )]
  out[[length(out) + 1L]] <- z
}

if (!length(out)) stop("No comparable completed primary Setup-6 batch found.")

ans <- rbindlist(out, fill = TRUE)
combined_dir <- file.path(OUTPUT_ROOT, "_combined")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(ans, file.path(combined_dir, "THETA0_VS_MAIN_SETUP6_VALIDATION.csv"))

max_abs <- function(x) {
  if (!any(is.finite(x))) return(NA_real_)
  max(abs(x), na.rm = TRUE)
}

summary <- ans[, .(
  n = .N,
  max_abs_estimate_difference = max_abs(estimate_difference),
  max_abs_se_difference = max_abs(se_difference),
  max_abs_ci_lower_difference = max_abs(ci_lower_difference),
  max_abs_ci_upper_difference = max_abs(ci_upper_difference),
  max_abs_boot_success_rate_difference = max_abs(boot_success_rate_difference),
  all_fit_success_flags_match = all(fit_success_match %in% TRUE),
  all_inference_success_flags_match = all(inference_success_match %in% TRUE)
), by = .(N, beta_name)]

fwrite(summary, file.path(combined_dir, "THETA0_VS_MAIN_SETUP6_VALIDATION_SUMMARY.csv"))
print(summary)

tol <- 1e-8
num_cols <- c(
  "max_abs_estimate_difference", "max_abs_se_difference",
  "max_abs_ci_lower_difference", "max_abs_ci_upper_difference",
  "max_abs_boot_success_rate_difference"
)
num_ok <- all(vapply(num_cols, function(nm) {
  x <- summary[[nm]]
  all(is.na(x) | x <= tol)
}, logical(1)))
flag_ok <- all(summary$all_fit_success_flags_match) && all(summary$all_inference_success_flags_match)

if (!num_ok || !flag_ok) {
  stop(
    "theta=(0,0) MA(5) does not reproduce primary Setup 6 to tolerance ", tol,
    ". Inspect THETA0_VS_MAIN_SETUP6_VALIDATION.csv before manuscript use."
  )
}

writeLines(c(
  "THETA=(0,0) MA(5) VS PRIMARY SETUP-6 VALIDATION PASSED",
  "======================================================",
  paste0("Tolerance: ", tol),
  "Point estimates, bootstrap SEs/CIs, bootstrap success rates, and success flags match."
), file.path(combined_dir, "THETA0_VALIDATION_PASS.txt"))

cat("theta=(0,0) reproduces revised primary Setup 6, including MBB inference.\n")
  }, envir = envir)
}

ma5_suite <- function(envir = .GlobalEnv) {
  evalq({
ma5_config()

# ============================================================
# Complete MA(5) sensitivity batch.
# Runs all eight theta/N jobs sequentially at the outer level; each job uses
# PSOCK parallelism over Monte Carlo replications and per-rep checkpoints.
# The final cross-batch validation requires primary Setup 6 to have been run.
# ============================================================

jobs <- expand.grid(
  idx = seq_len(nrow(MA5_SETTINGS)),
  N = N_VALUES,
  KEEP.OUT.ATTRS = FALSE
)

for (jj in seq_len(nrow(jobs))) {
  ii <- jobs$idx[jj]
  THETA1_RUN <- MA5_SETTINGS$theta1[ii]
  THETA2_RUN <- MA5_SETTINGS$theta2[ii]
  N_RUN <- jobs$N[jj]

  cat(
    "\n============================================================\n",
    sprintf(
      "Starting MA(5) theta=(%.2f, %.2f), N=%d\n",
      THETA1_RUN, THETA2_RUN, N_RUN
    ),
    "============================================================\n",
    sep = ""
  )

  ma5_single()
}

ma5_summary()
ma5_plot()
ma5_crosscheck()
  }, envir = envir)
}

ma5_check <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Environment check for final MA(5) sensitivity batch
# ============================================================

ma5_config()

required <- c("data.table", "Matrix", "parallel")
ok <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))

cat("R version: ", R.version.string, "\n", sep = "")
cat("Platform: ", R.version$platform, "\n", sep = "")
cat("Logical cores: ", parallel::detectCores(logical = TRUE), "\n", sep = "")
cat("Physical cores: ", parallel::detectCores(logical = FALSE), "\n", sep = "")
cat("\nRequired packages:\n")
print(data.frame(package = required, available = ok))

if (!all(ok)) {
  stop("Missing required package(s): ", paste(required[!ok], collapse = ", "))
}

needed_files <- c("helpers.R", "hjade.R", "focusing.R", "simulation_ma5.R")
found <- file.exists(file.path(.project_dir, needed_files))
cat("\nRequired code files:\n")
print(data.frame(file = needed_files, exists = found))
if (!all(found)) stop("Missing MA(5) source file(s): ", paste(needed_files[!found], collapse = ", "))

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
test_file <- file.path(OUTPUT_ROOT, ".__write_test__")
writeLines("ok", test_file)
unlink(test_file)

cat("\nMA(5) environment check passed.\n")
  }, envir = envir)
}
