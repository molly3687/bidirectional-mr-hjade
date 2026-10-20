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
# RNG helpers shared with the revised primary simulation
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
# H-JADE and MBB: same implementation as revised primary batch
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

  # Same heteroscedasticity/noise streams as revised primary Setup 6.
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
