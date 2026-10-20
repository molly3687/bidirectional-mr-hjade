# ============================================================
# Wrapper for Li & Ye (JRSSB 2025) focusing procedures
# ============================================================
# IMPORTANT:
#   - Focused-main.R is the authors' released implementation supplied by the user.
#   - It is sourced unchanged; this wrapper only handles simulated-data
#     preprocessing, reproducible seeds, diagnostics, timing, and output format.
#   - The released implementation uses its own <=2 focused-set rejection rule
#     and x1.2 finite-sample adjustment. We deliberately preserve those choices.
# ============================================================

focused_main_file <- file.path(CODE_DIR, "Focused-main.R")
if (!file.exists(focused_main_file)) {
  stop("Cannot find Li--Ye authors' Focused-main.R at: ", focused_main_file)
}
focused_main_md5 <- unname(tools::md5sum(focused_main_file))
if (!identical(focused_main_md5, FOCUSED_MAIN_EXPECTED_MD5)) {
  stop(
    "Focused-main.R MD5 does not match the archived authors' file. Expected ",
    FOCUSED_MAIN_EXPECTED_MD5, "; found ", focused_main_md5,
    ". Restore the supplied Focused-main.R rather than editing it."
  )
}
source(focused_main_file)

if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function") ||
    !exists("Boot.med", mode = "function")) {
  stop("Focused-main.R was sourced, but expected Li--Ye functions were not found.")
}

max_pairwise_r2_kept <- function(idx, FIXED_LD) {
  if (length(idx) <= 1L) return(0)
  mx <- 0
  for (bb in unique(FIXED_LD$block_id[idx])) {
    jj <- idx[FIXED_LD$block_id[idx] == bb]
    if (length(jj) <= 1L) next
    pos <- FIXED_LD$pos_in_block[jj]
    Rsub <- FIXED_LD$R_blocks[[bb]][pos, pos, drop = FALSE]
    diag(Rsub) <- 0
    mx <- max(mx, max(Rsub^2))
  }
  mx
}

make_liye_directional_panel <- function(p_exp, FIXED_LD, cfg) {
  # Li--Ye's practical preprocessing first uses a permissive exposure screen.
  # In the synthetic setting we already have the full summary vector, but we
  # retain this step to document the mapping to their workflow.
  rough_idx <- which(is.finite(p_exp) & p_exp < cfg$focus_rough_screen_p)

  # Variants eligible to become clump index SNPs.
  eligible_idx <- rough_idx[p_exp[rough_idx] <= cfg$focus_clump_p1]

  # There are no genomic base-pair coordinates in the block-AR simulation.
  # We therefore use the exact simulated R: variants in different blocks have
  # R=0, and within blocks we greedily retain the lowest-p variant first.
  kept <- ld_clump_greedy(
    candidates = eligible_idx,
    pvals = p_exp,
    block_id = FIXED_LD$block_id,
    pos_in_block = FIXED_LD$pos_in_block,
    R_blocks = FIXED_LD$R_blocks,
    r2_thresh = cfg$focus_clump_r2
  )

  max_r2 <- max_pairwise_r2_kept(kept, FIXED_LD)
  if (!is.finite(max_r2) || max_r2 > cfg$focus_clump_r2 + 1e-12) {
    stop("Li--Ye directional clumping check failed: retained panel exceeds r^2 threshold.")
  }

  list(
    idx = kept,
    rough_screen_n = length(rough_idx),
    index_eligible_n = length(eligible_idx),
    candidate_p = length(kept),
    max_r2 = max_r2
  )
}

liye_pval_display <- function(pval, method, small_rule, Nbs) {
  if (is.na(pval)) return(NA_character_)
  if (isTRUE(small_rule) && pval == 0) return("0 (released <=2 rule)")
  if (identical(method, "Focused Median") && pval == 0) {
    return(paste0("<1/", Nbs))
  }
  format(pval, digits = 6, scientific = TRUE)
}

run_one_liye_focusing <- function(beta_out, se_out, beta_exp, se_exp,
                                  panel_meta, method, method_label, tau_f,
                                  direction, beta_name, beta_true,
                                  bootstrap_seed, cfg) {
  panel_idx <- panel_meta$idx
  p_cand <- length(panel_idx)
  preprocess_runtime_sec <- if (!is.null(panel_meta$runtime_sec)) panel_meta$runtime_sec else NA_real_

  bx <- beta_exp[panel_idx]
  bxse <- se_exp[panel_idx]
  by <- beta_out[panel_idx]
  byse <- se_out[panel_idx]

  # This is exactly the tuning rule used in the released authors' example/code.
  # For p=0 it is NaN; the released function then reaches its <=2 rule. We keep
  # that behavior and record it explicitly rather than silently redefining it.
  tau_s <- suppressWarnings(qnorm(1 - 1 / p_cand))
  strong_exp_n <- if (p_cand == 0L) 0L else {
    sum(abs(bx) / bxse >= tau_s, na.rm = TRUE)
  }

  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch({
    if (identical(method, "Focused IVW")) {
      Focused.ivw.test(
        beta.out = by,
        beta.exp = bx,
        se.out = byse,
        se.exp = bxse,
        tau.f = tau_f,
        tau.s = tau_s,
        alpha = cfg$focus_confidence_level
      )
    } else if (identical(method, "Focused Median")) {
      set.seed(bootstrap_seed)
      Focused.med.test(
        beta.out = by,
        beta.exp = bx,
        se.out = byse,
        se.exp = bxse,
        tau.f = tau_f,
        tau.s = tau_s,
        alpha = cfg$focus_confidence_level,
        Nbs = cfg$focus_median_Nbs
      )
    } else {
      stop("Unknown focusing method: ", method)
    }
  }, error = function(e) e)
  runtime_sec <- proc.time()[["elapsed"]] - t0

  if (inherits(fit, "error")) {
    return(data.table::data.table(
      method = method_label,
      method_family = method,
      tau_f = tau_f,
      direction = direction,
      beta_name = beta_name,
      beta_true = beta_true,
      rough_screen_n = panel_meta$rough_screen_n,
      index_eligible_n = panel_meta$index_eligible_n,
      candidate_p = p_cand,
      panel_max_r2 = panel_meta$max_r2,
      tau_s = tau_s,
      strong_exp_n = strong_exp_n,
      focused_n = NA_integer_,
      small_focused_rule_trigger = NA,
      empty_candidate_panel = (p_cand == 0L),
      statistic = NA_real_,
      rejection_region_lower = NA_real_,
      rejection_region_upper = NA_real_,
      pval = NA_real_,
      pval_display = NA_character_,
      reject_005 = NA,
      fit_success = FALSE,
      failure_reason = conditionMessage(fit),
      preprocess_runtime_sec = preprocess_runtime_sec,
      method_runtime_sec = runtime_sec,
      total_runtime_sec = preprocess_runtime_sec + runtime_sec
    ))
  }

  Vtau <- fit$Vtau
  nf <- length(Vtau)
  small_rule <- nf <= 2L

  stat <- if (identical(method, "Focused IVW")) {
    if (!is.null(fit$IVW.focus)) as.numeric(fit$IVW.focus) else NA_real_
  } else {
    if (!is.null(fit$Med.focus)) as.numeric(fit$Med.focus) else NA_real_
  }

  rej_region <- c(NA_real_, NA_real_)
  if (!is.null(fit$rej.region) && length(fit$rej.region) >= 2L) {
    rej_region <- as.numeric(fit$rej.region[1:2])
  }
  pval <- if (!is.null(fit$pval)) as.numeric(fit$pval) else NA_real_
  reject <- if (!is.null(fit$rej)) isTRUE(fit$rej) else NA

  data.table::data.table(
    method = method_label,
    method_family = method,
    tau_f = tau_f,
    direction = direction,
    beta_name = beta_name,
    beta_true = beta_true,
    rough_screen_n = panel_meta$rough_screen_n,
    index_eligible_n = panel_meta$index_eligible_n,
    candidate_p = p_cand,
    panel_max_r2 = panel_meta$max_r2,
    tau_s = tau_s,
    strong_exp_n = strong_exp_n,
    focused_n = nf,
    small_focused_rule_trigger = small_rule,
    empty_candidate_panel = (p_cand == 0L),
    statistic = stat,
    rejection_region_lower = rej_region[1],
    rejection_region_upper = rej_region[2],
    pval = pval,
    pval_display = liye_pval_display(pval, method, small_rule, cfg$focus_median_Nbs),
    reject_005 = reject,
    fit_success = TRUE,
    failure_reason = NA_character_,
    preprocess_runtime_sec = preprocess_runtime_sec,
    method_runtime_sec = runtime_sec,
    total_runtime_sec = preprocess_runtime_sec + runtime_sec
  )
}

run_liye_focusing_both_directions <- function(rep_id, rep_seed,
                                               beta_hat1, se1, p1,
                                               beta_hat2, se2, p2,
                                               FIXED_LD, cfg) {
  if (!isTRUE(cfg$run_liye_focusing)) return(data.table::data.table())

  tpanel <- proc.time()[["elapsed"]]
  panel_1_to_2 <- make_liye_directional_panel(p1, FIXED_LD, cfg)
  panel_1_to_2$runtime_sec <- proc.time()[["elapsed"]] - tpanel

  tpanel <- proc.time()[["elapsed"]]
  panel_2_to_1 <- make_liye_directional_panel(p2, FIXED_LD, cfg)
  panel_2_to_1$runtime_sec <- proc.time()[["elapsed"]] - tpanel

  out <- vector("list", 2L * nrow(cfg$focus_method_specs))
  kk <- 1L

  for (ii in seq_len(nrow(cfg$focus_method_specs))) {
    method <- cfg$focus_method_specs$method[ii]
    method_label <- cfg$focus_method_specs$method_label[ii]
    tau_f <- cfg$focus_method_specs$tau_f[ii]

    # Trait 1 -> Trait 2 corresponds to beta21 in the paper's B matrix.
    rr <- run_one_liye_focusing(
      beta_out = beta_hat2, se_out = se2,
      beta_exp = beta_hat1, se_exp = se1,
      panel_meta = panel_1_to_2,
      method = method, method_label = method_label, tau_f = tau_f,
      direction = "Trait1 -> Trait2", beta_name = "beta21",
      beta_true = cfg$beta21,
      bootstrap_seed = rep_seed + 3000L + 10L * ii,
      cfg = cfg
    )
    rr[, rep := rep_id]
    out[[kk]] <- rr
    kk <- kk + 1L

    # Trait 2 -> Trait 1 corresponds to beta12.
    rr <- run_one_liye_focusing(
      beta_out = beta_hat1, se_out = se1,
      beta_exp = beta_hat2, se_exp = se2,
      panel_meta = panel_2_to_1,
      method = method, method_label = method_label, tau_f = tau_f,
      direction = "Trait2 -> Trait1", beta_name = "beta12",
      beta_true = cfg$beta12,
      bootstrap_seed = rep_seed + 4000L + 10L * ii,
      cfg = cfg
    )
    rr[, rep := rep_id]
    out[[kk]] <- rr
    kk <- kk + 1L
  }

  ans <- data.table::rbindlist(out, fill = TRUE)
  data.table::setcolorder(ans, c("rep", setdiff(names(ans), "rep")))
  ans
}
