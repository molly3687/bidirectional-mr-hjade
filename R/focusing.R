# Li--Ye focusing functions and simulation preprocessing.

#focused IVW method
#input: effect size on the outcome "beta.out" and its standard error "se.out"; 
#        effect size on the exposure "beta.exp" and its standard error "se.exp"; 
#        threshold for focusing "tau.f", threshold for strong IV "tau.s", significance level "alpha"
#output: "Vtau": the focused set; "rej.region": the rejection region; "pval": the p-value; 
#         "rej": reject(true) or not; IVW.focus: the value of test statistic.
Focused.ivw.test<-function(beta.out, beta.exp, se.out, se.exp, tau.f=NULL,tau.s=NULL, alpha=0.95){
  p<-length(beta.out)
  if(is.null(tau.f)){
    tau.f= qnorm(0.9)
  }
  Vtau<-which(abs(beta.out)/se.out <= tau.f)
  if(is.null(tau.s)){
    tau.s= qnorm(1-1/p)
  }
  Vtau<-intersect(Vtau, which(abs(beta.exp)/se.exp>=tau.s))
  if(length(Vtau)<=2){
    return(list(Vtau=Vtau, ctr.bs=NA, 
                rej= TRUE, Q.focus=NA, pval=0))
  }
  wts0<-(beta.exp[Vtau]/se.out[Vtau])^2
  wts<-1/beta.exp[Vtau]*wts0/sum(wts0)
  Q.focus=sum(beta.out[Vtau]*wts)
  V.trunc<-1-2*tau.f*dnorm(tau.f)/(pnorm(tau.f)-pnorm(-tau.f))
  sd.psi<-sqrt(V.trunc)/sqrt(sum(wts0))*1.2 #adjusted for remaining bias
  pval.psi=2*(1-pnorm(abs(Q.focus)/sd.psi))
  list(Vtau=Vtau, rej.region=qnorm(0.5+alpha/2)*sd.psi*c(-1,1), pval=pval.psi,
       rej=(pval.psi<=1-alpha), IVW.focus=Q.focus)

}

#focused Median method
#input: effect size on the outcome "beta.out" and its standard error "se.out"; 
#        effect size on the exposure "beta.exp" and its standard error "se.exp"; 
#        threshold for focusing "tau.f", threshold for strong IV "tau.s", significance level "alpha";
#         weight.order: allows for weighted median, simple weight with value -1; "Nbs": rounds of bootstrap.
#output: "Vtau": the focused set; "rej.region": the rejection region; "pval": the p-value; 
#         "rej": reject(true) or not; IVW.focus: the value of test statistic.
Focused.med.test<-function(beta.out, beta.exp, se.out, se.exp, tau.f=NULL, tau.s=NULL, alpha=0.95,
                     weight.order=-1, Nbs=300){
  p<-length(beta.out)
  if(is.null(tau.f)){
    tau.f= qnorm(0.9)
  }
  Vtau<-which(abs(beta.out)/se.out <= tau.f)
  if(is.null(tau.s)){
    tau.s= qnorm(1-1/p)
  }
  Vtau<-intersect(Vtau, which(abs(beta.exp)/se.exp>=tau.s))
  if(length(Vtau)<=2){
    return(list(Vtau=Vtau, ctr.bs=NA, 
                rej= TRUE, Q.focus=NA, pval=0))
  }
  wts<-(beta.exp)^weight.order
  Q.focus=median((beta.out[Vtau])*wts[Vtau])
  inf.bs<-Boot.med(wts=wts, b_out=beta.out, se_out=se.out,
                     Nbs=Nbs, tau=tau.f, Q.focus=Q.focus, Vtau=Vtau, alpha=alpha)
  list(Vtau=Vtau, rej.region=inf.bs$ctr.bs, pval=inf.bs$pval,
       rej=(inf.bs$pval<=1-alpha), Med.focus=Q.focus)
}
Boot.med<-function(b_out,se_out, wts, Nbs, tau, Q.focus, Vtau=NULL, alpha) {
  Q.bs <- rep(0, Nbs)
  a.truc<- -tau
  b.truc<- tau
  Z.truc<-pnorm(b.truc)-pnorm(a.truc)
  
  for (i in 1:Nbs) {
    z.tau<-qnorm(runif(length(Vtau))*Z.truc+pnorm(a.truc))-
      (dnorm(a.truc)-dnorm(b.truc))/Z.truc
    z.tau<-z.tau*1.2 #adjusted for remaining bias
    
    Q.bs[i]<- median(wts[Vtau]*se_out[Vtau]*z.tau)
  }
  list(ctr.bs=quantile(Q.bs,c(0.5-alpha/2, 0.5+alpha/2)),pval=mean(abs(Q.bs)>=abs(Q.focus)))
}

focusing_simulation <- function(envir = .GlobalEnv) {
  evalq({
# ============================================================
# Wrapper for Li & Ye (JRSSB 2025) focusing procedures
# ============================================================
# The Li--Ye reference functions are defined in this module. The wrapper handles
# simulation preprocessing, random seeds, diagnostics, timing and output.
# The reference implementation uses the <=2 focused-set rejection rule
# and a 1.2 finite-sample adjustment.
# ============================================================

# Fingerprint the focusing module used for this analysis.
focused_main_md5 <- code_checksum("focusing.R")

if (!exists("Focused.ivw.test", mode = "function") ||
    !exists("Focused.med.test", mode = "function") ||
    !exists("Boot.med", mode = "function")) {
  stop("The Li--Ye focusing functions are unavailable.")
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
  # The synthetic setting provides the full summary vector; the screening
  # step is retained to match the Li--Ye preprocessing procedure.
  rough_idx <- which(is.finite(p_exp) & p_exp < cfg$focus_rough_screen_p)

  # Variants eligible to become clump index SNPs.
  eligible_idx <- rough_idx[p_exp[rough_idx] <= cfg$focus_clump_p1]

  # There are no genomic base-pair coordinates in the block-AR simulation.
  # Clumping uses the simulated R: variants in different blocks have
  # R=0, and the lowest-p variants are retained greedily within blocks.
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

  # The strong-instrument threshold follows the Li--Ye reference example.
  # When p=0, tau_s is NaN and the reference functions apply their <=2 rule.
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
  }, envir = envir)
}
