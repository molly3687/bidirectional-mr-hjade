# ============================================================
# Cross-batch validation:
# theta=(0,0) MA(5) must reproduce revised primary Setup 6 H-JADE,
# including point estimates and MBB inference, replication by replication.
# Run only AFTER the primary batch and the MA(5) batch are complete.
# ============================================================

source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))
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
