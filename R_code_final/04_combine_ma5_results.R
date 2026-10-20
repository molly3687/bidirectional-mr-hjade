# ============================================================
# Combine all eight MA(5) sensitivity settings
# Run after all theta/N batches have completed.
# ============================================================

source(file.path("R_code_final", "00_ma5_sensitivity_config.R"))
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
