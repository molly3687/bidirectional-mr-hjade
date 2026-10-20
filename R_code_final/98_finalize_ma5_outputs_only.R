# Rebuild only combined MA(5) summaries/figures from completed setting outputs.
# No Monte Carlo or bootstrap fits are run here.
source(file.path("R_code_final", "04_combine_ma5_results.R"))
source(file.path("R_code_final", "05_plot_ma5_sensitivity.R"))
cat("MA(5) post-processing completed.\n")
