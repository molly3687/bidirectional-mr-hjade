# Rebuild only paper summaries/figures from completed LHC-MR batch outputs.
# No LHC-MR or H-JADE fits are run here.
source(file.path("R_code_final", "25_summarise_lhcmr_comparison.R"))
source(file.path("R_code_final", "26_plot_lhcmr_comparison.R"))
cat("LHC-MR comparison post-processing completed.\n")
