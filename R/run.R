# Bi-directional Mendelian randomization: H-JADE and comparison analyses.
#
# Keep these ten R files in the same directory. From an R session:
#
#   source("run.R")
#   bimr_run("check_code")
#   bimr_run("main_one", setup = 2, N = 5000)
#   bimr_run("main")
#
# Other tasks:
#   main_mirrored       directional null simulations
#   main_finalize       primary simulation tables and figures
#   setting2_newseed    independent Setting 2 experiment
#   ma5                 MA(5) sensitivity simulations
#   ma5_one             one combination, with theta1, theta2 and N
#   ma5_finalize        MA(5) tables and figures
#   ma5_crosscheck      compare the independent-signal case with Setup 6
#   lhcmr               LHC-MR comparison
#   lhcmr_finalize      LHC-MR tables and figures
#   real_hjade          GWAS H-JADE analysis (three trait pairs)
#   real_hjade_plot     forest plot from existing H-JADE results
#   real_liye           Li--Ye exact/proxy analyses and tables
#   real_liye_exact     exact-match analysis only
#   real_liye_proxy     proxy analysis (requires exact-match inputs)
#   real_liye_finalize  tables from existing Li--Ye results
#   check_main          primary simulation dependencies
#   check_ma5           MA(5) dependencies
#   check_lhcmr         LHC-MR dependencies
#
# Loading these files does not run simulations or GWAS analyses.
# Required R packages and external resources must be installed separately.
# GWAS VCFs, European LD scores, reference genotypes, PLINK, and LHC-MR
# reference data are not distributed with these scripts. OpenGWAS access
# uses the OPENGWAS_JWT environment variable; do not put tokens in source.
# Outputs are saved beneath outputs/ in the project directory.

.project_dir <- local({
  frames <- sys.frames()
  sources <- lapply(frames, function(frame) frame$ofile)
  sources <- Filter(function(x) is.character(x) && length(x) == 1L, sources)
  if (length(sources)) {
    dirname(normalizePath(sources[[length(sources)]], mustWork = TRUE))
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
})

.project_modules <- c(
  "helpers.R", "hjade.R", "focusing.R",
  "simulation_main.R", "simulation_setting2.R", "simulation_ma5.R",
  "simulation_lhcmr.R", "realdata_hjade.R", "realdata_focusing.R"
)
for (.module in .project_modules) {
  base::source(file.path(.project_dir, .module), local = .GlobalEnv)
}
rm(.module)

bimr_run <- function(task, setup = NULL, N = NULL, theta1 = NULL, theta2 = NULL) {
  stopifnot(is.character(task), length(task) == 1L, !is.na(task))
  if (!identical(normalizePath(getwd(), winslash = "/"),
                 normalizePath(.project_dir, winslash = "/"))) {
    setwd(.project_dir)
    message("Working directory: ", .project_dir)
  }

  if (task == "check_code") {
    files <- c("run.R", .project_modules)
    missing_files <- files[!file.exists(file.path(.project_dir, files))]
    if (length(missing_files)) stop("Missing source files: ", paste(missing_files, collapse = ", "))
    required <- c("cjade_hetero", "normalize_A", "Focused.ivw.test", "Focused.med.test",
                  "focusing_simulation",
                  "main_config", "main_single", "main_suite", "setting2_suite",
                  "ma5_suite", "lhcmr_suite", "real_hjade_analysis", "liye_suite")
    missing_functions <- required[!vapply(required, exists, logical(1),
                                          mode = "function", inherits = TRUE)]
    if (length(missing_functions)) stop("Missing functions: ", paste(missing_functions, collapse = ", "))
    message("All ten source files and principal entry points are available.")
    message("No simulation or data analysis was executed.")
  } else if (task == "main_one") {
    if (length(setup) != 1L || is.na(setup) || !(setup %in% 1:6))
      stop("setup must be 1,...,6")
    if (length(N) != 1L || is.na(N) || !(N %in% c(2000, 5000)))
      stop("N must be 2000 or 5000")
    SETUP_ID <- as.integer(setup)
    N_SNP <- as.integer(N)
    DESIGN_LABEL <- "primary"
    BETA12_OVERRIDE <- NULL
    BETA21_OVERRIDE <- NULL
    main_single(envir = environment())
  } else if (task == "main") {
    main_suite()
  } else if (task == "main_mirrored") {
    main_mirrored()
  } else if (task == "main_finalize") {
    main_summarize()
    main_focusing_summary()
    main_focusing_plot()
  } else if (task == "setting2_newseed") {
    setting2_suite()
  } else if (task == "ma5") {
    ma5_suite()
  } else if (task == "ma5_one") {
    if (length(theta1) != 1L || length(theta2) != 1L || length(N) != 1L ||
        anyNA(c(theta1, theta2, N))) stop("Supply theta1, theta2, and N")
    THETA1_RUN <- as.numeric(theta1)
    THETA2_RUN <- as.numeric(theta2)
    N_RUN <- as.integer(N)
    ma5_single(envir = environment())
  } else if (task == "ma5_finalize") {
    ma5_summary()
    ma5_plot()
  } else if (task == "ma5_crosscheck") {
    ma5_crosscheck()
  } else if (task == "lhcmr") {
    lhcmr_suite()
  } else if (task == "lhcmr_finalize") {
    lhcmr_summary()
    lhcmr_plot()
  } else if (task == "real_hjade") {
    real_hjade_analysis()
  } else if (task == "real_hjade_plot") {
    out_dir <- file.path(getwd(), "outputs", "real_data", "main")
    real_hjade_plot(envir = environment())
  } else if (task == "real_liye") {
    liye_suite()
  } else if (task == "real_liye_exact") {
    liye_exact()
  } else if (task == "real_liye_proxy") {
    liye_proxy()
  } else if (task == "real_liye_finalize") {
    liye_summary()
  } else if (task == "check_main") {
    main_check()
  } else if (task == "check_ma5") {
    ma5_check()
  } else if (task == "check_lhcmr") {
    lhcmr_check()
  } else {
    stop("Unknown task: ", task, ". See run.R for the available tasks.")
  }
  invisible(TRUE)
}
