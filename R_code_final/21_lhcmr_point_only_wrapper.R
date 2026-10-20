# ============================================================
# LHC-MR point-only wrapper for nStep=2, param="comp"
#
# This reproduces the full-data optimisation stage of lhcMR::lhc_mr()
# and stops immediately before the package's block-jackknife stage.
# It does NOT alter the likelihood or optimisation settings.
# ============================================================

assert_lhcmr_commit <- function(expected_sha, stop_if_diff = TRUE) {
  desc <- utils::packageDescription("lhcMR")
  sha <- desc$RemoteSha
  if (is.null(sha) || !nzchar(sha)) sha <- NA_character_

  if (!is.na(sha) && !identical(sha, expected_sha)) {
    msg <- paste0(
      "Installed lhcMR RemoteSha differs from the validated commit.\n",
      "Installed: ", sha, "\nExpected:  ", expected_sha
    )
    if (stop_if_diff) stop(msg) else warning(msg)
  }
  invisible(sha)
}

lhcmr_point_only_twostep <- function(SP_list, trait.names, M = 1e7,
                                     write_fullres = TRUE,
                                     fullres_path = NULL,
                                     record_start_times = TRUE) {
  if (!requireNamespace("lhcMR", quietly = TRUE)) {
    stop("Package 'lhcMR' is required.")
  }
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.")
  }

  input.df.filtered <- SP_list$input.df_filtered
  SP.matrix <- as.data.frame(SP_list$sp_mat)

  if (ncol(SP.matrix) != 7L) {
    stop("Point-only wrapper is deliberately restricted to nStep=2 (7 pair parameters).")
  }

  required_sp_cols <- c("sp_h2X", "sp_h2Y", "sp_tX", "sp_tY",
                        "sp_axy", "sp_ayx", "sp_iXY")
  if (!all(required_sp_cols %in% names(SP.matrix))) {
    stop("Unexpected SP_list$sp_mat columns for the two-step model.")
  }

  iX <- as.numeric(SP_list$iX)
  iY <- as.numeric(SP_list$iY)
  piX <- as.numeric(SP_list$piX)
  piY <- as.numeric(SP_list$piY)

  nX <- mean(input.df.filtered$N.x)
  nY <- mean(input.df.filtered$N.y)
  m0 <- mean(input.df.filtered$M_LOCAL)
  bX <- input.df.filtered$TSTAT.x / sqrt(nX)
  bY <- input.df.filtered$TSTAT.y / sqrt(nY)
  betXY <- cbind(bX, bY)
  w8s <- input.df.filtered$WEIGHT
  pi1 <- input.df.filtered$PIK
  sig1 <- input.df.filtered$SIGK

  piU <- 0.1
  bn <- 2^7
  bins <- 10
  parscale2 <- rep(1e-1, 7L)

  likelihood <- getFromNamespace("pairTrait_twoStep_likelihood", "lhcMR")

  one_start <- function(ii) {
    theta <- unlist(SP.matrix[ii, required_sp_cols, drop = FALSE], use.names = FALSE)
    t0 <- proc.time()[[3]]

    fit <- tryCatch(
      stats::optim(
        par = theta,
        fn = likelihood,
        betXY = betXY,
        pi1 = pi1,
        sig1 = sig1,
        w8s = w8s,
        M = M,
        m0 = m0,
        nX = nX,
        nY = nY,
        pi_U = piU,
        pi_X = piX,
        pi_Y = piY,
        i_X = iX,
        i_Y = iY,
        bn = bn,
        bins = bins,
        model = "comp",
        method = "Nelder-Mead",
        control = list(maxit = 5e3, parscale = parscale2)
      ),
      error = function(e) e
    )

    elapsed <- proc.time()[[3]] - t0

    if (inherits(fit, "error")) {
      return(data.table::data.table(
        SP = ii, mLL = NA_real_, piX = piX, piY = piY,
        h2X = NA_real_, h2Y = NA_real_, tX = NA_real_, tY = NA_real_,
        axy = NA_real_, ayx = NA_real_, iXY = NA_real_,
        conv = NA_integer_, elapsed_start_sec = elapsed,
        error_message = conditionMessage(fit)
      ))
    }

    p <- fit$par
    data.table::data.table(
      SP = ii,
      mLL = as.numeric(fit$value),
      piX = piX,
      piY = piY,
      h2X = abs(as.numeric(p[1])),
      h2Y = abs(as.numeric(p[2])),
      tX = abs(as.numeric(p[3])),
      tY = as.numeric(p[4]),
      axy = as.numeric(p[5]),
      ayx = as.numeric(p[6]),
      iXY = as.numeric(p[7]),
      conv = as.integer(fit$convergence),
      elapsed_start_sec = elapsed,
      error_message = ""
    )
  }

  t_all <- proc.time()[[3]]
  rows <- lapply(seq_len(nrow(SP.matrix)), one_start)
  full <- data.table::rbindlist(rows, fill = TRUE)
  total_elapsed <- proc.time()[[3]] - t_all

  # Match the package FullRes column ordering for the scientific columns.
  package_cols <- c("SP", "mLL", "piX", "piY", "h2X", "h2Y", "tX", "tY",
                    "axy", "ayx", "iXY", "conv")
  full_package <- as.data.frame(full[, package_cols, with = FALSE])

  if (write_fullres) {
    if (is.null(fullres_path)) {
      fullres_path <- paste0("FullRes_", trait.names[1], "-", trait.names[2], ".csv")
    }
    utils::write.csv(full_package, fullres_path, row.names = FALSE)
  }

  finite_rows <- full[is.finite(mLL)]
  package_best <- if (nrow(finite_rows)) finite_rows[which.min(finite_rows$mLL)] else NULL
  converged <- finite_rows[!is.na(conv) & conv == 0L]
  best_converged <- if (nrow(converged)) converged[which.min(converged$mLL)] else NULL

  list(
    fullres = full,
    fullres_package_columns = full_package,
    package_best = package_best,
    best_converged = best_converged,
    total_pair_point_sec = total_elapsed,
    n_starts = nrow(SP.matrix),
    n_finite = nrow(finite_rows),
    n_converged = nrow(converged),
    n_failed = sum(!is.finite(full$mLL)),
    record_start_times = record_start_times
  )
}

compare_fullres_tables <- function(point_df, official_df, tol = 1e-8) {
  cols <- c("SP", "mLL", "piX", "piY", "h2X", "h2Y", "tX", "tY",
            "axy", "ayx", "iXY", "conv")

  if (!all(cols %in% names(point_df)) || !all(cols %in% names(official_df))) {
    stop("Cannot validate: expected FullRes columns are missing.")
  }

  # Use base-data.frame selection explicitly. point_df/official_df may be
  # data.tables; DT[, cols, drop=FALSE] is not valid data.table syntax.
  x <- as.data.frame(point_df)[, cols, drop = FALSE]
  y <- as.data.frame(official_df)[, cols, drop = FALSE]
  if (nrow(x) != nrow(y)) {
    return(list(pass = FALSE, max_abs_diff = Inf, details = "Different row counts"))
  }

  # Sort by SP because row order is the natural start identity.
  x <- x[order(x$SP), , drop = FALSE]
  y <- y[order(y$SP), , drop = FALSE]

  numeric_cols <- setdiff(cols, "SP")
  diffs <- sapply(numeric_cols, function(nm) {
    xx <- as.numeric(x[[nm]])
    yy <- as.numeric(y[[nm]])
    ok <- is.finite(xx) & is.finite(yy)
    if (!all(is.finite(xx) == is.finite(yy))) return(Inf)
    if (!any(ok)) return(0)
    max(abs(xx[ok] - yy[ok]))
  })

  list(
    pass = all(diffs <= tol),
    max_abs_diff = max(diffs),
    per_column_max_abs_diff = diffs,
    details = paste(names(diffs), format(diffs, digits = 8), sep = "=", collapse = "; ")
  )
}
