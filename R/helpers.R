# Common filesystem utilities for simulation and GWAS workflows.

code_checksum <- function(filename) {
  stopifnot(is.character(filename), length(filename) == 1L,
            identical(basename(filename), filename))
  path <- file.path(.project_dir, filename)
  if (!file.exists(path)) stop("Missing source file: ", path)
  unname(as.character(tools::md5sum(path)))
}
