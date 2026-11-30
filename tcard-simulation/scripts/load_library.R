## =============================================================================
##  scripts/load_library.R -- the one way to load the TCARD library
##
##  Every entry point sources this file by explicit path and then calls
##  load_tcard_library(). No entry point globs R/ itself.
##
##  Why this exists. The library files are named 00_utils.R through 08_scenario.R
##  and are sourced in that order. An earlier version simply sourced every .R
##  file in R/. That is fragile in a way that fails badly rather than loudly: if
##  a script that itself loads the library is copied into R/ -- easy to do while
##  reorganising -- the loader sources it, it re-sources the directory, and the
##  recursion consumes the C stack. R then reports
##
##      Error: C stack usage 7976660 is too close to the limit
##
##  with no other output, because the crash happens before anything prints.
##
##  The fix is to load only files matching the library's numeric prefix, and to
##  say plainly what else is sitting in R/ so a stray file is noticed rather
##  than silently ignored.
## =============================================================================

LIBRARY_PATTERN <- "^[0-9]{2}_.*\\.R$"

## The expected file set. Checked so that a missing or renamed module is an
## error at load time rather than a "could not find function" much later.
LIBRARY_FILES <- c(
  "00_utils.R", "01_structure.R", "02_criteria.R", "03_construction.R",
  "04_coordinate_exchange.R", "05_diagnostics.R", "06_screening.R",
  "07_weight_tuning.R", "08_scenario.R"
)

#' Source the library into the global environment
#'
#' @param pkg_root package root, the directory containing R/ and scripts/.
#' @param strict when TRUE, stop if the file set is not exactly LIBRARY_FILES.
#' @return invisibly, the paths that were sourced.
load_tcard_library <- function(pkg_root, strict = TRUE, quiet = FALSE) {

  r_dir <- file.path(pkg_root, "R")
  if (!dir.exists(r_dir)) {
    stop("no R/ directory under: ", pkg_root, "\n",
         "  load_tcard_library() expects the package root, not scripts/ or tests/.",
         call. = FALSE)
  }

  all_R <- list.files(r_dir, pattern = "\\.R$")
  keep <- all_R[grepl(LIBRARY_PATTERN, all_R)]
  extra <- setdiff(all_R, keep)

  ## A stray file in R/ is almost always a mistake, and the mistake that hurts
  ## is a script that re-loads the library. Name it rather than skip it quietly.
  if (length(extra) && !quiet) {
    message("NOTE: ignoring ", length(extra), " file(s) in R/ that are not library ",
            "modules:\n  ", paste(extra, collapse = "\n  "),
            "\n  Library modules match ", LIBRARY_PATTERN,
            ". Move anything else out of R/.")
  }

  missing <- setdiff(LIBRARY_FILES, keep)
  if (length(missing)) {
    stop("R/ is missing library module(s): ", paste(missing, collapse = ", "),
         "\n  found: ", paste(keep, collapse = ", "), call. = FALSE)
  }

  unexpected <- setdiff(keep, LIBRARY_FILES)
  if (length(unexpected)) {
    msg <- paste0("R/ contains numbered file(s) not in the expected set: ",
                  paste(unexpected, collapse = ", "))
    if (strict) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }

  paths <- file.path(r_dir, sort(keep))
  for (f in paths) source(f)

  if (!quiet) message("loaded ", length(paths), " library modules from ", r_dir)
  invisible(paths)
}

#' Resolve the package root from the path of the script being run
#'
#' Returns the parent of the directory holding the script, which is the package
#' root for anything in scripts/ or tests/. Falls back to the working directory
#' when the script path is not available, as in an interactive session.
tcard_pkg_root <- function() {
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(fa)) return(normalizePath(getwd()))
  normalizePath(file.path(dirname(sub("^--file=", "", fa[1L])), ".."))
}
