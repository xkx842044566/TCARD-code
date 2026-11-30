#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## Which packages are missing, and what do they block?
##
##   Rscript scripts/check_packages.R
##
## Nothing here is needed by the library in R/ itself, which is base R only.
## The dependencies belong to the driver, the screening pipeline and the plots,
## so a missing one blocks a specific stage rather than everything.
## ---------------------------------------------------------------------------

needs <- list(
  glmnet       = "exp2 only (screening). exp1 and the figure do not need it.",
  future       = "parallel driver. --workers=1 runs without it.",
  future.apply = "parallel driver. --workers=1 runs without it.",
  parallelly   = "parallel driver. --workers=1 runs without it.",
  ggplot2      = "figures. Required.",
  ggh4x        = "panel figures. Required.",
  dplyr        = "figures and summarise_results.R. Required.",
  tidyr        = "figures and summarise_results.R. Required.",
  tibble       = "summarise_results.R only.",
  patchwork    = "figures: stacks the k/p rows. Falls back to a multi-page PDF."
)

have <- vapply(names(needs), requireNamespace, logical(1L), quietly = TRUE)

cat("\n")
for (p in names(needs)) {
  cat(sprintf("  %-13s %-9s %s\n", p, if (have[[p]]) "ok" else "MISSING", needs[[p]]))
}

missing <- names(needs)[!have]
cat("\n")
if (!length(missing)) {
  cat("all packages present\n\n")
} else {
  cat("install the missing ones with:\n\n")
  cat("  Rscript -e 'install.packages(c(",
      paste0('"', missing, '"', collapse = ", "),
      "), repos=\"https://cloud.r-project.org\")'\n\n", sep = "")
}
