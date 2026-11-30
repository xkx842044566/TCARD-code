#!/usr/bin/env Rscript
## =============================================================================
##  scripts/inventory_archive.R -- what does an archived result directory
##  actually contain?
##
##  Usage
##    Rscript scripts/inventory_archive.R --dir=/path/to/Simulation/result
##
##  Parses the legacy file names
##      CE_modelfree_manual_<date>_<time>_n<n>p<p>k<k>_w1type_<type>_w1_<w1>_job<id>.rds
##  and reports the grid that was really run, which cells are missing relative to
##  the full factorial, and the replication count and method set inside each file.
##
##  Written because the driver that produced the archive is not necessarily the
##  driver you still have on disk: the file names are the only surviving record
##  of the grid that was actually executed.
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg_get <- function(k, d = NULL) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", k, "="), "", h[1L])
}

dir_path <- arg_get("dir")
read_files <- !identical(arg_get("names-only", "0"), "1")
if (is.null(dir_path) || !dir.exists(dir_path)) {
  stop("--dir must point at a directory of result RDS files", call. = FALSE)
}

files <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE, recursive = FALSE)
files <- files[!grepl("manifest|job_index", basename(files))]
if (!length(files)) stop("no .rds files in ", dir_path, call. = FALSE)

## ---- parse the file names ---------------------------------------------------
parse_one <- function(path) {
  fn <- tools::file_path_sans_ext(basename(path))
  npk <- regmatches(fn, regexec("_n(\\d+)p(\\d+)k(\\d+)", fn))[[1L]]
  wt  <- regmatches(fn, regexec("_w1type_([A-Za-z]+)", fn))[[1L]]
  w1  <- regmatches(fn, regexec("_w1_(-?[0-9.]+(?:e[-+]?\\d+)?)_", fn))[[1L]]
  job <- regmatches(fn, regexec("_job(\\d+)$", fn))[[1L]]
  stamp <- regmatches(fn, regexec("(\\d{8}_\\d{6})", fn))[[1L]]

  data.frame(
    file = basename(path),
    stamp = if (length(stamp) > 1L) stamp[2L] else NA_character_,
    job = if (length(job) > 1L) as.integer(job[2L]) else NA_integer_,
    n = if (length(npk) > 3L) as.integer(npk[2L]) else NA_integer_,
    p = if (length(npk) > 3L) as.integer(npk[3L]) else NA_integer_,
    k = if (length(npk) > 3L) as.integer(npk[4L]) else NA_integer_,
    w1type = if (length(wt) > 1L) wt[2L] else NA_character_,
    w1 = if (length(w1) > 1L) as.numeric(w1[2L]) else NA_real_,
    size_kb = round(file.size(path) / 1024),
    mtime = format(file.mtime(path), "%Y-%m-%d %H:%M"),
    stringsAsFactors = FALSE)
}

inv <- do.call(rbind, lapply(files, parse_one))
inv$n_over_p <- inv$n / inv$p
inv$k_over_p <- inv$k / inv$p
inv <- inv[order(inv$p, inv$n, inv$k, inv$w1type), ]

cat("\n=== files ===\n")
cat("directory : ", normalizePath(dir_path), "\n", sep = "")
cat("files     : ", nrow(inv), "\n", sep = "")
cat("timestamps: ", paste(unique(stats::na.omit(inv$stamp)), collapse = ", "), "\n", sep = "")
cat("job ids   : ", min(inv$job, na.rm = TRUE), " to ", max(inv$job, na.rm = TRUE),
    "  (", length(unique(inv$job)), " distinct)\n", sep = "")

## ---- the grid that was actually run -----------------------------------------
cat("\n=== realised grid ===\n")
cat("p        : ", paste(sort(unique(inv$p)), collapse = ", "), "\n", sep = "")
cat("n/p      : ", paste(sort(unique(round(inv$n_over_p, 4))), collapse = ", "), "\n", sep = "")
cat("w1 types : ", paste(sort(unique(stats::na.omit(inv$w1type))), collapse = ", "), "\n", sep = "")

cat("\nk by p (with k/p):\n")
for (pp in sort(unique(inv$p))) {
  ks <- sort(unique(inv$k[inv$p == pp]))
  cat(sprintf("  p = %-4d  k = %-22s  k/p = %s\n", pp,
              paste(ks, collapse = ", "),
              paste(sprintf("%.3g", ks / pp), collapse = ", ")))
  half <- pp / 2 - 1
  if (half %in% ks) {
    cat(sprintf("            top level is k = p/2 - 1 = %d, not floor(0.5 p) = %d\n",
                half, floor(0.5 * pp)))
  }
}

## ---- completeness -----------------------------------------------------------
cat("\n=== completeness ===\n")
full <- expand.grid(p = sort(unique(inv$p)),
                    n_over_p = sort(unique(round(inv$n_over_p, 4))),
                    k = sort(unique(inv$k)),
                    w1type = sort(unique(stats::na.omit(inv$w1type))),
                    stringsAsFactors = FALSE)
## keep only k values that were used at that p
full <- full[mapply(function(pp, kk) kk %in% inv$k[inv$p == pp], full$p, full$k), ]
full$n <- round(full$n_over_p * full$p)

have <- paste(inv$n, inv$p, inv$k, inv$w1type)
want <- paste(full$n, full$p, full$k, full$w1type)
missing <- full[!(want %in% have), ]

cat("cells expected from the observed factor levels: ", nrow(full), "\n", sep = "")
cat("cells present                                : ", sum(want %in% have), "\n", sep = "")
if (nrow(missing)) {
  cat("MISSING (", nrow(missing), "):\n", sep = "")
  print(missing[order(missing$p, missing$n, missing$k), c("p", "n", "k", "w1type")],
        row.names = FALSE)
} else {
  cat("no missing cells\n")
}

## ---- the theory weight, checked against Theorem 3 ---------------------------
th <- inv[!is.na(inv$w1type) & inv$w1type == "theory", ]
if (nrow(th)) {
  cat("\n=== w1 in the 'theory' arm ===\n")
  th$expected <- (th$p - 4 * th$k + 3) / (2 * (th$p - 1))
  th$match <- abs(th$w1 - th$expected) < 1e-4
  cat("matches (p - 4k + 3) / (2(p - 1)): ", sum(th$match), " of ", nrow(th), "\n", sep = "")

  neg <- unique(th[th$w1 < 0, c("p", "k", "w1")])
  if (nrow(neg)) {
    cat("\nNEGATIVE w1 (these have p < 4k - 3, so UE(s^2) rewards replication\n",
        "dispersion and Phi_BCD is no longer a penalty on both components):\n", sep = "")
    print(neg, row.names = FALSE)
  }
}

## ---- inside the files -------------------------------------------------------
if (read_files) {
  cat("\n=== file contents (first file per p) ===\n")
  for (pp in sort(unique(inv$p))) {
    f <- file.path(dir_path, inv$file[inv$p == pp][1L])
    d <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(d)) { cat("  ", basename(f), ": unreadable\n", sep = ""); next }
    if (is.list(d) && !is.data.frame(d) && !is.null(d$df)) d <- d$df

    cat("  ", basename(f), "\n", sep = "")
    cat("    rows        : ", nrow(d), "\n", sep = "")
    cat("    replications: ",
        if ("rep" %in% names(d)) length(unique(d$rep)) else NA, "\n", sep = "")
    cat("    methods     : ",
        if ("method" %in% names(d)) paste(sort(unique(d$method)), collapse = ", ") else NA,
        "\n", sep = "")
    cat("    columns     : ", ncol(d), "\n", sep = "")
    has_design <- any(grepl("^X$|design", names(d)))
    cat("    stores designs: ", if (has_design) "yes" else "no (metrics only)", "\n", sep = "")
  }
}

cat("\n")
invisible(utils::write.csv(inv, file.path(dir_path, "archive_inventory.csv"),
                           row.names = FALSE))
cat("inventory written to ", file.path(dir_path, "archive_inventory.csv"), "\n\n", sep = "")
