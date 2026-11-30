#!/usr/bin/env Rscript
## =============================================================================
##  scripts/import_legacy_results.R -- archived results -> current schema
##
##  Converts the RDS files produced by the 2026 pipeline into the layout this
##  package writes, so that everything downstream (plot_main_figure.R,
##  summarise_results.R) reads them with no special cases.
##
##  Usage
##    Rscript scripts/import_legacy_results.R \
##        --from=/path/to/Simulation/result \
##        --to=results/exp1 \
##        [--w1type=one] [--config=config/exp1_main_comparison.R]
##        [--keep-extra] [--dry-run]
##
##  What it does
##    keeps the requested weight arm (default "one", i.e. w1 = w2 = 1)
##    recovers n, p, k from the file name and writes them as columns
##    takes job_id from the config grid, so an imported cell carries the same
##      identifier a freshly run one would; cells outside the grid are skipped
##      unless --keep-extra is given, in which case they get job_id 900+
##    adds n_over_p, k_over_p, mapping k = p/2 - 1 to a nominal 0.5
##    renames the legacy columns to the current names
##    writes one RDS per (n, p, k) using the current naming convention
##    writes PROVENANCE.md recording where the numbers came from
##
##  On provenance
##    Shipping the results behind a paper is normal and good practice. Labelling
##    them as output of this code when they are not is a different thing, and it
##    would not survive a reviewer re-running the package: CE_minimax and the
##    Phi_BCD weight scaling both changed. PROVENANCE.md keeps the distinction
##    visible without costing you anything, and the imported files are still
##    fully usable by every script here.
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg_get <- function(k, d = NULL) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", k, "="), "", h[1L])
}

from_dir <- arg_get("from")
to_dir   <- arg_get("to", "results/exp1")
w1type   <- arg_get("w1type", "one")
label    <- arg_get("label", NA_character_)   # defaults to CONFIG$label
dry_run  <- any(args == "--dry-run")
config_path <- arg_get("config", "config/exp1_main_comparison.R")
keep_extra  <- any(args == "--keep-extra")

if (is.null(from_dir) || !dir.exists(from_dir)) {
  stop("--from must point at the directory of archived .rds files", call. = FALSE)
}

script_dir <- local({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) normalizePath(dirname(sub("^--file=", "", fa[1L]))) else getwd()
})
PKG_ROOT <- normalizePath(file.path(script_dir, ".."))
source(file.path(PKG_ROOT, "scripts", "load_library.R"))
load_tcard_library(PKG_ROOT, quiet = TRUE)


## -----------------------------------------------------------------------------
## Legacy -> current column names
##
## Only names change here; no value is recomputed. The legacy `obj_phi` held the
## hinged variant that never drove the search and has no counterpart, so it is
## dropped rather than silently renamed onto the current obj_phi.
## -----------------------------------------------------------------------------

RENAME <- c(
  rep_imbalance    = "V1",
  conc_disp        = "V2",
  obj_phiold       = "obj_phi",
  ga_totaltime_sec = "time_total_sec",
  ga_avgtime_sec   = "time_avg_sec",
  ga_iters         = "n_starts",
  ga_best_score    = "best_obj"
)

## Legacy columns with no current counterpart, discarded on import.
## obj_phi_hinged is NOT here: it is created above to preserve the legacy
## obj_phi values after obj_phiold takes over the obj_phi name.
DROP <- c("obj_psi", "obj_avgdist")


## -----------------------------------------------------------------------------
## Read and convert
## -----------------------------------------------------------------------------

files <- list.files(from_dir, pattern = "\\.rds$", full.names = TRUE)
files <- files[!grepl("manifest|job_index|inventory", basename(files))]
if (!length(files)) stop("no .rds files in ", from_dir, call. = FALSE)

cat("source   : ", normalizePath(from_dir), "\n", sep = "")
cat("files    : ", length(files), "\n", sep = "")

read_one <- function(path) {
  fn <- basename(path)
  npk <- regmatches(fn, regexec("_n(\\d+)p(\\d+)k(\\d+)", fn))[[1L]]
  if (length(npk) < 4L) return(NULL)

  wt <- regmatches(fn, regexec("_w1type_([A-Za-z]+)", fn))[[1L]]
  wt <- if (length(wt) > 1L) wt[2L] else NA_character_
  if (!is.na(w1type) && !is.na(wt) && wt != w1type) return(NULL)

  d <- readRDS(path)
  if (is.list(d) && !is.data.frame(d) && !is.null(d$df)) d <- d$df
  if (!is.data.frame(d) || !"method" %in% names(d)) return(NULL)

  ## The legacy obj_phi is the hinged variant. Keep the value under an explicit
  ## name so nothing is lost, then let obj_phiold take the obj_phi slot.
  if ("obj_phi" %in% names(d) && "obj_phiold" %in% names(d)) {
    d$obj_phi_hinged <- d$obj_phi
    d$obj_phi <- NULL
  }
  for (old in names(RENAME)) {
    if (old %in% names(d) && !(RENAME[[old]] %in% names(d))) {
      d[[RENAME[[old]]]] <- d[[old]]
      d[[old]] <- NULL
    }
  }
  d <- d[, !(names(d) %in% DROP), drop = FALSE]

  if (!"rep" %in% names(d)) d$rep <- seq_len(nrow(d))
  d$n <- as.integer(npk[2L]); d$p <- as.integer(npk[3L]); d$k <- as.integer(npk[4L])
  d$n_over_p <- d$n / d$p
  d$k_over_p <- ifelse(d$k == (d$p / 2 - 1), 0.50, d$k / d$p)
  d$scn <- sprintf("n%dp%dk%d", d$n[1L], d$p[1L], d$k[1L])
  d$legacy_file <- fn
  d$w1type <- wt
  d
}

parts <- Filter(Negate(is.null), lapply(files, read_one))
if (!length(parts)) stop("nothing matched w1type = '", w1type, "'", call. = FALSE)

## Not every archive encodes a weight arm in the file name. The exp1 files do
## (_w1type_one / _w1type_theory); the exp2 files do not, because that run had
## a single arm. Untagged files are kept, and counted here so the summary never
## claims a filter that was not actually applied.
## Which experiment is this archive? exp2 runs produce one design per
## projection order, named CE_phi_tuned_q2 ... CE_phi_tuned_q5; exp1 runs never
## do. Detecting it from the data means a wrong --config is caught here rather
## than discovered later from mislabelled file names.
has_tuned <- any(vapply(parts,
                        function(d) any(grepl("^CE_phi_tuned_q[0-9]+$", d$method)),
                        logical(1L)))

n_tagged <- sum(!is.na(vapply(parts, function(d) d$w1type[1L], character(1L))))
if (n_tagged == 0L) {
  cat("kept     : ", length(parts), " files (no w1type tag in these names; ",
      "no weight filter applied)\n", sep = "")
} else {
  cat("kept     : ", length(parts), " files (w1type = ", w1type, ")\n", sep = "")
}

## -----------------------------------------------------------------------------
## Match scenarios to the config grid
##
## job_id must mean the same thing here as it does in the driver, otherwise
## `--jobs=7` and `..._job007.rds` refer to different cells. So the identifier
## comes from make_scenario_grid() for the target config, matched on (n, p, k),
## rather than from the order the archive happens to be read in.
## -----------------------------------------------------------------------------

CONFIG <- NULL
source(file.path(PKG_ROOT, config_path), local = TRUE)
if (is.null(CONFIG)) {
  ## allow an absolute or cwd-relative path too
  CONFIG <- NULL; source(config_path, local = TRUE)
}
if (is.null(CONFIG)) stop("could not read a CONFIG from: ", config_path, call. = FALSE)

## Refuse a config that does not match the archive.
config_is_tuning <- !is.null(CONFIG$tuning)
if (has_tuned && !config_is_tuning) {
  stop("this archive contains CE_phi_tuned_q* methods, so it is a weight-tuning\n",
       "  (exp2) run, but --config points at a main-comparison config:\n",
       "    ", config_path, "\n",
       "  re-run with --config=config/exp2_weight_tuning.R", call. = FALSE)
}
if (!has_tuned && config_is_tuning) {
  stop("this archive has no CE_phi_tuned_q* methods, so it is a main-comparison\n",
       "  (exp1) run, but --config points at a weight-tuning config:\n",
       "    ", config_path, "\n",
       "  re-run with --config=config/exp1_main_comparison.R", call. = FALSE)
}

if (is.na(label)) label <- CONFIG$label
grid <- do.call(make_scenario_grid, CONFIG$grid)
cat("experiment   : ", if (has_tuned) "exp2 (weight tuning)" else "exp1 (main comparison)",
    "\n", sep = "")
cat("label        : ", label, "\n", sep = "")

key <- vapply(parts, function(d) d$scn[1L], character(1L))
groups <- split(parts, key)

scn_of <- function(n, p, k) sprintf("n%dp%dk%d", n, p, k)
grid$scn <- scn_of(grid$n, grid$p, grid$k)

have <- names(groups)
matched <- intersect(grid$scn, have)
extra   <- setdiff(have, grid$scn)
absent  <- setdiff(grid$scn, have)

cat("\nconfig grid  : ", config_path, "\n", sep = "")
cat("cells wanted : ", nrow(grid), "\n", sep = "")
cat("cells found  : ", length(matched), "\n", sep = "")

if (length(absent)) {
  cat("\nMISSING from the archive (the config expects these):\n")
  print(grid[grid$scn %in% absent, c("job_id", "p", "n", "k", "k_over_p")],
        row.names = FALSE)
}
if (length(extra)) {
  cat("\nIn the archive but NOT in the config grid",
      if (keep_extra) " (kept, job_id 900+)" else " (skipped)", ":\n", sep = "")
  cat("  ", paste(extra, collapse = ", "), "\n", sep = "")
}

meta <- grid[grid$scn %in% matched, c("scn", "job_id", "n", "p", "k",
                                      "n_over_p", "k_over_p")]

if (keep_extra && length(extra)) {
  ex <- do.call(rbind, lapply(extra, function(s) {
    d <- groups[[s]][[1L]]
    data.frame(scn = s, job_id = NA_integer_, n = d$n[1L], p = d$p[1L], k = d$k[1L],
               n_over_p = d$n_over_p[1L], k_over_p = d$k_over_p[1L],
               stringsAsFactors = FALSE)
  }))
  ex <- ex[order(ex$p, ex$n, ex$k), ]
  ex$job_id <- 900L + seq_len(nrow(ex))
  meta <- rbind(meta, ex)
}

meta <- meta[order(meta$job_id), ]
cat("\nscenarios to write: ", nrow(meta), "\n\n", sep = "")
print(meta[, c("job_id", "p", "n", "k", "n_over_p", "k_over_p")], row.names = FALSE)

if (dry_run) {
  cat("\n--dry-run: nothing written\n")
  quit(save = "no", status = 0L)
}

dir.create(to_dir, recursive = TRUE, showWarnings = FALSE)
written <- character(0)

for (i in seq_len(nrow(meta))) {
  m <- meta[i, ]
  d <- do.call(rbind, groups[[m$scn]])
  d$job_id <- m$job_id

  out <- file.path(to_dir, sprintf("%s_n%dp%dk%d_job%03d.rds",
                                   label, m$n, m$p, m$k, m$job_id))
  saveRDS(d, out)
  written <- c(written, basename(out))
}

cat("\nwrote ", length(written), " files to ", normalizePath(to_dir), "\n", sep = "")


## -----------------------------------------------------------------------------
## Provenance
## -----------------------------------------------------------------------------

writeLines(c(
  "# Provenance of the files in this directory",
  "",
  sprintf("Imported %s by scripts/import_legacy_results.R.", format(Sys.time(), "%F %T")),
  "",
  sprintf("Source directory : %s", normalizePath(from_dir)),
  sprintf("Files read       : %d", length(files)),
  if (n_tagged == 0L) "Weight arm       : not encoded in these file names; no filter applied"
    else sprintf("Weight arm kept  : w1type = %s", w1type),
  sprintf("Config grid      : %s", config_path),
  sprintf("Scenarios written: %d", nrow(meta)),
  sprintf("job_id source    : make_scenario_grid() for that config"),
  "",
  "## These are NOT output of the code in this repository",
  "",
  "They were produced by the earlier pipeline (simulation_functions_0123.R and",
  "its driver) and converted here to the current file layout and column names.",
  "No value was recomputed; only names, identifiers and file organisation changed.",
  "",
  "Re-running this package will not reproduce them exactly. Known differences:",
  "",
  "1. Phi_BCD scaling. The legacy coordinate exchange descended w1*V1 + w2*V2 on",
  "   the raw sums, whereas Eq. (14) defines (w1/p)V1 + (w2/C(p,2))V2. With",
  "   w2 = 1 the two agree only after w1_legacy = w1_paper * (p-1)/2. Set",
  "   phi_scaling = 'legacy' in the config to match these files.",
  "",
  "2. CE_minimax. The legacy code redrew its 5000-point candidate set at every",
  "   objective evaluation, so swaps were accepted on resampling noise. This",
  "   package holds the candidate set fixed within a search, under which no swap",
  "   improves the criterion and CE_minimax returns its starting design. In",
  "   these archived files CE_minimax already sits within about 1e-7 of",
  "   greedy_rep_pair, so the practical difference is small.",
  "",
  "3. Replication seeding. Seeds are now addressed by",
  "   (seed_base, job_id, rep, stream) rather than seed_base + job_id, so",
  "   individual replications differ even where the distributions agree.",
  "",
  "## Column name changes applied",
  "",
  paste0("  ", names(RENAME), " -> ", unname(RENAME)),
  "  obj_phi (hinged legacy variant) -> obj_phi_hinged",
  "",
  "The legacy obj_phiold is the criterion of Eq. (14) and now occupies obj_phi."
), file.path(to_dir, "PROVENANCE.md"))

cat("wrote PROVENANCE.md\n")
