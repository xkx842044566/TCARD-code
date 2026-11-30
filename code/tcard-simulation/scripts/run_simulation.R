#!/usr/bin/env Rscript
## =============================================================================
##  scripts/run_simulation.R -- parallel driver
##
##  Usage
##    Rscript scripts/run_simulation.R \
##       --config=config/exp1_main_comparison.R \
##       --outdir=results/exp1 \
##       --workers=32
##
##  Options
##    --config    path to a config file defining CONFIG          (required)
##    --outdir    output directory                               (required)
##    --workers   parallel workers                               (default 1)
##    --seed      overrides CONFIG$seed_base                     (optional)
##    --jobs      comma-separated job_ids to run, e.g. "1,2,7"   (default all)
##    --resume    skip jobs whose output file already exists     (flag)
##    --dry-run   print the job grid and exit                    (flag)
##
##  One RDS per job, plus a manifest recording the grid, the resolved config,
##  the package versions and the git commit. Re-running with --resume completes
##  a partial study; because seeding is addressed by (seed_base, job, rep,
##  stream), a job re-run later is identical to the same job run first time.
## =============================================================================

## Parallel support is optional. A single-worker run needs nothing beyond base R
## and glmnet, which makes the smoke test runnable on a bare installation; the
## future stack is required only when more than one worker is asked for.
HAVE_FUTURE <- all(vapply(c("future", "future.apply", "parallelly"),
                          requireNamespace, logical(1L), quietly = TRUE))

## -----------------------------------------------------------------------------
## Arguments
## -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

arg_get <- function(key, default = NULL) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", key, "="), "", hit[1L])
}
arg_flag <- function(key) any(args == paste0("--", key))

config_path <- arg_get("config")
outdir      <- arg_get("outdir")
workers     <- as.integer(arg_get("workers", "1"))
seed_over   <- arg_get("seed", NA_character_)
jobs_arg    <- arg_get("jobs", NA_character_)
do_resume   <- arg_flag("resume")
do_dry      <- arg_flag("dry-run")

if (is.null(config_path) || is.null(outdir)) {
  stop("--config and --outdir are required. See the header of this file.", call. = FALSE)
}
if (is.na(workers) || workers < 1L) workers <- 1L
## The config path is resolved below, once the package root is known.

## -----------------------------------------------------------------------------
## Locate and load the library
##
## The R/ directory is resolved from this script's own path, so the study runs
## unchanged from any working directory and on any machine. Nothing is hard-coded.
## -----------------------------------------------------------------------------

script_dir <- local({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) normalizePath(dirname(sub("^--file=", "", fa[1L])))
  else normalizePath(getwd())
})

PKG_ROOT <- normalizePath(file.path(script_dir, ".."))

source(file.path(PKG_ROOT, "scripts", "load_library.R"))
load_tcard_library(PKG_ROOT)

## -----------------------------------------------------------------------------
## Resolve the config path
##
## Tried in order: exactly as given (absolute, or relative to the working
## directory), then relative to the package root. The second case is what makes
## `--config=config/exp1_main_comparison.R` work from any directory, not only
## from the package root.
## -----------------------------------------------------------------------------

resolve_config <- function(path, pkg_root) {
  candidates <- unique(c(path, file.path(pkg_root, path),
                         file.path(pkg_root, "config", basename(path))))
  hit <- candidates[file.exists(candidates)]
  if (length(hit)) return(normalizePath(hit[1L]))

  available <- list.files(file.path(pkg_root, "config"), pattern = "\\.R$")
  stop("config not found: ", path, "\n",
       "  looked in:\n",
       paste0("    ", candidates, collapse = "\n"), "\n",
       "  package root: ", pkg_root, "\n",
       if (length(available))
         paste0("  configs available in ", file.path(pkg_root, "config"), ":\n",
                paste0("    ", available, collapse = "\n"), "\n")
       else
         paste0("  no config/ directory found under the package root -- check\n",
                "  that config/ was copied alongside R/ and scripts/\n"),
       call. = FALSE)
}

config_path <- resolve_config(config_path, PKG_ROOT)

## -----------------------------------------------------------------------------
## Config
## -----------------------------------------------------------------------------

CONFIG <- NULL
source(config_path, local = TRUE)
if (is.null(CONFIG)) stop("config did not define CONFIG: ", config_path, call. = FALSE)

## Config entries stored as quote(...) are evaluated here, after the library is
## loaded, so a config file stays a plain declarative list with no load-order
## requirement of its own.
resolve <- function(x) if (is.language(x)) eval(x) else x

methods   <- resolve(CONFIG$methods)
ce_ctrl   <- resolve(CONFIG$ce_ctrl)
diag_ctrl <- resolve(CONFIG$diag_ctrl)
screening <- CONFIG$screening
tuning    <- CONFIG$tuning
if (!is.null(tuning)) tuning <- lapply(tuning, resolve)

seed_base <- if (!is.na(seed_over)) as.integer(seed_over) else CONFIG$seed_base

grid <- do.call(make_scenario_grid, CONFIG$grid)

if (!is.na(jobs_arg)) {
  want <- as.integer(strsplit(jobs_arg, ",")[[1L]])
  grid <- grid[grid$job_id %in% want, , drop = FALSE]
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

job_file <- function(row) {
  file.path(outdir, sprintf("%s_n%dp%dk%d_job%03d.rds",
                            CONFIG$label, row$n, row$p, row$k, row$job_id))
}

if (do_resume) {
  exists_flag <- vapply(seq_len(nrow(grid)),
                        function(i) file.exists(job_file(grid[i, ])), logical(1L))
  log_msg("resume: skipping ", sum(exists_flag), " completed job(s)")
  grid <- grid[!exists_flag, , drop = FALSE]
}

log_msg("config    : ", config_path)
log_msg("label     : ", CONFIG$label)
log_msg("outdir    : ", normalizePath(outdir))
log_msg("jobs      : ", nrow(grid))
log_msg("R per job : ", CONFIG$R)
log_msg("workers   : ", workers)
log_msg("seed_base : ", seed_base)
log_msg("phi scale : ", CONFIG$phi_scaling)

if (do_dry || nrow(grid) == 0L) {
  print(grid)
  quit(save = "no", status = 0L)
}

## -----------------------------------------------------------------------------
## Parallel backend
## -----------------------------------------------------------------------------

## glmnet is needed only by the screening pipeline, so it is loaded only when
## the config asks for it. The main comparison has no downstream screening and
## should not require the package to be installed.
needs_glmnet <- !is.null(screening)

if (workers > 1L && !HAVE_FUTURE) {
  log_msg("the future stack is not installed; falling back to --workers=1")
  log_msg("to run in parallel: install.packages(c('future','future.apply','parallelly'))")
  workers <- 1L
}

if (workers > 1L) {

  ## The default "parallel" setup strategy launches all workers at once and
  ## waits for them to call back. On shared cluster nodes that can stall
  ## indefinitely behind hostname resolution or a firewalled loopback, with no
  ## error and no output. The sequential strategy starts workers one at a time,
  ## is barely slower for a few dozen, and fails loudly instead of hanging.
  options(parallelly.makeNodePSOCK.setup_strategy = "sequential")

  log_msg("starting ", workers, " workers (this is the step that hangs if ",
          "the node cannot connect to itself)")

  cl <- tryCatch(
    parallelly::makeClusterPSOCK(
      workers,
      rscript = file.path(R.home("bin"), "Rscript"),
      connectTimeout = 120,            # give up rather than wait forever
      outfile = ""),                   # let worker startup errors reach the log
    error = function(e) {
      log_msg("FAILED to start workers: ", conditionMessage(e))
      log_msg("re-run with --workers=1 to bypass the cluster entirely")
      quit(save = "no", status = 1L)
    })

  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  log_msg("workers up")

  ## Each worker loads packages and the library once. PKG_ROOT is exported
  ## rather than written into the source call, so no absolute path is baked in,
  ## and workers go through the same guarded loader as the parent.
  parallel::clusterExport(cl, c("PKG_ROOT", "needs_glmnet"), envir = environment())
  parallel::clusterEvalQ(cl, {
    if (needs_glmnet) suppressPackageStartupMessages(library(glmnet))
    source(file.path(PKG_ROOT, "scripts", "load_library.R"))
    load_tcard_library(PKG_ROOT, quiet = TRUE)
    NULL
  })
  log_msg("library loaded on all workers")

  future::plan(future::cluster, workers = cl)
} else {
  if (needs_glmnet) suppressPackageStartupMessages(library(glmnet))
  ## No future::plan here: with one worker the jobs run through plain lapply,
  ## so a missing or misbehaving future stack can never block a diagnostic run.
  log_msg("running sequentially, no cluster")
}
log_msg("backend ready, starting jobs")

## -----------------------------------------------------------------------------
## Run
##
## Worker output does not reach the parent's log: PSOCK workers write to their
## own stderr, and future only relays conditions. Each job therefore appends one
## line to a shared progress file, which is what `tail -f` should follow during a
## background run.
## -----------------------------------------------------------------------------

progress_file <- file.path(outdir, paste0(CONFIG$label, "_progress.log"))
cat(sprintf("# %s  started %s  jobs=%d  workers=%d\n",
            CONFIG$label, format(Sys.time(), "%F %T"), nrow(grid), workers),
    file = progress_file, append = TRUE)

note_progress <- function(...) {
  ## One short line, opened and closed per write, so concurrent appends from
  ## different workers do not interleave within a line.
  cat(paste0(format(Sys.time(), "%F %T"), "  ", paste0(..., collapse = ""), "\n"),
      file = progress_file, append = TRUE)
}

run_job <- function(i) {
  row <- grid[i, ]
  out_path <- job_file(row)
  t0 <- Sys.time()

  note_progress(sprintf("START job %3d  n=%-4d p=%-3d k=%-3d",
                        row$job_id, row$n, row$p, row$k))

  df <- tryCatch(
    run_scenario(
      n = row$n, p = row$p, k = row$k,
      methods = methods, R = CONFIG$R,
      w1 = CONFIG$w1, w2 = CONFIG$w2, phi_scaling = CONFIG$phi_scaling,
      ce_ctrl = ce_ctrl, diag_ctrl = diag_ctrl,
      screening = screening, tuning = tuning,
      job_id = row$job_id, seed_base = seed_base,
      verbose = FALSE),
    error = function(e) {
      note_progress(sprintf("FAIL  job %3d  %s", row$job_id, conditionMessage(e)))
      NULL
    })

  if (is.null(df)) {
    return(data.frame(job_id = row$job_id, n = row$n, p = row$p, k = row$k,
                      status = "failed", file = NA_character_,
                      minutes = NA_real_, stringsAsFactors = FALSE))
  }

  ## Metadata travels with the data: a stray RDS is always self-describing.
  df$job_id <- row$job_id
  df$n_over_p <- row$n_over_p
  df$k_over_p <- row$k_over_p
  saveRDS(df, out_path)

  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  note_progress(sprintf("DONE  job %3d  %6.1f min  %s",
                        row$job_id, mins, basename(out_path)))

  data.frame(job_id = row$job_id, n = row$n, p = row$p, k = row$k,
             status = "ok", file = basename(out_path),
             minutes = mins, stringsAsFactors = FALSE)
}

## With more than one worker, future.seed = TRUE gives every future a proper
## L'Ecuyer stream. The scientific randomness does not depend on it either way:
## run_scenario reseeds from (seed_base, job, rep, stream), so the results are
## identical whether the grid runs on 32 workers or through lapply.
results <- if (workers > 1L) {
  future.apply::future_lapply(seq_len(nrow(grid)), run_job,
                              future.seed = TRUE, future.scheduling = 1)
} else {
  lapply(seq_len(nrow(grid)), run_job)
}
index <- do.call(rbind, results)

## -----------------------------------------------------------------------------
## Manifest
## -----------------------------------------------------------------------------

git_commit <- tryCatch(
  system2("git", c("-C", shQuote(PKG_ROOT), "rev-parse", "HEAD"),
          stdout = TRUE, stderr = FALSE),
  error = function(e) NA_character_, warning = function(w) NA_character_)

manifest <- list(
  label = CONFIG$label,
  config_path = normalizePath(config_path),
  config = CONFIG,
  seed_base = seed_base,
  grid = grid,
  index = index,
  started = format(Sys.time()),
  git_commit = if (length(git_commit)) git_commit[1L] else NA_character_,
  session_info = utils::sessionInfo(),
  package_versions = vapply(
    c("glmnet", "future", "future.apply", "parallelly"),
    function(p) tryCatch(as.character(utils::packageVersion(p)),
                         error = function(e) NA_character_),
    character(1L))
)

saveRDS(manifest, file.path(outdir, paste0(CONFIG$label, "_manifest.rds")))
utils::write.csv(index, file.path(outdir, paste0(CONFIG$label, "_index.csv")),
                 row.names = FALSE)

log_msg("done: ", sum(index$status == "ok"), " ok, ",
        sum(index$status == "failed"), " failed")
log_msg("outputs in ", normalizePath(outdir))
