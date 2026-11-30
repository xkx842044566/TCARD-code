############################################################
## Shared setup for the R phases (w1 tuning and design construction).
##
## Sourced by 01_tune_w1.R and 02_build_designs.R. Resolves paths relative to
## the repository root so no absolute path appears in any script. The original
## phase12_design_construction.R hardcoded
##   setwd("/Users/kexinxie/Downloads/MaxPro_project/LLM_case_code/")
## in two places, which made it unrunnable anywhere else.
##
## Run from the repository root:  Rscript scripts/01_tune_w1.R
############################################################

REPO_ROOT <- normalizePath(
  if (nzchar(Sys.getenv("TCARD_ROOT"))) Sys.getenv("TCARD_ROOT") else "."
)

CONFIG_PATH <- file.path(REPO_ROOT, "config", "experiment.yaml")
OUT_DIR     <- file.path(REPO_ROOT, "output", "designs")
PILOT_DIR   <- file.path(REPO_ROOT, "output", "pilot")
LIB_PATH    <- file.path(REPO_ROOT, "R", "simulation_functions_0320.R")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(jsonlite)
  library(glmnet)   # required by evaluate_subspace_selection_from_plan_wide
})

if (!file.exists(LIB_PATH)) {
  stop("Cannot find ", LIB_PATH,
       "\nRun from the repository root, or set TCARD_ROOT.")
}
source(LIB_PATH)

## ---- Read the shared config -------------------------------------------
## experiment.yaml is flat two-level YAML. yaml::read_yaml is used when the
## package is present; otherwise a minimal reader handles the same structure,
## so the R side has no hard dependency on the yaml package.

read_experiment_config <- function(path = CONFIG_PATH) {
  if (requireNamespace("yaml", quietly = TRUE)) {
    return(yaml::read_yaml(path))
  }
  lines <- readLines(path, warn = FALSE)
  lines <- sub("#.*$", "", lines)
  lines <- lines[nzchar(trimws(lines))]

  cfg <- list(); section <- NULL
  for (ln in lines) {
    indented <- grepl("^[[:space:]]", ln)
    kv <- trimws(strsplit(ln, ":", fixed = TRUE)[[1]])
    key <- kv[1]
    val <- if (length(kv) > 1) paste(kv[-1], collapse = ":") else ""

    if (!indented) { section <- key; cfg[[section]] <- list(); next }

    val <- trimws(val)
    parsed <- if (grepl("^\\[.*\\]$", val)) {
      as.numeric(strsplit(gsub("[][ ]", "", val), ",")[[1]])
    } else if (grepl("^-?[0-9.]+$", val)) {
      as.numeric(val)
    } else {
      gsub('^"|"$', "", val)
    }
    cfg[[section]][[key]] <- parsed
  }
  cfg
}

CFG <- read_experiment_config()

p <- as.integer(CFG$design$p)   # 15 candidate prompt components
k <- as.integer(CFG$design$k)   # 5 active per run  (NOT 3; see README)
n <- as.integer(CFG$design$n)   # 21 runs per design

stopifnot(p == 15L, k == 5L, n == 21L)

r_bar   <- n * k / p                        # 7
lam_bar <- n * k * (k - 1) / (p * (p - 1))  # 2

## ---- CE control settings, shared across every method ------------------
## NOTE: in the original script the four baseline CE methods (V1, V2, Essq,
## phip) were called with nstart = 1 while CE-phi used nstart = 100. Setting
## CE_EQUAL_RESTARTS = TRUE gives every method the same budget. Leaving it
## FALSE reproduces the submitted designs exactly. See README.
CE_EQUAL_RESTARTS <- FALSE

ce_ctrl <- list(
  nstart           = 100,
  init             = "rep_pair",
  alpha            = 1.0,
  max_pass         = 100,
  max_eval_per_row = NULL,
  improve_tol      = 1e-8,
  seed0            = 777
)

baseline_nstart <- if (CE_EQUAL_RESTARTS) ce_ctrl$nstart else 1L

cat("====================================================================\n")
cat("TCARD PROMPT SCREENING CASE STUDY\n")
cat(sprintf("  p = %d components, k = %d active, n = %d runs\n", p, k, n))
cat(sprintf("  Design space: C(%d,%d) = %d configurations\n", p, k, choose(p, k)))
cat(sprintf("  r_bar = %.4g, lambda_bar = %.4g\n", r_bar, lam_bar))
cat(sprintf("  Baseline CE restarts: %d  (CE-phi: %d)\n",
            baseline_nstart, ce_ctrl$nstart))
cat("====================================================================\n\n")
