############################################################
## Phase 2: Construct every competing design at (n, p, k) = (21, 15, 5)
##
## Input:  output/designs/tune_w1_result.rds  (from 01_tune_w1.R)
##         output/designs/screen_plan.rds
## Output: output/designs/design_<name>.csv   (one per method)
##         output/designs/design_diagnostics.csv
##         output/designs/designs.json        (frozen, commit this)
##
## Freezing designs.json means Phases 3 to 5 are reproducible without
## re-running the CE search, which is the expensive and stochastic step.
##
## Run from the repository root:
##   Rscript scripts/02_build_designs.R
############################################################

source("scripts/_setup.R")

tune_path <- file.path(OUT_DIR, "tune_w1_result.rds")
plan_path <- file.path(OUT_DIR, "screen_plan.rds")
if (!file.exists(tune_path)) {
  stop("Missing ", tune_path, "\nRun scripts/01_tune_w1.R first.")
}
tune_res    <- readRDS(tune_path)
screen_plan <- readRDS(plan_path)

q_levels <- c(3L, 4L, 5L)

designs   <- list()
diag_list <- list()

## Build, validate, evaluate, store.
register_design <- function(name, X) {
  X <- as.matrix(X)
  storage.mode(X) <- "integer"

  stopifnot(nrow(X) == n, ncol(X) == p)
  if (!all(rowSums(X) == k)) {
    stop(sprintf("[%s] violates the cardinality constraint: row sums %s",
                 name, paste(sort(unique(rowSums(X))), collapse = ", ")))
  }

  designs[[name]]   <<- X
  d   <- evaluate_design(X, k, w1 = 1, w2 = 1)
  scr <- evaluate_subspace_selection_from_plan_wide(X, screen_plan, mse_mode = "both")
  diag_list[[name]] <<- c(method = name, d, unlist(scr))

  r      <- colSums(X)
  Lam    <- crossprod(X); diag(Lam) <- 0
  upper  <- Lam[upper.tri(Lam)]
  cat(sprintf("  [%-18s] V1 = %6.2f   V2 = %6.2f   obj_phi = %.4g\n",
              name, sum((r - r_bar)^2), sum((upper - lam_bar)^2), d["obj_phi"]))
}

cat("---- Constructing designs ----\n\n")

## ---- 1. CE-Phi_BCD, default weights (w1 = w2 = 1) ----------------------
register_design("CE_phi_default", multi_start_coordinate_exchange_OC(
  n, p, k, OC = "phi",
  nstart = ce_ctrl$nstart, w1 = 1, w2 = 1,
  init = ce_ctrl$init, alpha = ce_ctrl$alpha,
  max_pass = ce_ctrl$max_pass,
  max_eval_per_row = ce_ctrl$max_eval_per_row,
  improve_tol = ce_ctrl$improve_tol,
  seed0 = 5001
))

## ---- 2. CE-Phi_BCD, tuned w1*(q) for q in {3, 4, 5} --------------------
## Reuses the design already built during tuning when available, so the
## committed design is exactly the one whose F1 score selected w1*.
for (q in q_levels) {
  qk      <- as.character(q)
  w1_star <- tune_res$best_w1_by_q[qk]
  X_tuned <- tune_res$best_X_by_q[[qk]]

  if (is.null(X_tuned)) {
    X_tuned <- multi_start_coordinate_exchange_OC(
      n, p, k, OC = "phi",
      nstart = ce_ctrl$nstart, w1 = w1_star, w2 = 1,
      init = ce_ctrl$init, alpha = ce_ctrl$alpha,
      max_pass = ce_ctrl$max_pass,
      max_eval_per_row = ce_ctrl$max_eval_per_row,
      improve_tol = ce_ctrl$improve_tol,
      seed0 = 2001
    )
  }
  register_design(paste0("CE_phi_tuned_", qk), X_tuned)
}

## ---- 3 to 6. Single-component and geometric criteria -------------------
## baseline_nstart is 1 by default, reproducing the submitted designs.
## Set CE_EQUAL_RESTARTS <- TRUE in _setup.R to give these the same
## 100-restart budget as CE-phi. See README, "Restart asymmetry".

register_design("CE_V1", multi_start_coordinate_exchange_OC(
  n, p, k, OC = "V1",
  nstart = baseline_nstart,
  init = ce_ctrl$init, alpha = ce_ctrl$alpha,
  max_pass = ce_ctrl$max_pass,
  max_eval_per_row = ce_ctrl$max_eval_per_row,
  improve_tol = ce_ctrl$improve_tol,
  seed0 = 30001
))

register_design("CE_V2", multi_start_coordinate_exchange_OC(
  n, p, k, OC = "V2",
  nstart = baseline_nstart,
  init = ce_ctrl$init, alpha = ce_ctrl$alpha,
  max_pass = ce_ctrl$max_pass,
  max_eval_per_row = ce_ctrl$max_eval_per_row,
  improve_tol = ce_ctrl$improve_tol,
  seed0 = 4001
))

## CE-UE(s^2) additionally caps max_pass at 10 and candidate swaps at 100
## per row, because evaluating Essq has no O(k) incremental update.
register_design("CE_Essq", multi_start_coordinate_exchange_OC(
  n, p, k, OC = "Essq",
  nstart = baseline_nstart,
  init = ce_ctrl$init, alpha = ce_ctrl$alpha,
  max_pass = min(ce_ctrl$max_pass, 10),
  max_eval_per_row = 100,
  improve_tol = ce_ctrl$improve_tol,
  seed0 = 50001
))

register_design("CE_phip", multi_start_coordinate_exchange_OC(
  n, p, k, OC = "phip",
  nstart = baseline_nstart,
  init = ce_ctrl$init, alpha = ce_ctrl$alpha,
  max_pass = ce_ctrl$max_pass,
  max_eval_per_row = ce_ctrl$max_eval_per_row,
  improve_tol = ce_ctrl$improve_tol,
  seed0 = 60001
))

## ---- 7. greedy-rep-pair ------------------------------------------------
set.seed(70001)
register_design("greedy_rep_pair", gen_greedy_rep_pair(n, p, k, alpha = 1.0))

## ---- 8. Random TCARD ---------------------------------------------------
set.seed(80001)
register_design("random", gen_random_tcard(n, p, k))

## ---- 9. Exact BIBD (15, 21, 7, 5, 2) -----------------------------------
## This design exists only because (n, p, k) = (21, 15, 5) satisfies both
## divisibility conditions: p*r = n*k (105) and lambda*(p-1) = r*(k-1) (28).
## It attains V1 = V2 = 0 and is the exact-balance reference for the
## BIBD-to-TCARD bridge. Not currently reported in the paper; see README.
if (requireNamespace("ibd", quietly = TRUE)) {
  BIBD <- ibd::bibd(v = p, b = n, r = 7, k = k, lambda = 2, ntrial = 10)
  register_design("BIBD", t(BIBD$N))
} else {
  warning("Package 'ibd' not installed; skipping the BIBD reference design.")
}

## ---- Persist -----------------------------------------------------------

for (name in names(designs)) {
  X  <- designs[[name]]
  df <- as.data.frame(X)
  names(df) <- paste0("C", seq_len(p))
  write.csv(df, file.path(OUT_DIR, sprintf("design_%s.csv", name)), row.names = FALSE)
}

diag_df <- do.call(rbind, lapply(diag_list, function(x) as.data.frame(t(x), stringsAsFactors = FALSE)))
write.csv(diag_df, file.path(OUT_DIR, "design_diagnostics.csv"), row.names = FALSE)

jsonlite::write_json(
  list(
    meta = list(n = n, p = p, k = k,
                r_bar = r_bar, lambda_bar = lam_bar,
                ce_equal_restarts = CE_EQUAL_RESTARTS,
                baseline_nstart = baseline_nstart,
                phi_nstart = ce_ctrl$nstart),
    designs = lapply(designs, function(X) unname(as.matrix(X)))
  ),
  file.path(OUT_DIR, "designs.json"),
  auto_unbox = TRUE, pretty = TRUE
)

cat(sprintf("\nWrote %d designs to %s\n", length(designs), OUT_DIR))
cat("Commit designs.json so Phases 3 to 5 are reproducible without the CE search.\n")
cat("Next: python scripts/03_run_experiment.py\n")
