############################################################
## Phase 1: Pilot-calibrated tuning of w1 (Algorithm 2)
##
## Input:  output/pilot/pilot_calibration.json   (written by 00_pilot.py)
## Output: output/designs/tune_w1_result.rds     (full tuning object)
##         output/designs/tune_w1_log_raw.csv
##         output/designs/tune_w1_log_std.csv
##         output/designs/w1_star.json           (the committed weights)
##
## Run from the repository root:
##   Rscript scripts/01_tune_w1.R
############################################################

source("scripts/_setup.R")

## ---- 1a. Read the pilot calibration -----------------------------------

pilot_file <- file.path(PILOT_DIR, "pilot_calibration.json")
if (!file.exists(pilot_file)) {
  stop("Pilot calibration not found: ", pilot_file,
       "\nRun scripts/00_pilot.py first.")
}

txt   <- paste(readLines(pilot_file, warn = FALSE), collapse = "\n")
txt   <- gsub("Infinity", "1e9", txt)   # JSON has no Infinity literal
pilot <- jsonlite::fromJSON(txt)

q_hat     <- pilot$q_hat
D_hat     <- pilot$D_hat
sigma_hat <- pilot$sigma_hat

cat("Pilot calibration:\n")
cat(sprintf("  q_hat     = %d\n",      q_hat))
cat(sprintf("  D_hat     = %.2f%%\n",  D_hat))
cat(sprintf("  sigma_hat = %.2f%%\n",  sigma_hat))
cat(sprintf("  SNR_hat   = %.2f\n",    pilot$snr_hat))
cat(sprintf("  Active:     %s\n\n",
            paste(pilot$active_components, collapse = ", ")))

## ---- 1b. Screening plan ------------------------------------------------
## q_levels is fixed at {3,4,5}: the plausible range of active components,
## reported in Section 6.2. The original script first derived a neighbourhood
## of q_hat and then overwrote it with c(3,4,5) on the next line; only the
## fixed vector ever took effect, so the derivation is dropped here.

q_levels <- c(3L, 4L, 5L)

## D_levels are scaled from the pilot SNR so the tuning grid brackets the
## effect sizes actually observed in the pilot.
if (sigma_hat > 0 && D_hat > 0) {
  snr_center <- D_hat / sigma_hat
  D_levels <- sigma_hat * c(max(0.5, snr_center * 0.5),
                            snr_center,
                            snr_center * 1.5,
                            snr_center * 2)
} else {
  D_levels <- c(0.5, 2, 4, 6, 8, 10)
}

cat("Screening plan:\n")
cat(sprintf("  q_levels: %s\n", paste(q_levels, collapse = ", ")))
cat(sprintf("  D_levels: %s\n", paste(round(D_levels, 2), collapse = ", ")))
cat(sprintf("  sigma:    %.2f\n\n", sigma_hat))

B_mc <- 50L   # Monte Carlo replications per (q, D) cell

screen_plan <- make_subspace_plan_rep(
  n = n, p = p, k = k, B = B_mc,
  q_levels = q_levels,
  D_levels = D_levels,
  sigma    = max(sigma_hat, 0.1),
  mu       = 0,
  nfolds   = 5,
  seed     = 2025
)

saveRDS(screen_plan, file.path(OUT_DIR, "screen_plan.rds"))

## ---- 1c. Tune w1 over a logarithmic grid -------------------------------

w1_grid <- 10^seq(-3, 3, by = 0.25)

cat("Tuning w1 over", length(w1_grid), "grid points...\n")

tune_res <- tune_w1_for_phi_by_q(
  n = n, p = p, k = k,
  screen_plan = screen_plan,
  ce_ctrl     = ce_ctrl,
  w2_fixed    = 1,
  w1_grid     = w1_grid,
  metric      = "F1_main",
  stat        = "mean",
  aggD        = "mean",
  mse_mode    = "both",
  standardize = "zscore",
  seed_base   = 2026,
  verbose     = TRUE
)

cat("\n---- w1 tuning results ----\n")
w1_star_by_q <- list()
for (q in q_levels) {
  qk <- as.character(q)
  w1_star_by_q[[qk]] <- unname(tune_res$best_w1_by_q[qk])
  cat(sprintf("  q = %d:  w1* = %.4g   (standardized score %.4f)\n",
              q, tune_res$best_w1_by_q[qk], tune_res$best_score_by_q[qk]))
}

## ---- 1d. Persist -------------------------------------------------------

saveRDS(tune_res, file.path(OUT_DIR, "tune_w1_result.rds"))
write.csv(tune_res$log_raw, file.path(OUT_DIR, "tune_w1_log_raw.csv"), row.names = FALSE)
write.csv(tune_res$log_std, file.path(OUT_DIR, "tune_w1_log_std.csv"), row.names = FALSE)

jsonlite::write_json(
  list(
    q_levels = q_levels,
    w1_star  = w1_star_by_q,
    w2_fixed = 1,
    w1_grid  = w1_grid,
    B_mc     = B_mc,
    pilot    = list(q_hat = q_hat, D_hat = D_hat, sigma_hat = sigma_hat),
    D_levels = D_levels
  ),
  file.path(OUT_DIR, "w1_star.json"),
  auto_unbox = TRUE, pretty = TRUE
)

cat("\nWrote w1_star.json to ", OUT_DIR, "\n", sep = "")
cat("Next: Rscript scripts/02_build_designs.R\n")
