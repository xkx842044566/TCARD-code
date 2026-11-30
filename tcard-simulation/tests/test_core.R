#!/usr/bin/env Rscript
## =============================================================================
##  tests/test_core.R -- self-checks for the simulation library
##
##  Run before any production job:
##      Rscript tests/test_core.R
##
##  Base R only, no testthat. Every check prints PASS or FAIL and the script
##  exits non-zero if anything fails, so it can be wired into a job script.
##
##  The checks that matter most are (5) and (6): they verify that the O(k)
##  incremental update used by the search agrees with a full recomputation of
##  the objective, and that the search actually descends the criterion it claims
##  to. A mismatch there means the reported criterion is not the one being
##  optimised, which is exactly the failure mode this reorganisation was meant
##  to remove.
## =============================================================================

script_dir <- local({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) normalizePath(dirname(sub("^--file=", "", fa[1L]))) else getwd()
})
PKG_ROOT <- normalizePath(file.path(script_dir, ".."))
source(file.path(PKG_ROOT, "scripts", "load_library.R"))
load_tcard_library(PKG_ROOT)

.fail <- 0L
check <- function(label, ok, detail = "") {
  ok <- isTRUE(ok)
  if (!ok) .fail <<- .fail + 1L
  cat(if (ok) "PASS  " else "FAIL  ", label,
      if (nzchar(detail)) paste0("   [", detail, "]") else "", "\n", sep = "")
  ## Flush on every line. When stdout is redirected to a log file it is block
  ## buffered, so an abort part way through would otherwise discard everything
  ## printed so far and leave only the error, which is exactly the case that is
  ## hardest to diagnose.
  flush(stdout())
}
near <- function(a, b, tol = 1e-8) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))

set.seed(20260816)
n <- 24L; p <- 20L; k <- 5L

cat("\n== 0. Library layout ==\n")
## A script that loads the library must never live in R/: the loader would
## source it, it would re-source the directory, and the recursion would exhaust
## the C stack before any output appeared.
r_files <- list.files(file.path(PKG_ROOT, "R"), pattern = "\\.R$")
check("R/ contains exactly the nine library modules",
      setequal(r_files, LIBRARY_FILES),
      if (setequal(r_files, LIBRARY_FILES)) "" else
        paste("unexpected:", paste(setdiff(r_files, LIBRARY_FILES), collapse = ", ")))
check("no library module re-loads the library",
      !any(vapply(file.path(PKG_ROOT, "R", LIBRARY_FILES), function(f) {
        any(grepl("load_tcard_library|list\\.files\\(.*pattern.*\\\\\\.R",
                  readLines(f, warn = FALSE)))
      }, logical(1L))))

cat("\n== 1. Feasibility of every construction ==\n")
for (m in c("random", "greedy_rep", "greedy_rep_pair")) {
  X <- construct_design(m, n, p, k)
  check(paste0(m, ": row sums all equal k"), all(rowSums(X) == k))
  check(paste0(m, ": dimensions"), nrow(X) == n && ncol(X) == p)
  check(paste0(m, ": entries are 0/1"), all(X %in% c(0L, 1L)))
}

cat("\n== 2. Structural summaries ==\n")
X <- construct_design("greedy_rep_pair", n, p, k)
rl <- compute_r_lambda(X)
check("r = column sums", near(rl$r, colSums(X)))
check("diag(Lambda) = r", near(diag(rl$Lambda), rl$r))
check("sum(r) = n k", near(sum(rl$r), n * k))
check("V1 matches the direct formula",
      near(compute_V1(rl$r, n, p, k), sum((colSums(X) - n * k / p)^2)))

lam_bar <- n * k * (k - 1) / (p * (p - 1))
L <- rl$Lambda; diag(L) <- 0
check("V2 matches the direct formula",
      near(compute_V2(rl$Lambda, n, p, k), sum((L[upper.tri(L)] - lam_bar)^2)))

check("V1_min <= V1 for any feasible design",
      V1_min(n, p, k) <= compute_V1(rl$r, n, p, k) + 1e-9)

cat("\n== 3. B1/B2 against a balanced reference ==\n")
## The full k-combination design is exactly balanced, so its B1/B2 must equal
## the reference values used to define the efficiencies.
p0 <- 7L; k0 <- 3L
combs <- utils::combn(p0, k0)
Xfull <- matrix(0L, ncol(combs), p0)
for (j in seq_len(ncol(combs))) Xfull[j, combs[, j]] <- 1L
Bfull <- compute_B1B2(Xfull)
Bref <- b_reference(nrow(Xfull), p0, k0)
check("B1(X_full) = B1_ref", near(Bfull[["B1"]], Bref[["B1_ref"]], 1e-8))
check("B2(X_full) = B2_ref", near(Bfull[["B2"]], Bref[["B2_ref"]], 1e-8))
eff <- b_efficiency(Bfull[["B1"]], Bfull[["B2"]], nrow(Xfull), p0, k0)
check("efficiencies equal 1 at full balance",
      near(eff[["B1_eff"]], 1, 1e-6) && near(eff[["B2_eff"]], 1, 1e-6))

cat("\n== 4. Criterion conventions ==\n")
Xr <- construct_design("random", n, p, k)
Xg <- construct_design("greedy_rep_pair", n, p, k)
check("Phi_BCD is lower for the greedy-pair design than for random",
      criterion_value(Xg, "phi", w1 = 1, w2 = 1) <
        criterion_value(Xr, "phi", w1 = 1, w2 = 1))
check("all registered criteria return one finite or Inf value",
      all(vapply(names(CRITERIA), function(cr) {
        v <- criterion_value(Xg, cr, minimax_seed = 1L)
        length(v) == 1L && (is.finite(v) || is.infinite(v))
      }, logical(1L))))
check("criterion_profile names its columns obj_<criterion>",
      identical(names(criterion_profile(Xg, c("phi", "V1"))), c("obj_phi", "obj_V1")))

cat("\n== 5. Incremental swap deltas equal full recomputation ==\n")
## This is the invariant the fast search path depends on.
env <- ce_state(Xg, n, p, k)
ok_V1 <- ok_V2 <- ok_phi <- TRUE
for (trial in 1:200) {
  t <- sample.int(n, 1L)
  ones <- which(env$X[t, ] == 1L); zeros <- which(env$X[t, ] == 0L)
  on <- sample(ones, 1L); off <- sample(zeros, 1L)
  others <- ones[ones != on]

  dV1 <- delta_V1(env$r, on, off, env$rbar)
  dV2 <- delta_V2(env$Lambda, others, on, off, env$lambar)

  cf <- phi_coefs(2.5, 1, p, "paper")
  dphi <- cf[["c1"]] * dV1 + cf[["c2"]] * dV2
  phi_before <- criterion_value(env$X, "phi", n, p, k, w1 = 2.5, w2 = 1)

  ce_swap(env, t, on, off)
  rl2 <- compute_r_lambda(env$X)

  ok_V1 <- ok_V1 && near(env$V1 + dV1, compute_V1(rl2$r, n, p, k))
  ok_V2 <- ok_V2 && near(env$V2 + dV2, compute_V2(rl2$Lambda, n, p, k))
  ok_phi <- ok_phi && near(phi_before + dphi,
                           criterion_value(env$X, "phi", n, p, k, w1 = 2.5, w2 = 1))

  env$V1 <- env$V1 + dV1
  env$V2 <- env$V2 + dV2
  check_tcard(env$X, k = k)
}
check("delta_V1 exact over 200 random swaps", ok_V1)
check("delta_V2 exact over 200 random swaps", ok_V2)
check("delta Phi_BCD exact over 200 random swaps", ok_phi)

cat("\n== 6. Search behaviour ==\n")
for (scaling in c("paper", "legacy")) {
  X0 <- construct_design("greedy_rep_pair", n, p, k)
  before <- criterion_value(X0, "phi", w1 = 1, w2 = 1, phi_scaling = scaling)
  res <- coordinate_exchange(n, p, k, "phi", X0 = X0, w1 = 1, w2 = 1,
                             phi_scaling = scaling, seed = 11L)
  check(paste0("CE does not increase Phi_BCD [", scaling, "]"), res$obj <= before + 1e-9)
  check(paste0("CE returns a feasible design [", scaling, "]"),
        all(rowSums(res$X) == k))
  check(paste0("reported obj equals a fresh recomputation [", scaling, "]"),
        near(res$obj, criterion_value(res$X, "phi", w1 = 1, w2 = 1,
                                      phi_scaling = scaling)))
}

for (cr in c("V1", "V2", "phip", "maximin", "Essq")) {
  res <- coordinate_exchange(n, p, k, cr, max_pass = 3L,
                             max_eval_per_row = 40L, seed = 12L)
  check(paste0("CE(", cr, ") feasible and finite"),
        all(rowSums(res$X) == k) && is.finite(res$obj))
}

cat("\n== 7. Weight scaling ==\n")
## The two scalings are related by a known factor; if this fails, the
## conversion quoted in the README is wrong.
Xw <- construct_design("greedy_rep_pair", n, p, k)
w1_paper <- 0.4
w1_legacy <- w1_paper * (p - 1) / 2
lhs <- criterion_value(Xw, "phi", w1 = w1_paper, w2 = 1, phi_scaling = "paper")
rhs <- criterion_value(Xw, "phi", w1 = w1_legacy, w2 = 1, phi_scaling = "legacy") / choose(p, 2)
check("paper and legacy scalings agree after the stated conversion", near(lhs, rhs))

ue <- weights_ue_s2(p, k)
check("UE(s^2) weights are positive when p > 4k - 3",
      is.finite(ue[["w1"]]) && ue[["w1"]] > 0)
check("UE(s^2) weights are NA when p <= 4k - 3", is.na(weights_ue_s2(10, 5)[["w1"]]))

cat("\n== 8. Reproducibility ==\n")
a <- with_seed(99L, construct_design("random", n, p, k))
b <- with_seed(99L, construct_design("random", n, p, k))
check("same seed gives the same design", identical(a, b))

s1 <- stream_seed(321L, 4L, 2L, "ce")
check("stream_seed is deterministic", s1 == stream_seed(321L, 4L, 2L, "ce"))
check("stream_seed separates streams", s1 != stream_seed(321L, 4L, 2L, "diag"))
check("stream_seed separates replications", s1 != stream_seed(321L, 4L, 3L, "ce"))

set.seed(1); before_state <- .Random.seed
invisible(with_seed(5L, stats::rnorm(10)))
check("with_seed restores the caller's RNG state", identical(.Random.seed, before_state))

cat("\n== 9. Diagnostics contract ==\n")
d1 <- design_diagnostics(Xr, k, seed = 7L)
d2 <- design_diagnostics(Xg, k, seed = 7L)
check("diagnostics return identical key sets across designs", identical(names(d1), names(d2)))
check("no duplicated diagnostic keys", !any(duplicated(names(d1))))
check("projection columns present for q = 3,4,5",
      all(paste0("proj_q", c(3, 4, 5), "_logdet_mean") %in% names(d1)))
check("shared seed gives paired projection subsets",
      identical(names(proj_subset_stats(Xr, seed = 3L)),
                names(proj_subset_stats(Xg, seed = 3L))))

cat("\n== 10. Scenario grid ==\n")
g <- make_scenario_grid(p_set = c(20, 40), n_over_p = c(1.5, 3), k_over_p = c(0.1, 0.25, 0.5))
check("grid has p x (n/p) x (k/p) rows", nrow(g) == 2 * 2 * 3)
check("k = round(k/p * p) by default", all(g$k == round(g$k_over_p * g$p)))
gl <- make_scenario_grid(p_set = 20, n_over_p = 1.5, k_over_p = 0.5, k_half_minus_one = TRUE)
check("legacy grid uses k = p/2 - 1 at k/p = 0.5", gl$k == 9L)

cat("\n== 11. Screening pipeline ==\n")
if (requireNamespace("glmnet", quietly = TRUE)) {
  plan <- make_screening_plan(n, p, k, B = 3L, q_levels = 3L,
                              signal_levels = c(1, 2), seed = 4L)
  s1 <- evaluate_screening_wide(Xg, plan)
  s2 <- evaluate_screening_wide(Xg, plan)
  check("screening output is one row", nrow(s1) == 1L)
  check("screening is deterministic given the plan",
        near(s1[["F1_main_mean_q3_D1"]], s2[["F1_main_mean_q3_D1"]]))
  check("expected screening column names present",
        all(c("F1_main_mean_q3_D1", "F1_main_sd_q3_D2", "MSE_mu_mean_q3_D1") %in% names(s1)))
  check("F1 lies in [0,1]",
        s1[["F1_main_mean_q3_D1"]] >= 0 && s1[["F1_main_mean_q3_D1"]] <= 1)
  check("the same plan is applied to different designs",
        identical(names(s1), names(evaluate_screening_wide(Xr, plan))))
} else {
  cat("SKIP  screening checks (glmnet not installed)\n")
}

cat("\n== 12. End-to-end scenario ==\n")
methods <- list(
  method_spec("greedy_rep_pair", "construct", source = "greedy_rep_pair"),
  method_spec("CE_phi", "ce", criterion = "phi"),
  method_spec("CE_V1",  "ce", criterion = "V1", max_eval_per_row = 20L, max_pass = 3L)
)
df <- run_scenario(n, p, k, methods, R = 2L,
                   diag_ctrl = diag_control(proj_q = 3, proj_n_draw = 20L),
                   job_id = 1L, seed_base = 321L, verbose = FALSE)
check("one row per replication x method", nrow(df) == 2L * 3L)
check("identifier columns present", all(c("scn", "method", "rep") %in% names(df)))
check("metrics are numeric", is.numeric(df$B1))

df2 <- run_scenario(n, p, k, methods, R = 2L,
                    diag_ctrl = diag_control(proj_q = 3, proj_n_draw = 20L),
                    job_id = 1L, seed_base = 321L, verbose = FALSE)
check("scenario is reproducible for a fixed (seed_base, job_id)",
      near(df$B1, df2$B1) && near(df$obj_phi, df2$obj_phi))

df3 <- run_scenario(n, p, k, methods, R = 2L,
                    diag_ctrl = diag_control(proj_q = 3, proj_n_draw = 20L),
                    job_id = 2L, seed_base = 321L, verbose = FALSE)
check("a different job_id gives different draws", !near(df$B1[1L], df3$B1[1L]))

cat("\n")
if (.fail > 0L) {
  cat(.fail, "check(s) FAILED\n")
  quit(save = "no", status = 1L)
}
cat("all checks passed\n")
quit(save = "no", status = 0L)
