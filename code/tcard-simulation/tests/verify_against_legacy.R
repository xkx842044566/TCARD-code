#!/usr/bin/env Rscript
## =============================================================================
##  tests/verify_against_legacy.R -- confirm the reorganisation preserved the
##  numerics
##
##  Usage
##    Rscript tests/verify_against_legacy.R \
##        --legacy=/path/to/simulation_functions_0123.R \
##        [--archive=/path/to/CE_modelfree_..._n60p40k4_job12.rds] \
##        [--n=60 --p=40 --k=4] [--w1=1 --w2=1]
##
##  Two levels of check, because only one of them can be exact:
##
##  PART A -- exact.  The legacy library is loaded into its own environment and
##    called side by side with the new one on THE SAME starting design. Given an
##    identical X0 and identical controls, the two coordinate-exchange
##    implementations must return the identical matrix, and the two evaluation
##    functions must return identical numbers on the same design. This is the
##    check that actually establishes the reorganisation changed no arithmetic.
##
##  PART B -- statistical.  Archived RDS files store metrics, not designs, and
##    the new driver seeds replications differently, so a stored file cannot be
##    reproduced element by element. What must hold is that the DISTRIBUTION of
##    each metric over replications agrees within Monte Carlo error. Part B
##    prints old and new mean (sd) side by side per method so you can eyeball
##    that, and flags any cell where the gap exceeds a few standard errors.
##
##  Exact agreement in Part A is expected for: phi, phiold, V1, V2, D, A, E,
##  Essq, phip -- all deterministic given X0 under full enumeration.
##  NOT expected for: minimax, whose candidate set the legacy code resampled at
##  every objective evaluation and the new code holds fixed within a search.
## =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg_get <- function(k, d = NULL) {
  h <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", k, "="), "", h[1L])
}

legacy_path  <- arg_get("legacy")
archive_path <- arg_get("archive")
n <- as.integer(arg_get("n", "60"))
p <- as.integer(arg_get("p", "40"))
k <- as.integer(arg_get("k", "4"))
w1 <- as.numeric(arg_get("w1", "1"))
w2 <- as.numeric(arg_get("w2", "1"))

if (is.null(legacy_path) || !file.exists(legacy_path)) {
  stop("--legacy must point at simulation_functions_0123.R or _0320.R", call. = FALSE)
}

## ---- load the new library ---------------------------------------------------
script_dir <- local({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) normalizePath(dirname(sub("^--file=", "", fa[1L]))) else getwd()
})
PKG_ROOT <- normalizePath(file.path(script_dir, ".."))
source(file.path(PKG_ROOT, "scripts", "load_library.R"))
load_tcard_library(PKG_ROOT)

## ---- load the legacy library into an isolated environment -------------------
## sys.source() sets each legacy function's enclosing environment to `legacy`,
## so they resolve each other's names there and never collide with the new
## definitions of compute_r_lambda(), obj_phi(), and so on in the global env.
legacy <- new.env(parent = globalenv())
sys.source(normalizePath(legacy_path), envir = legacy)
cat("legacy library: ", normalizePath(legacy_path), "\n",
    "  functions loaded: ", length(ls(legacy)), "\n\n", sep = "")

.fail <- 0L
check <- function(label, ok, detail = "") {
  ok <- isTRUE(ok)
  if (!ok) .fail <<- .fail + 1L
  cat(if (ok) "PASS  " else "FAIL  ", label,
      if (nzchar(detail)) paste0("   [", detail, "]") else "", "\n", sep = "")
}
near <- function(a, b, tol = 1e-8) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
}

cat("scenario: n =", n, " p =", p, " k =", k, " w1 =", w1, " w2 =", w2, "\n")

## =============================================================================
##  PART A1 -- structural summaries agree on the same design
## =============================================================================
cat("\n== A1. Structural summaries on a common design ==\n")

X0 <- with_seed(2026L, gen_greedy_rep_pair(n, p, k, alpha = 1))

old_rl <- legacy$compute_r_lambda(X0)
new_rl <- compute_r_lambda(X0)
check("r agrees",      near(old_rl$r, new_rl$r))
check("Lambda agrees", near(as.numeric(old_rl$Lambda), as.numeric(new_rl$Lambda)))

old_B <- legacy$B1B2_stats(X0, k)
new_B <- compute_B1B2(X0)
check("B1 agrees", near(old_B[["B1"]], new_B[["B1"]]))
check("B2 agrees", near(old_B[["B2"]], new_B[["B2"]]))

## The legacy `rep_imbalance` and `conc_disp` are the raw sums V1 and V2.
check("V1 = legacy rep_imbalance",
      near(compute_V1(new_rl$r, n, p, k), sum((new_rl$r - n * k / p)^2)))

## =============================================================================
##  PART A2 -- criterion values agree
##
##  The mapping is not one to one, and this is the substantive point:
##    legacy obj_phiold  ==  new obj_phi with phi_scaling = "paper"   (Eq. 14)
##    legacy obj_phi     ==  the hinged variant; no new counterpart
##  Everything else maps by name.
## =============================================================================
cat("\n== A2. Criterion values on a common design ==\n")

check("legacy obj_phiold == new obj_phi (paper scaling)",
      near(legacy$obj_phiold(new_rl$r, new_rl$Lambda, n, p, k, w1, w2),
           criterion_value(X0, "phi", w1 = w1, w2 = w2, phi_scaling = "paper")))

check("new obj_phi (legacy scaling) == w1*V1 + w2*V2",
      near(criterion_value(X0, "phi", w1 = w1, w2 = w2, phi_scaling = "legacy"),
           w1 * compute_V1(new_rl$r, n, p, k) + w2 * compute_V2(new_rl$Lambda, n, p, k)))

check("legacy obj_V1 == new obj_V1",
      near(legacy$obj_V1(new_rl$r, n, p, k), criterion_value(X0, "V1")))
check("legacy obj_V2 == new obj_V2",
      near(legacy$obj_V2(new_rl$Lambda, n, p, k), criterion_value(X0, "V2")))
check("legacy obj_Essq == new obj_Essq",
      near(legacy$obj_Essq(X0), criterion_value(X0, "Essq")))
check("legacy obj_phip == new obj_phip",
      near(legacy$obj_phip(X0), criterion_value(X0, "phip")))
check("legacy obj_maximin == new obj_maximin",
      near(legacy$obj_maximin(X0), criterion_value(X0, "maximin")))
check("legacy obj_Dopt == new obj_D",
      near(legacy$obj_Dopt(new_rl$r, new_rl$Lambda, n), criterion_value(X0, "D")))
check("legacy obj_Aopt == new obj_A",
      near(legacy$obj_Aopt(new_rl$r, new_rl$Lambda, n), criterion_value(X0, "A")))
check("legacy obj_Eopt == new obj_E",
      near(legacy$obj_Eopt(new_rl$r, new_rl$Lambda, n), criterion_value(X0, "E")))

## =============================================================================
##  PART A3 -- the searches return the identical design from a common start
##
##  This is the decisive check. Both implementations sweep rows in the same
##  order, enumerate within-row swaps in the same order, and accept on a
##  strict improvement of more than improve_tol, so from an identical X0 they
##  must land on the identical matrix.
## =============================================================================
cat("\n== A3. Coordinate exchange from a common start ==\n")

ce_pairs <- list(
  list(old = "phi",    new = "phi",  scaling = "legacy",
       note = "legacy fast path descends the raw sums"),
  list(old = "phiold", new = "phi",  scaling = "legacy",
       note = "same fast path, same deltas"),
  list(old = "V1",     new = "V1",   scaling = "paper"),
  list(old = "V2",     new = "V2",   scaling = "paper"),
  list(old = "phip",   new = "phip", scaling = "paper"),
  list(old = "maximin",new = "maximin", scaling = "paper")
)

for (cp in ce_pairs) {
  old_res <- legacy$coordinate_exchange_OC(
    n, p, k, OC = cp$old, X0 = X0,
    w1 = w1, w2 = w2, max_pass = 20L,
    max_eval_per_row = NULL, improve_tol = 1e-8, seed = NULL)

  new_res <- coordinate_exchange(
    n, p, k, criterion = cp$new, X0 = X0,
    w1 = w1, w2 = w2, phi_scaling = cp$scaling, max_pass = 20L,
    max_eval_per_row = NULL, improve_tol = 1e-8, seed = NULL)

  check(sprintf("CE %-8s -> identical design matrix", cp$old),
        identical(as.integer(old_res$X), as.integer(new_res$X)),
        if (!is.null(cp$note)) cp$note else "")
}

## Essq needs subsampling, so its candidate draw consumes RNG. Seed both.
old_essq <- with_seed(77L, legacy$coordinate_exchange_OC(
  n, p, k, OC = "Essq", X0 = X0, w1 = w1, w2 = w2,
  max_pass = 10L, max_eval_per_row = 100L, improve_tol = 1e-8, seed = NULL))
new_essq <- coordinate_exchange(
  n, p, k, criterion = "Essq", X0 = X0, w1 = w1, w2 = w2,
  max_pass = 10L, max_eval_per_row = 100L, improve_tol = 1e-8, seed = 77L)
check("CE Essq     -> identical design matrix",
      identical(as.integer(old_essq$X), as.integer(new_essq$X)),
      "subsampled candidates; differs if RNG consumption order changed")

cat("\nNOTE: CE minimax is deliberately NOT compared. The legacy code redrew the\n",
    "      5000-point candidate set at every objective evaluation, so two\n",
    "      candidate swaps were scored against different reference sets. The\n",
    "      new code fixes the set within a search. The new behaviour is the\n",
    "      correct one; the designs will differ.\n", sep = "")

## =============================================================================
##  PART A4 -- diagnostics agree on the same design
## =============================================================================
cat("\n== A4. Diagnostic block on a common design ==\n")

Xd <- new_essq$X
diag_seed <- 2026L + as.integer(sum(Xd))   # the legacy seed rule

old_eval <- legacy$evaluate_design(Xd, k, w1 = w1, w2 = w2)
new_eval <- design_diagnostics(Xd, k, w1 = w1, w2 = w2, phi_scaling = "paper",
                               control = diag_control(proj_q = c(3, 4, 5),
                                                      proj_n_draw = 200L),
                               seed = diag_seed)

shared <- intersect(names(old_eval), names(new_eval))
shared <- setdiff(shared, "obj_phi")        # different definitions, see A2
agree <- vapply(shared, function(nm) near(old_eval[[nm]], new_eval[[nm]], 1e-6),
                logical(1L))

check(sprintf("%d shared diagnostic columns agree", length(shared)),
      all(agree),
      if (all(agree)) "" else paste("differ:", paste(shared[!agree], collapse = ", ")))

cat("  columns only in legacy: ",
    paste(head(setdiff(names(old_eval), names(new_eval)), 12), collapse = ", "), "\n",
    "  columns only in new   : ",
    paste(head(setdiff(names(new_eval), names(old_eval)), 12), collapse = ", "), "\n", sep = "")

## =============================================================================
##  PART B -- distributional comparison against an archived run
## =============================================================================
if (!is.null(archive_path) && file.exists(archive_path)) {
  cat("\n== B. Archived run vs a fresh run of the same scenario ==\n")
  cat("archive: ", basename(archive_path), "\n", sep = "")

  old_df <- readRDS(archive_path)
  if (is.list(old_df) && !is.data.frame(old_df) && !is.null(old_df$df)) old_df <- old_df$df

  R_old <- length(unique(old_df$rep))
  cat("replications in archive: ", R_old, "\n\n", sep = "")

  methods <- list(
    method_spec("random",          "construct", source = "random"),
    method_spec("greedy_rep",      "construct", source = "greedy_rep"),
    method_spec("greedy_rep_pair", "construct", source = "greedy_rep_pair"),
    method_spec("CE_phi",     "ce", criterion = "phi"),
    method_spec("CE_V1",      "ce", criterion = "V1"),
    method_spec("CE_V2",      "ce", criterion = "V2"),
    method_spec("CE_phip",    "ce", criterion = "phip"),
    method_spec("CE_maximin", "ce", criterion = "maximin"),
    method_spec("CE_minimax", "ce", criterion = "minimax"),
    method_spec("CE_Essq",    "ce", criterion = "Essq",
                max_eval_per_row = 100L, max_pass = 10L)
  )

  new_df <- run_scenario(n, p, k, methods, R = R_old,
                         w1 = w1, w2 = w2, phi_scaling = "legacy",
                         ce_ctrl = ce_control(), diag_ctrl = diag_control(),
                         job_id = 1L, seed_base = 321L, verbose = TRUE)

  metrics <- intersect(c("B1", "B2", "trC2", "lam_min",
                         "proj_q3_logdet_mean", "proj_q4_logdet_mean",
                         "proj_q5_logdet_mean"),
                       intersect(names(old_df), names(new_df)))

  cat(sprintf("\n%-18s %-22s %-22s %-22s %8s\n",
              "method", "metric", "archived mean(sd)", "new mean(sd)", "z"))
  cat(strrep("-", 96), "\n")

  for (m in intersect(unique(old_df$method), unique(new_df$method))) {
    for (mt in metrics) {
      a <- old_df[[mt]][old_df$method == m]
      b <- new_df[[mt]][new_df$method == m]
      a <- a[is.finite(a)]; b <- b[is.finite(b)]
      if (!length(a) || !length(b)) next

      se <- sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))
      z <- if (is.finite(se) && se > 0) (mean(b) - mean(a)) / se else 0

      cat(sprintf("%-18s %-22s %10.4g (%-8.3g) %10.4g (%-8.3g) %8.2f%s\n",
                  m, mt, mean(a), stats::sd(a), mean(b), stats::sd(b), z,
                  if (abs(z) > 3) "  <-- CHECK" else ""))
    }
  }

  cat("\n  |z| is the standardised gap between the two replication means.\n",
      "  Values within about +/-3 are ordinary Monte Carlo variation.\n",
      "  A large |z| on CE_phi means the weight scaling does not match;\n",
      "  a large |z| on CE_minimax is expected (see the note in A3).\n", sep = "")
} else {
  cat("\n== B skipped: pass --archive=<file.rds> to compare against a stored run ==\n")
}

cat("\n")
if (.fail > 0L) { cat(.fail, "exact check(s) FAILED\n"); quit(save = "no", status = 1L) }
cat("all exact checks passed\n")
quit(save = "no", status = 0L)
