## =============================================================================
##  07_weight_tuning.R -- simulation-based tuning of w1 (paper Algorithm 2)
##
##  The question is whether the balance between the two Phi_BCD components should
##  depend on the intended screening target. For each w1 on a grid (w2 fixed at
##  1) a design is built by CE, run through the screening plan, and scored. The
##  best w1 is then selected SEPARATELY FOR EACH projection order q.
##
##  Two details matter for the result to mean anything:
##
##  Standardisation. Screening scores are not comparable across signal levels:
##  at nu = 3 every design does well and at nu = 0.5 every design does poorly, so
##  a plain average over nu would be dominated by the easy settings. Scores are
##  therefore z-scored ACROSS THE w1 GRID within each (q, nu) cell before being
##  aggregated over nu. What is averaged is then "how far above or below the
##  typical w1 does this w1 sit in this cell", which is comparable.
##
##  No outcome information is used. The plan is generated from prior assumptions
##  about sparsity and signal size, never from observed responses, so the tuning
##  respects the design-before-data principle.
## =============================================================================


#' Tune w1 for Phi_BCD separately at each projection order
#'
#' @param screen_plan a plan from `make_screening_plan`.
#' @param w1_grid candidate values of w1, with w2 held at `w2_fixed`.
#' @param metric column stem in the screening output, e.g. "F1_main".
#' @param stat which per-cell statistic to score: "mean", "SNR" or "q0p1".
#' @param agg_signal how to combine standardised scores over the signal levels.
#' @param standardize "zscore", "minmax" or "none"; see the file header.
#' @param ce_ctrl list of CE controls (nstart, init, alpha, max_pass,
#'   max_eval_per_row, improve_tol).
#' @param seed_base base seed; each grid point gets its own derived stream.
#'
#' @return list with, indexed by q as character:
#'   `best_w1`, `best_score`, `best_X`, `best_screening`,
#'   plus `log_cell` (one row per w1 x q x signal, raw and standardised) and
#'   `log_agg` (one row per w1 x q, aggregated). The logs are what the w1
#'   sensitivity figures are drawn from.
tune_w1_by_q <- function(n, p, k, screen_plan, ce_ctrl,
                         w1_grid = 10^seq(-3, 2, by = 0.2),
                         w2_fixed = 1,
                         phi_scaling = "paper",
                         metric = "F1_main",
                         stat = c("mean", "SNR", "q0p1"),
                         agg_signal = c("mean", "min", "median"),
                         standardize = c("zscore", "minmax", "none"),
                         mse_mode = "both",
                         seed_base = 1L,
                         eps = 1e-12,
                         verbose = FALSE) {

  stat <- match.arg(stat)
  agg_signal <- match.arg(agg_signal)
  standardize <- match.arg(standardize)

  q_levels <- screen_plan$q_levels
  signal_levels <- screen_plan$signal_levels
  qc <- as.character(q_levels)

  ## ---- pull one (q, signal) cell out of the wide screening row --------------
  cell_score <- function(row, q, nu) {
    suf <- paste0("_q", q, "_D", fmt_num_tag(nu))
    col <- paste0(metric, "_", stat, suf)
    if (col %in% names(row)) return(as.numeric(row[1L, col]))

    ## SNR is derivable from mean and sd if it was not stored directly.
    if (stat == "SNR") {
      cm <- paste0(metric, "_mean", suf); cs <- paste0(metric, "_sd", suf)
      if (all(c(cm, cs) %in% names(row))) {
        return(as.numeric(row[1L, cm]) / max(as.numeric(row[1L, cs]), eps))
      }
    }
    NA_real_
  }

  ## ---- sweep the grid -------------------------------------------------------
  G <- length(w1_grid)
  X_store <- vector("list", G)
  scr_store <- vector("list", G)
  rows <- list()

  for (i in seq_len(G)) {
    w1 <- w1_grid[i]
    if (verbose) log_msg("[tune_w1] ", i, "/", G, "  w1 = ", signif(w1, 4))

    X_try <- tryCatch(
      multi_start_ce(n, p, k, criterion = "phi",
                     nstart = ce_ctrl$nstart, init = ce_ctrl$init,
                     alpha = ce_ctrl$alpha,
                     w1 = w1, w2 = w2_fixed, phi_scaling = phi_scaling,
                     max_pass = ce_ctrl$max_pass,
                     max_eval_per_row = ce_ctrl$max_eval_per_row,
                     improve_tol = ce_ctrl$improve_tol,
                     seed = stream_seed(seed_base, job = i, stream = "tune_ce")),
      error = function(e) { if (verbose) log_msg("  CE failed: ", e$message); NULL })
    if (is.null(X_try)) next

    scr_try <- tryCatch(
      evaluate_screening_wide(X_try, screen_plan, mse_mode = mse_mode),
      error = function(e) { if (verbose) log_msg("  eval failed: ", e$message); data.frame() })
    if (!ncol(scr_try)) next

    X_store[[i]] <- X_try
    scr_store[[i]] <- scr_try

    for (q in q_levels) for (nu in signal_levels) {
      rows[[length(rows) + 1L]] <- data.frame(
        w1_idx = i, w1 = w1, q = q, signal = nu,
        score_raw = cell_score(scr_try, q, nu))
    }
  }

  empty_result <- function(log_cell = data.frame()) {
    list(best_w1 = stats::setNames(rep(NA_real_, length(qc)), qc),
         best_score = stats::setNames(rep(NA_real_, length(qc)), qc),
         best_X = stats::setNames(vector("list", length(qc)), qc),
         best_screening = stats::setNames(vector("list", length(qc)), qc),
         log_cell = log_cell, log_agg = data.frame())
  }

  if (!length(rows)) {
    warning("tune_w1_by_q: no scores computed.", call. = FALSE)
    return(empty_result())
  }

  log_cell <- do.call(rbind, rows)
  log_cell <- log_cell[is.finite(log_cell$score_raw), , drop = FALSE]
  if (!nrow(log_cell)) {
    warning("tune_w1_by_q: all scores non-finite; check `metric`/`stat`.", call. = FALSE)
    return(empty_result())
  }

  ## ---- standardise across the w1 grid within each (q, signal) cell ---------
  log_cell$score_std <- NA_real_
  key <- paste(log_cell$q, log_cell$signal, sep = "|")

  for (kk in unique(key)) {
    idx <- which(key == kk)
    x <- log_cell$score_raw[idx]

    z <- switch(standardize,
      none = x,
      zscore = {
        s <- stats::sd(x)
        ## A cell where every w1 scores the same carries no signal about w1;
        ## setting it to 0 makes it contribute nothing to the aggregate rather
        ## than producing NaN or an arbitrary sign.
        if (!is.finite(s) || s < eps) rep(0, length(x)) else (x - mean(x)) / s
      },
      minmax = {
        rg <- range(x)
        if (!is.finite(diff(rg)) || diff(rg) < eps) rep(0, length(x))
        else (x - rg[1L]) / diff(rg)
      })

    log_cell$score_std[idx] <- z
  }

  ## ---- aggregate over signal levels, then pick the best w1 per q -----------
  agg_fun <- switch(agg_signal, mean = base::mean, min = base::min,
                    median = stats::median)
  log_agg <- stats::aggregate(score_std ~ q + w1_idx + w1, data = log_cell,
                              FUN = function(v) agg_fun(v, na.rm = TRUE))

  best_w1 <- stats::setNames(rep(NA_real_, length(qc)), qc)
  best_score <- stats::setNames(rep(NA_real_, length(qc)), qc)
  best_X <- stats::setNames(vector("list", length(qc)), qc)
  best_scr <- stats::setNames(vector("list", length(qc)), qc)

  for (q in q_levels) {
    sub <- log_agg[log_agg$q == q & is.finite(log_agg$score_std), , drop = FALSE]
    if (!nrow(sub)) next
    j <- which.max(sub$score_std)          # metrics here are higher-is-better
    i_star <- sub$w1_idx[j]

    best_w1[as.character(q)] <- sub$w1[j]
    best_score[as.character(q)] <- sub$score_std[j]
    best_X[[as.character(q)]] <- X_store[[i_star]]
    best_scr[[as.character(q)]] <- scr_store[[i_star]]
  }

  list(best_w1 = best_w1, best_score = best_score,
       best_X = best_X, best_screening = best_scr,
       log_cell = log_cell, log_agg = log_agg)
}
