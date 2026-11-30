## =============================================================================
##  08_scenario.R -- one simulation scenario, end to end
##
##  This is the single entry point. It replaces the two legacy functions
##  `run_scenari_new` (main comparison) and `run_scenario_new` (weight tuning),
##  which shared most of their bodies. The difference between the two
##  experiments is now entirely in the control list:
##
##    main comparison   screening = NULL, tuning = NULL, fixed (w1, w2)
##    weight tuning     screening and tuning both supplied
##
##  Output: one row per (replication, method), columns
##    scn, method, rep  identifiers
##    <diagnostics>     from design_diagnostics()
##    <screening>       from evaluate_screening_wide(), when enabled
##    <search cost>     from search_cost()
##    w1_used, w2_used, w1_tuned, score_tuned
## =============================================================================


## -----------------------------------------------------------------------------
## Method specification
## -----------------------------------------------------------------------------

#' Declare one method to compare
#'
#' @param name output label, e.g. "CE_phi".
#' @param type "construct" (a heuristic construction) or "ce" (local search).
#' @param source construction name, for type "construct".
#' @param criterion criterion name, for type "ce".
#' @param ... CE control overrides for this method only, e.g.
#'   `max_eval_per_row = 100`, `max_pass = 10`. Expensive criteria need these;
#'   putting them on the method rather than globally keeps the cheap criteria at
#'   full enumeration.
method_spec <- function(name, type = c("construct", "ce"),
                        source = NULL, criterion = NULL, ...) {
  type <- match.arg(type)
  if (type == "construct" && is.null(source)) stop("construct method needs `source`")
  if (type == "ce" && is.null(criterion)) stop("ce method needs `criterion`")
  list(name = name, type = type, source = source, criterion = criterion,
       overrides = list(...))
}

#' Default CE controls
#'
#' `max_eval_per_row = NULL` means all k(p-k) within-row swaps are scored, which
#' is affordable for the counts-only criteria. `nstart = 1` matches the archived
#' runs; raise it to trade compute for a better local optimum.
ce_control <- function(nstart = 1L, init = "rep_pair", alpha = 1.0,
                       max_pass = 20L, max_eval_per_row = NULL,
                       improve_tol = 1e-8) {
  list(nstart = nstart, init = init, alpha = alpha, max_pass = max_pass,
       max_eval_per_row = max_eval_per_row, improve_tol = improve_tol)
}


## -----------------------------------------------------------------------------
## Scenario runner
## -----------------------------------------------------------------------------

#' Run all replications of one (n, p, k) scenario
#'
#' Seeding. Everything is addressed by (seed_base, job_id, rep, stream), so any
#' single replication can be reproduced on its own, and results do not depend on
#' how the jobs were distributed over workers. Within a replication:
#'   - the screening plan and the diagnostic subsets are drawn ONCE and shared by
#'     every method, making method contrasts paired;
#'   - each method draws its CE start from its own stream, so adding or removing
#'     a method does not shift the others.
#'
#' @param methods list of `method_spec` entries.
#' @param R number of replications.
#' @param w1,w2 Phi_BCD weights for the fixed-weight methods.
#' @param phi_scaling "paper" or "legacy"; see `phi_coefs`.
#' @param ce_ctrl defaults from `ce_control`.
#' @param diag_ctrl defaults from `diag_control`.
#' @param screening NULL, or a list of arguments for `make_screening_plan`
#'   (B, q_levels, signal_levels, sigma, mu, nfolds).
#' @param tuning NULL, or a list of arguments for `tune_w1_by_q`
#'   (w1_grid, metric, stat, agg_signal, standardize). Requires `screening`.
#' @param job_id integer identifying this scenario in the grid.
#' @param seed_base study-level seed.
#'
#' @return data.frame, one row per (replication, method).
run_scenario <- function(n, p, k,
                         methods,
                         R = 30L,
                         w1 = 1, w2 = 1, phi_scaling = "paper",
                         ce_ctrl = ce_control(),
                         diag_ctrl = diag_control(),
                         screening = NULL,
                         tuning = NULL,
                         job_id = 1L,
                         seed_base = 321L,
                         verbose = TRUE) {

  check_npk(n, p, k)
  if (!is.null(tuning) && is.null(screening)) {
    stop("tuning requires a screening plan", call. = FALSE)
  }

  scn <- sprintf("n%d_p%d_k%d", n, p, k)
  rows <- list()

  for (rep_id in seq_len(R)) {
    if (verbose) log_msg("[", scn, "] replication ", rep_id, "/", R)

    ## ---- shared per-replication randomness --------------------------------
    diag_seed <- stream_seed(seed_base, job_id, rep_id, "diag")

    plan <- NULL
    if (!is.null(screening)) {
      plan <- do.call(make_screening_plan, c(
        list(n = n, p = p, k = k,
             seed = stream_seed(seed_base, job_id, rep_id, "plan")),
        screening))
    }

    ## ---- one row assembler, shared by fixed and tuned methods -------------
    make_row <- function(X, label, w1_used, w2_used,
                         screening_row = NULL,
                         w1_tuned = NA_real_, score_tuned = NA_real_) {

      if (is.null(screening_row) && !is.null(plan)) {
        screening_row <- evaluate_screening_wide(X, plan)
      }

      values <- c(
        design_diagnostics(X, k, w1 = w1_used, w2 = w2_used,
                           phi_scaling = phi_scaling,
                           control = diag_ctrl, seed = diag_seed),
        if (is.null(screening_row)) NULL else unlist(screening_row),
        search_cost(X),
        w1_used = w1_used, w2_used = w2_used,
        w1_tuned = w1_tuned, score_tuned = score_tuned)

      ## Identifiers are kept apart from the numeric payload. Binding them into
      ## one vector would coerce every metric to character and back, losing
      ## precision on quantities such as lam_min that can be very small.
      list(id = data.frame(scn = scn, method = label, rep = rep_id,
                           stringsAsFactors = FALSE),
           values = as.numeric(values),
           names = names(values))
    }

    ## ---- fixed-weight methods ---------------------------------------------
    for (m in methods) {
      X <- if (m$type == "construct") {
        with_seed(stream_seed(seed_base, job_id, rep_id, m$name),
                  construct_design(m$source, n, p, k, alpha = ce_ctrl$alpha))
      } else {
        ctl <- utils::modifyList(ce_ctrl, m$overrides)
        multi_start_ce(n, p, k, criterion = m$criterion,
                       nstart = ctl$nstart, init = ctl$init, alpha = ctl$alpha,
                       w1 = w1, w2 = w2, phi_scaling = phi_scaling,
                       max_pass = ctl$max_pass,
                       max_eval_per_row = ctl$max_eval_per_row,
                       improve_tol = ctl$improve_tol,
                       seed = stream_seed(seed_base, job_id, rep_id, m$name))
      }

      rows[[length(rows) + 1L]] <- make_row(X, m$name, w1, w2)
    }

    ## ---- tuned Phi_BCD, one design and one row per projection order -------
    if (!is.null(tuning)) {
      tuned <- do.call(tune_w1_by_q, c(
        list(n = n, p = p, k = k, screen_plan = plan, ce_ctrl = ce_ctrl,
             phi_scaling = phi_scaling,
             seed_base = stream_seed(seed_base, job_id, rep_id, "tune"),
             verbose = FALSE),
        tuning))

      for (q in plan$q_levels) {
        qk <- as.character(q)
        Xq <- tuned$best_X[[qk]]
        if (is.null(Xq)) next

        rows[[length(rows) + 1L]] <- make_row(
          Xq, paste0("CE_phi_tuned_q", q),
          w1_used = tuned$best_w1[[qk]], w2_used = 1,
          screening_row = tuned$best_screening[[qk]],
          w1_tuned = tuned$best_w1[[qk]],
          score_tuned = tuned$best_score[[qk]])
      }
    }
  }

  ## ---- assemble -----------------------------------------------------------
  ## Column names can differ between rows only if a diagnostic or screening
  ## block returned a varying key set, which the fixed-key contract forbids.
  ## Check explicitly rather than let rbind align by position and silently
  ## mislabel columns.
  keys <- rows[[1L]]$names
  bad <- which(!vapply(rows, function(r) identical(r$names, keys), logical(1L)))
  if (length(bad)) {
    stop("run_scenario: row ", bad[1L], " (", rows[[bad[1L]]]$id$method,
         ") returned a different column set from the first row; ",
         "a diagnostic block is not honouring its fixed-key contract.",
         call. = FALSE)
  }

  vals <- matrix(unlist(lapply(rows, `[[`, "values")),
                 nrow = length(rows), byrow = TRUE,
                 dimnames = list(NULL, keys))

  df <- cbind(do.call(rbind, lapply(rows, `[[`, "id")),
              as.data.frame(vals, stringsAsFactors = FALSE))

  attr(df, "config") <- list(
    n = n, p = p, k = k, R = R, w1 = w1, w2 = w2, phi_scaling = phi_scaling,
    ce_ctrl = ce_ctrl, diag_ctrl = diag_ctrl,
    screening = screening, tuning = tuning,
    job_id = job_id, seed_base = seed_base)

  df
}


## -----------------------------------------------------------------------------
## Scenario grid
## -----------------------------------------------------------------------------

#' Build the (n, p, k) grid from the paper's factor settings
#'
#' n = round((n/p) * p) and k = round((k/p) * p), matching Section 5.1.
#'
#' NOTE ON k AT k/p = 0.5. The archived runs used k = p/2 - 1 rather than p/2 at
#' the weak-constraint level, and the plotting layer maps that back to a nominal
#' ratio of 0.5. Set `k_half_minus_one = TRUE` to reproduce those runs exactly;
#' the default follows the definition printed in the paper. Whichever you pick,
#' make the paper and the code agree.
make_scenario_grid <- function(p_set = c(20, 40, 60, 80),
                               n_over_p = c(1.5, 3),
                               k_over_p = c(0.1, 0.25, 0.5),
                               k_half_minus_one = FALSE) {

  g <- expand.grid(p = p_set, n_over_p = n_over_p, k_over_p = k_over_p,
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

  g$n <- as.integer(round(g$n_over_p * g$p))
  g$k <- as.integer(round(g$k_over_p * g$p))
  if (k_half_minus_one) {
    at_half <- abs(g$k_over_p - 0.5) < 1e-8
    g$k[at_half] <- as.integer(g$p[at_half] / 2 - 1)
  }

  g <- g[g$k >= 1 & g$k <= g$p, , drop = FALSE]
  g <- g[order(g$p, g$n, g$k), , drop = FALSE]
  g$job_id <- seq_len(nrow(g))
  rownames(g) <- NULL
  g[, c("job_id", "p", "n", "k", "n_over_p", "k_over_p")]
}
