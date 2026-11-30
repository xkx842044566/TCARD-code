## =============================================================================
##  scripts/summarise_results.R -- results -> tidy tables
##
##  Loaded by the plotting code with source(); defines functions only, runs
##  nothing on load.
##
##  Reading the results:
##    load_results(dir)            all RDS in a directory, row-bound
##    summarise_metrics(df, ...)   mean / sd / t-interval per cell
##    rename_legacy_columns(df)    old column names, for the pre-existing plots
##
##  Source the library first: this file calls b_efficiency(), parse_num_tag()
##  and CRITERIA from R/.
##
##      for (f in sort(list.files("R", pattern = "[.]R$", full.names = TRUE))) source(f)
##      source("scripts/summarise_results.R")
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})


#' Load every result file in a directory
#'
#' Job metadata (job_id, n, p, k, n_over_p, k_over_p) is written into each RDS
#' by the driver, so nothing has to be parsed back out of file names. The legacy
#' scripts recovered these from the file name with a regular expression, which
#' silently produced NA whenever a naming convention shifted between runs.
#'
#' @param dir directory of RDS files.
#' @param add_derived attach the efficiency metrics (see `add_derived_metrics`).
load_results <- function(dir, add_derived = TRUE) {
  paths <- list.files(dir, pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)
  paths <- paths[!grepl("_manifest\\.rds$", paths)]
  if (!length(paths)) stop("no result files under: ", dir, call. = FALSE)

  df <- dplyr::bind_rows(lapply(paths, function(f) {
    d <- readRDS(f)
    d$source_file <- basename(f)
    d
  }))

  required <- c("method", "rep", "n", "p", "k")
  missing <- setdiff(required, names(df))
  if (length(missing)) {
    stop("results are missing required columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  if (add_derived) df <- add_derived_metrics(df)
  df
}


#' Attach metrics derived from the stored quantities
#'
#' B1- and B2-efficiency are computed here rather than stored, because they
#' depend only on (B1, B2, n, p, k) and the reference definition is something a
#' reader may want to vary. `b_efficiency` from R/01_structure.R is the single
#' definition; this wrapper only vectorises it, so the simulation and the tables
#' cannot drift apart.
#'
#' Also adds the log-determinant SNR used in the projection panels.
add_derived_metrics <- function(df) {
  if (all(c("B1", "B2") %in% names(df)) && !all(c("B1_eff", "B2_eff") %in% names(df))) {
    eff <- t(mapply(function(B1, B2, n, p, k) b_efficiency(B1, B2, n, p, k),
                    df$B1, df$B2, df$n, df$p, df$k))
    df$B1_eff <- eff[, "B1_eff"]
    df$B2_eff <- eff[, "B2_eff"]
  }

  for (q in c(3, 4, 5)) {
    m <- paste0("proj_q", q, "_logdet_mean")
    s <- paste0("proj_q", q, "_logdet_sd")
    if (all(c(m, s) %in% names(df))) {
      df[[paste0("proj_q", q, "_logdet_SNR")]] <- log(df[[m]] / df[[s]])
    }
  }

  ## Nominal ratios for faceting. k/p is recorded by the driver; recompute only
  ## if an older file lacks it.
  if (!"n_over_p" %in% names(df)) df$n_over_p <- df$n / df$p
  if (!"k_over_p" %in% names(df)) df$k_over_p <- df$k / df$p

  df
}


#' Mean, sd and t-based confidence interval for a metric within a cell
mean_sd_ci <- function(x, conf = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) return(tibble::tibble(nrep = 0L, mean = NA_real_, sd = NA_real_,
                                     ci_low = NA_real_, ci_high = NA_real_))
  m <- mean(x)
  if (n == 1L) return(tibble::tibble(nrep = 1L, mean = m, sd = NA_real_,
                                     ci_low = NA_real_, ci_high = NA_real_))
  s <- stats::sd(x)
  half <- stats::qt(1 - (1 - conf) / 2, df = n - 1L) * s / sqrt(n)
  tibble::tibble(nrep = n, mean = m, sd = s, ci_low = m - half, ci_high = m + half)
}


#' Long summary table: one row per (scenario, method, metric)
#'
#' @param metrics metric columns to summarise; defaults to every numeric column
#'   that is not an identifier.
summarise_metrics <- function(df, metrics = NULL, conf = 0.95) {
  id_cols <- c("scn", "source_file", "job_id", "method", "rep",
               "n", "p", "k", "n_over_p", "k_over_p",
               "w1_used", "w2_used", "w1_tuned", "score_tuned")

  if (is.null(metrics)) {
    metrics <- names(df)[vapply(df, is.numeric, logical(1L)) & !(names(df) %in% id_cols)]
  }
  metrics <- intersect(metrics, names(df))
  if (!length(metrics)) stop("no metric columns to summarise", call. = FALSE)

  df %>%
    tidyr::pivot_longer(dplyr::all_of(metrics),
                        names_to = "metric", values_to = "value") %>%
    dplyr::group_by(p, n, k, n_over_p, k_over_p, method, metric) %>%
    dplyr::summarise(mean_sd_ci(value, conf = conf), .groups = "drop") %>%
    dplyr::mutate(conf_level = conf)
}


#' Screening columns reshaped to one row per (q, signal)
#'
#' Turns `F1_main_mean_q3_D1p5` into columns metric / stat / q / signal / value,
#' which is the shape the weight-sensitivity figures need.
pivot_screening_long <- function(df, metric = "F1_main", stat = "mean") {
  pat <- paste0("^", metric, "_", stat, "_q([0-9]+)_D([0-9p]+)$")
  cols <- grep(pat, names(df), value = TRUE)
  if (!length(cols)) stop("no columns match: ", pat, call. = FALSE)

  key <- do.call(rbind, lapply(cols, function(nm) {
    m <- regmatches(nm, regexec(pat, nm))[[1L]]
    data.frame(name = nm, q = as.integer(m[2L]), signal = parse_num_tag(m[3L]),
               stringsAsFactors = FALSE)
  }))

  df %>%
    dplyr::select(dplyr::any_of(c("method", "rep", "p", "n", "k",
                                  "n_over_p", "k_over_p", "w1_tuned")),
                  dplyr::all_of(cols)) %>%
    tidyr::pivot_longer(dplyr::all_of(cols), names_to = "name", values_to = "value") %>%
    dplyr::left_join(key, by = "name") %>%
    dplyr::mutate(metric = metric, stat = stat) %>%
    dplyr::select(-name)
}


#' Rename new columns back to the legacy names used by the existing plot scripts
#'
#' Kept as a shim rather than as the storage format: the new names say what the
#' quantity is, and `ga_*` in particular was misleading once the genetic
#' algorithm was dropped. Apply this immediately after `load_results()` if you
#' would rather not touch `draw_table_lineplot.R` and `drawplot_tunew1.R`.
#'
#'   V1           -> rep_imbalance     raw replication dispersion sum
#'   V2           -> conc_disp         raw concurrence dispersion sum
#'   obj_phi      -> obj_phiold        Phi_BCD, Eq. (14)
#'   time_*_sec   -> ga_*time_sec      search wall clock
#'   n_starts     -> ga_iters
#'   best_obj     -> ga_best_score
#'   k_over_p     -> k_ratio
#'
#' The legacy `obj_phi` column held the hinged variant that never drove the
#' search; it has no counterpart here and is simply absent.
rename_legacy_columns <- function(df) {
  map <- c(rep_imbalance   = "V1",
           conc_disp       = "V2",
           obj_phiold      = "obj_phi",
           ga_totaltime_sec = "time_total_sec",
           ga_avgtime_sec  = "time_avg_sec",
           ga_iters        = "n_starts",
           ga_best_score   = "best_obj",
           k_ratio         = "k_over_p")

  for (new_name in names(map)) {
    old <- map[[new_name]]
    if (old %in% names(df) && !(new_name %in% names(df))) {
      df[[new_name]] <- df[[old]]
    }
  }
  df
}


## -----------------------------------------------------------------------------
## Metric groups used by the paper figures
## -----------------------------------------------------------------------------

METRIC_GROUPS <- list(
  in_paper    = c("B1_eff", "B2_eff", "trC2", "lam_min",
                  "proj_q3_logdet_mean", "proj_q4_logdet_mean",
                  "proj_q5_logdet_mean", "time_total_sec"),
  structural  = c("B1_eff", "B2_eff", "V1", "V2", "V1_per_count", "V2_per_count"),
  spectral    = c("trC", "trC2", "lam_min", "lam_max", "cond", "rank_pos"),
  projection  = c("proj_q3_logdet_mean", "proj_q4_logdet_mean", "proj_q5_logdet_mean",
                  "proj_q3_logdet_SNR", "proj_q4_logdet_SNR", "proj_q5_logdet_SNR"),
  criteria    = paste0("obj_", names(CRITERIA)),
  cost        = c("time_total_sec", "time_avg_sec", "passes", "accepted_swaps")
)

#' Method display order used in the paper figures
#'
#' greedy_rep is excluded: it is far worse than the rest and compresses the
#' y-axis, as noted in Section 5.2. It remains in the results files.
METHODS_IN_PAPER <- c("CE_phi", "CE_V1", "CE_V2", "CE_Essq", "CE_phip",
                      "CE_maximin", "CE_minimax", "greedy_rep_pair")
