#!/usr/bin/env Rscript
## =============================================================================
##  scripts/plot_tuning_figure.R -- weight-tuning figure (paper Section 5.4.2)
##
##  Four quadrants, each showing relative improvement over Greedy-Rep-Pair:
##
##      F1        Precision
##      Recall    MSE
##
##  Within each quadrant: rows are the projection order q, columns are p at a
##  fixed n/p budget, and the x axis is the signal amplitude nu of Eq. (28).
##  One figure per k/p level.
##
##  The CE_phi series is the ORACLE q-AWARE one. The run produced a separate
##  design per projection order, named CE_phi_tuned_q2 ... CE_phi_tuned_q5, and
##  each is shown only in its own q row: the q=3 row uses the design tuned at
##  q=3, and so on. That is the whole point of the experiment, and it is why
##  CE_phi cannot simply be read off a single column.
##
##  Usage
##    Rscript scripts/plot_tuning_figure.R --dir=results/exp2 --out=figures
##
##    --dir          directory of exp2 .rds files
##    --out          output directory                            [figures]
##    --np           n/p budget                                  [1.5]
##    --k            k/p levels, comma separated                 [0.1,0.25,0.5]
##    --q            projection orders (rows)                    [2,3,4,5]
##    --stat         per-cell statistic: mean, SNR, q0p1         [mean]
##    --convention   sign convention for MSE, see below     [as_published]
##    --tag          string put into the output file names       [tuning]
##
##  Sign convention for MSE
##    The other three metrics are higher-is-better, MSE is lower-is-better.
##    The published figure applied the higher-is-better formula to all four, so
##    in the MSE quadrant a NEGATIVE value is the good outcome even though the
##    axis is labelled "relative improvement". `--convention=as_published`
##    reproduces that. `--convention=directional` flips the sign of the MSE
##    quadrant so that positive means better in every panel, which is easier to
##    read but no longer matches the printed figure. Pick one and make the
##    caption say the same thing.
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})

## Two dependencies, both resolved from this script's own location:
##   R/            for fmt_num_tag() and parse_num_tag(), used to encode and
##                 decode the q/D tags in the screening column names
##   plot_main_figure.R  for load_designs() and the shared colour and label
##                 tables. That script defines functions only unless it is run
##                 directly, so sourcing it draws nothing.
local({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  d <- if (length(fa)) normalizePath(dirname(sub("^--file=", "", fa[1L]))) else getwd()
  pkg_root <- normalizePath(file.path(d, ".."))

  source(file.path(d, "load_library.R"))
  load_tcard_library(pkg_root, quiet = TRUE)
  source(file.path(d, "plot_main_figure.R"))
})

## Fail here with a clear message rather than deep inside a file name format.
for (fn in c("fmt_num_tag", "parse_num_tag", "load_designs",
             "METHOD_COLORS", "METHOD_LABELS")) {
  if (!exists(fn)) {
    stop("could not load '", fn, "'. Run this script from the package, with R/ ",
         "and scripts/ intact.", call. = FALSE)
  }
}

HAVE_GGH4X     <- requireNamespace("ggh4x", quietly = TRUE)
HAVE_PATCHWORK <- requireNamespace("patchwork", quietly = TRUE)


## =============================================================================
##  1. What the figure shows
## =============================================================================

TUNING_BASELINE <- "greedy_rep_pair"

TUNING_METHODS <- c("CE_phi", "CE_V1", "CE_V2", "CE_Essq",
                    "CE_phip", "CE_maximin", "CE_minimax")

## The four quadrants, in reading order. `higher_better` records the true
## direction of each metric; whether it is honoured depends on --convention.
TUNING_METRICS <- list(
  list(base = "F1_main",   title = "F1",        higher_better = TRUE),
  list(base = "Prec_main", title = "Precision", higher_better = TRUE),
  list(base = "Rec_main",  title = "Recall",    higher_better = TRUE),
  list(base = "MSE_mu",    title = "MSE",       higher_better = FALSE)
)


## =============================================================================
##  2. Build the plotting table for one metric
## =============================================================================

#' Locate the wide screening columns and decode their (q, nu) tags
#'
#' Column names look like `F1_main_mean_q3_D1p5`; the D tag encodes nu with the
#' decimal point written as "p".
tuning_columns <- function(df, metric_base, stat) {
  pat <- paste0("^", metric_base, "_", stat, "_q([0-9]+)_D([0-9p]+)$")
  cols <- grep(pat, names(df), value = TRUE)
  if (!length(cols)) {
    stop("no columns match ", pat, "\n  available example: ",
         paste(head(grep(paste0("^", metric_base), names(df), value = TRUE), 3),
               collapse = ", "), call. = FALSE)
  }
  do.call(rbind, lapply(cols, function(nm) {
    m <- regmatches(nm, regexec(pat, nm))[[1L]]
    data.frame(metric = nm, q = as.integer(m[2L]), signal = parse_num_tag(m[3L]),
               stringsAsFactors = FALSE)
  }))
}

#' Percentage improvement over the baseline, per (q, nu, p)
#'
#' The relative transform is applied WITHIN a replication and only then averaged
#' across replications, because the baseline varies replication to replication:
#' averaging first would compare each method's mean against a baseline mean drawn
#' from different noise realisations.
build_tuning_table <- function(df, metric_base, stat = "mean",
                               p_keep = c(20, 40, 60, 80),
                               np_keep = 1.5, k_keep = 0.25,
                               q_levels = c(2, 3, 4, 5),
                               signal_levels = NULL,
                               higher_better = TRUE, eps = 1e-10) {

  map_tbl <- tuning_columns(df, metric_base, stat)
  map_tbl <- map_tbl[map_tbl$q %in% q_levels, , drop = FALSE]
  if (!is.null(signal_levels)) {
    map_tbl <- map_tbl[map_tbl$signal %in% signal_levels, , drop = FALSE]
  }
  if (!nrow(map_tbl)) stop("no columns left after filtering q / signal", call. = FALSE)

  ## CE_phi is assembled from the per-q tuned designs; every other method has a
  ## single design used in all q rows.
  tuned <- grep("^CE_phi_tuned_q[0-9]+$", unique(df$method), value = TRUE)
  if (!length(tuned)) {
    stop("no CE_phi_tuned_q* methods found. This directory does not look like ",
         "an exp2 (weight tuning) run.", call. = FALSE)
  }
  wanted <- unique(c(setdiff(TUNING_METHODS, "CE_phi"), TUNING_BASELINE, tuned))

  d0 <- df %>%
    filter(method %in% wanted,
           p %in% p_keep,
           abs(n_over_p - np_keep) < 1e-8,
           abs(k_ratio - k_keep) < 1e-6) %>%
    select(method, rep, p, n_over_p, k_ratio, all_of(map_tbl$metric))

  if (!nrow(d0)) {
    stop("no rows for p in {", paste(p_keep, collapse = ","), "}, n/p = ",
         np_keep, ", k/p = ", k_keep, call. = FALSE)
  }

  long <- d0 %>%
    pivot_longer(all_of(map_tbl$metric), names_to = "metric", values_to = "value") %>%
    left_join(map_tbl, by = "metric") %>%
    filter(is.finite(value)) %>%
    ## Oracle matching: a tuned design appears only in the q row it was tuned for.
    mutate(method_q = suppressWarnings(
             as.integer(sub("^CE_phi_tuned_q", "", method)))) %>%
    filter(is.na(method_q) | method_q == q) %>%
    mutate(method = ifelse(is.na(method_q), method, "CE_phi")) %>%
    select(-method_q)

  ## Relative improvement within each replication.
  out <- long %>%
    group_by(rep, p, q, signal) %>%
    mutate(base = value[method == TUNING_BASELINE][1L]) %>%
    ungroup() %>%
    filter(is.finite(base), method != TUNING_BASELINE) %>%
    mutate(rel_imp = if (higher_better) 100 * (value - base) / (abs(base) + eps)
                     else               100 * (base - value) / (abs(base) + eps)) %>%
    group_by(p, q, signal, method) %>%
    summarise(nrep = dplyr::n(), rel_imp = mean(rel_imp, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(method  = factor(method, levels = TUNING_METHODS),
           q_lab   = factor(paste0("q=", q), levels = paste0("q=", sort(q_levels))),
           col_lab = factor(sprintf("p=%d; n/p=%s", p, format(np_keep)),
                            levels = sprintf("p=%d; n/p=%s", sort(p_keep),
                                             format(np_keep)))) %>%
    filter(!is.na(method))

  attr(out, "signal_levels") <- sort(unique(map_tbl$signal))
  out
}


## =============================================================================
##  3. One quadrant
## =============================================================================

plot_tuning_panel <- function(tbl, title, signal_levels = NULL,
                              x_symbol = "nu", show_legend = TRUE) {

  if (is.null(signal_levels)) signal_levels <- attr(tbl, "signal_levels")
  labs_parsed <- setNames(parse(text = METHOD_LABELS[TUNING_METHODS]), TUNING_METHODS)

  facets <- if (HAVE_GGH4X) {
    ## independent = "y" gives every panel its own scale, which these need:
    ## improvements range from a fraction of a percent to tens of percent.
    ggh4x::facet_grid2(rows = vars(q_lab), cols = vars(col_lab),
                       scales = "free_y", independent = "y",
                       drop = FALSE, switch = "y")
  } else {
    facet_grid(rows = vars(q_lab), cols = vars(col_lab),
               scales = "free_y", switch = "y")
  }

  ggplot(tbl, aes(signal, rel_imp, color = method, group = method)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25) +
    ## Competitors first, CE_phi last, so the proposed method stays visible
    ## wherever the series overlap.
    geom_line(data = filter(tbl, method != "CE_phi"), linewidth = 0.25, alpha = 0.95) +
    geom_point(data = filter(tbl, method != "CE_phi"), size = 1, alpha = 0.95) +
    geom_line(data = filter(tbl, method == "CE_phi"), linewidth = 0.35) +
    geom_point(data = filter(tbl, method == "CE_phi"), size = 1.1) +
    facets +
    scale_color_manual(values = METHOD_COLORS, breaks = TUNING_METHODS,
                       labels = labs_parsed[TUNING_METHODS],
                       name = "method", drop = FALSE) +
    scale_x_continuous(breaks = signal_levels) +
    labs(title = title,
         x = if (identical(x_symbol, "nu")) expression(nu ~ "value")
             else expression(rho ~ "value"),
         y = "Relative improvement vs greedy_rep_pair (%)") +
    theme_bw(base_size = 9) +
    theme(legend.position = if (show_legend) "bottom" else "none",
          plot.title = element_text(face = "bold", size = 10, hjust = 0),
          strip.placement = "outside",
          strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, size = 9, face = "bold"),
          strip.text.x = element_text(size = 9, face = "bold"),
          panel.grid.minor = element_blank(),
          panel.spacing.x = unit(0.6, "lines"),
          panel.spacing.y = unit(0.6, "lines"))
}


## =============================================================================
##  4. The four-quadrant figure for one k/p level
## =============================================================================

plot_tuning_figure <- function(df, k_keep, np_keep = 1.5,
                               p_keep = c(20, 40, 60, 80),
                               q_levels = c(2, 3, 4, 5),
                               stat = "mean",
                               convention = c("as_published", "directional"),
                               x_symbol = "nu",
                               out_pdf = NULL, width = 16, height = 10) {

  convention <- match.arg(convention)

  panels <- lapply(TUNING_METRICS, function(m) {
    ## "as_published" applies the higher-is-better formula to every metric,
    ## including MSE; see the header note on what that means for reading it.
    hb <- if (convention == "as_published") TRUE else m$higher_better
    tbl <- build_tuning_table(df, m$base, stat = stat, p_keep = p_keep,
                              np_keep = np_keep, k_keep = k_keep,
                              q_levels = q_levels, higher_better = hb)
    ttl <- if (convention == "as_published" && !m$higher_better)
      paste0(m$title, "  (lower is better: negative = improvement)") else m$title
    plot_tuning_panel(tbl, ttl, x_symbol = x_symbol)
  })

  tables <- lapply(seq_along(TUNING_METRICS), function(i) {
    transform(panels[[i]]$data, metric = TUNING_METRICS[[i]]$title)
  })
  tbl_all <- do.call(rbind, tables)

  if (HAVE_PATCHWORK) {
    fig <- patchwork::wrap_plots(panels, ncol = 2) +
      patchwork::plot_layout(guides = "collect") &
      theme(legend.position = "bottom")
    if (!is.null(out_pdf)) {
      ggsave(out_pdf, fig, width = width, height = height, device = cairo_pdf)
      message("wrote ", out_pdf)
    }
  } else {
    fig <- panels
    if (!is.null(out_pdf)) {
      grDevices::cairo_pdf(out_pdf, width = width / 2, height = height / 2,
                           onefile = TRUE)
      on.exit(grDevices::dev.off(), add = TRUE)
      for (g in panels) print(g)
      message("wrote ", out_pdf, " (4 pages; install patchwork for the 2x2 layout)")
    }
  }

  list(figure = fig, table = tbl_all)
}


## =============================================================================
##  5. Command line
## =============================================================================

if (sys.nframe() == 0L) {

  args <- commandArgs(trailingOnly = TRUE)
  arg_get <- function(k, d = NULL) {
    h <- grep(paste0("^--", k, "="), args, value = TRUE)
    if (!length(h)) d else sub(paste0("^--", k, "="), "", h[1L])
  }
  as_nums <- function(s) as.numeric(strsplit(s, ",")[[1L]])

  in_dir  <- arg_get("dir")
  out_dir <- arg_get("out", "figures")
  np_keep <- as.numeric(arg_get("np", "1.5"))
  k_levels <- as_nums(arg_get("k", "0.1,0.25,0.5"))
  q_levels <- as.integer(as_nums(arg_get("q", "2,3,4,5")))
  stat    <- arg_get("stat", "mean")
  conv    <- arg_get("convention", "as_published")
  tag     <- arg_get("tag", "tuning")

  if (is.null(in_dir) || !dir.exists(in_dir)) {
    stop("--dir must point at a directory of exp2 .rds files", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (!HAVE_GGH4X) {
    message("ggh4x is not installed: panels within a row will share a y scale.\n",
            "  install.packages('ggh4x') to match the published figure.")
  }

  df <- load_designs(in_dir, w1type_keep = NA)
  message("methods present: ", paste(sort(unique(df$method)), collapse = ", "))

  for (kk in k_levels) {
    out_pdf <- file.path(out_dir, sprintf("%s_k%s_np%s.pdf", tag,
                                          fmt_num_tag(kk), fmt_num_tag(np_keep)))
    res <- tryCatch(
      plot_tuning_figure(df, k_keep = kk, np_keep = np_keep,
                         q_levels = q_levels, stat = stat,
                         convention = conv, out_pdf = out_pdf),
      error = function(e) { message("k/p = ", kk, ": ", conditionMessage(e)); NULL })

    if (!is.null(res)) {
      out_csv <- sub("\\.pdf$", ".csv", out_pdf)
      write.csv(res$table, out_csv, row.names = FALSE)
      message("wrote ", out_csv)
    }
  }
}
