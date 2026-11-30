#!/usr/bin/env Rscript
## =============================================================================
##  scripts/plot_main_figure.R -- main-text line plot (paper Figures 2 and 3)
##
##  Relative improvement over Greedy-Rep-Pair, for five metrics, across the
##  three constraint levels k/p in {0.10, 0.25, 0.50}.
##
##  Layout, one row per k/p level:
##    facets left to right   B1-eff, B2-eff, avg logdet(C_J) at q = 3, 4, 5
##    x axis                 p = 20, 40, 60, 80, packed into one block per n/p
##                           budget with a gap and a divider between blocks
##    y = 0                  Greedy-Rep-Pair, the reference, drawn as a dashed
##                           line rather than as a series
##
##  Usage
##    Rscript scripts/plot_main_figure.R --dir=<results dir> --out=figures/
##
##    --dir      directory of .rds result files (archived or freshly produced)
##    --out      output directory                          [figures]
##    --np       n/p budget: 1.5, 3, or "all" for both     [1.5]
##    --tag      string put into the output file names     [main]
##    --w1type   weight arm to keep from archived files    [one]
##    --clip     clip each facet to its central 96%, for when one method's
##               excursion flattens the rest               [off]
##
##  Writes <out>/relimp_<tag>_np<np>.pdf and the table behind it as .csv.
##
##  Sourcing this file instead of running it defines the functions without
##  drawing anything, so the pieces can be reused interactively.
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})

## patchwork only stacks the k/p rows into one figure and collects the legend.
## It is not worth failing over, so the assembly step falls back to gridExtra
## and then to a multi-page PDF, one page per k/p level. The panels themselves
## are identical in all three cases.
HAVE_PATCHWORK <- requireNamespace("patchwork", quietly = TRUE)
HAVE_GRIDEXTRA <- requireNamespace("gridExtra", quietly = TRUE)


## =============================================================================
##  1. What the figure shows
##
##  Changing the figure means changing these five objects and nothing else.
## =============================================================================

REF_METHOD <- "greedy_rep_pair"          # the 0% reference line

## Series drawn, in legend order. Greedy-Rep-Pair is the reference and so is
## deliberately absent; Greedy-Rep is omitted because it is far enough behind to
## compress the y-axis and hide the differences among the CE variants.
METHOD_LEVELS <- c("CE_phi", "CE_V1", "CE_V2", "CE_Essq",
                   "CE_phip", "CE_maximin", "CE_minimax")

METHOD_COLORS <- c(
  CE_phi     = "red",
  CE_V1      = "green",
  CE_V2      = "orange",
  CE_Essq    = "lightblue",
  CE_phip    = "blue",
  CE_maximin = "pink",
  CE_minimax = "purple"
)

## plotmath expressions, parsed for the legend
METHOD_LABELS <- c(
  CE_phi     = "CE[phi](BCD)",
  CE_V1      = "CE[V[1]]",
  CE_V2      = "CE[V[2]]",
  CE_Essq    = "CE[italic(E)[ss]^2]",
  CE_phip    = "CE[phi[p]]",
  CE_maximin = "CE[maximin]",
  CE_minimax = "CE[minimax]"
)

METRIC_LEVELS <- c("B1_eff", "B2_eff",
                   "proj_q3_logdet_mean", "proj_q4_logdet_mean", "proj_q5_logdet_mean")

METRIC_LABELS <- c(
  B1_eff              = "B[1]*'-eff'",
  B2_eff              = "B[2]*'-eff'",
  proj_q3_logdet_mean = "Avg~logdet~'('*C[J]*')'~(q==3)",
  proj_q4_logdet_mean = "Avg~logdet~'('*C[J]*')'~(q==4)",
  proj_q5_logdet_mean = "Avg~logdet~'('*C[J]*')'~(q==5)"
)

P_KEEP  <- c(20, 40, 60, 80)
KP_KEEP <- c(0.10, 0.25, 0.50)


## =============================================================================
##  2. Loading
## =============================================================================

#' Read every result file in a directory into one tidy frame
#'
#' Handles both layouts. Files written by the current driver already carry
#' n, p, k and the ratios as columns. Older files do not, so those are recovered
#' from the file name; this is the only place that parsing happens.
#'
#' @param w1type_keep for archived files that swept a weight arm, which arm to
#'   keep. The paper reports only "one" (w1 = w2 = 1). NA keeps everything.
load_designs <- function(dir, w1type_keep = "one") {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  files <- files[!grepl("manifest|job_index|inventory", basename(files))]
  if (!length(files)) stop("no .rds files under: ", dir, call. = FALSE)

  read_one <- function(path) {
    d <- readRDS(path)
    if (is.list(d) && !is.data.frame(d) && !is.null(d$df)) d <- d$df
    if (!is.data.frame(d) || !"method" %in% names(d)) return(NULL)
    if (!"rep" %in% names(d)) d$rep <- seq_len(nrow(d))

    if (!all(c("n", "p", "k") %in% names(d))) {
      m <- regmatches(basename(path), regexec("_n(\\d+)p(\\d+)k(\\d+)", basename(path)))[[1L]]
      if (length(m) < 4L) return(NULL)
      d$n <- as.integer(m[2L]); d$p <- as.integer(m[3L]); d$k <- as.integer(m[4L])
    }
    if (!"w1type" %in% names(d)) {
      m <- regmatches(basename(path), regexec("_w1type_([A-Za-z]+)", basename(path)))[[1L]]
      d$w1type <- if (length(m) > 1L) m[2L] else NA_character_
    }

    d$file <- basename(path)
    d
  }

  df <- bind_rows(Filter(Negate(is.null), lapply(files, read_one)))
  message("read ", length(files), " files, ", nrow(df), " rows")

  if (!is.na(w1type_keep) && any(!is.na(df$w1type))) {
    before <- nrow(df)
    df <- df[is.na(df$w1type) | df$w1type == w1type_keep, , drop = FALSE]
    message("kept w1type = '", w1type_keep, "': ", nrow(df), " of ", before, " rows")
  }

  df$n_over_p <- df$n / df$p

  ## The top constraint level was constructed as k = p/2 - 1, giving 0.45 at
  ## p = 20 and 0.475 at p = 40. Both are reported at the nominal 0.50, so the
  ## mapping is applied once, here, rather than in each filter downstream.
  df$k_ratio <- ifelse(df$k == (df$p / 2 - 1), 0.50, df$k / df$p)

  df
}

#' Attach B1- and B2-efficiency
#'
#' Efficiency is the value at perfect balance divided by the observed value, so
#' 1 is the best attainable aliasing structure under the cardinality constraint.
#' `b_efficiency()` from R/01_structure.R is the single definition; if the
#' library is not on the search path the same formula is used inline.
add_efficiencies <- function(df) {
  if (all(c("B1_eff", "B2_eff") %in% names(df))) return(df)
  if (!all(c("B1", "B2") %in% names(df))) {
    stop("results contain neither B1_eff/B2_eff nor B1/B2", call. = FALSE)
  }

  if (exists("b_efficiency", mode = "function")) {
    eff <- t(mapply(function(B1, B2, n, p, k) b_efficiency(B1, B2, n, p, k),
                    df$B1, df$B2, df$n, df$p, df$k))
    df$B1_eff <- eff[, "B1_eff"]
    df$B2_eff <- eff[, "B2_eff"]
  } else {
    rbar   <- df$n * df$k / df$p
    lambar <- df$n * df$k * (df$k - 1) / (df$p * (df$p - 1))
    B1_ref <- df$p * (df$n - 2 * rbar)^2 / df$n^2
    B2_ref <- choose(df$p, 2) * (df$n - 4 * rbar + 4 * lambar)^2 / df$n^2
    df$B1_eff <- (B1_ref + 1e-10) / (df$B1 + 1e-10)
    df$B2_eff <- (B2_ref + 1e-10) / (df$B2 + 1e-10)
  }
  df
}


## =============================================================================
##  3. Relative improvement
## =============================================================================

#' Percentage improvement over the reference method, per cell
#'
#' A cell is one (k/p, p, n/p, metric). Replications are averaged FIRST and the
#' ratio taken afterwards: the ratio of means, not the mean of ratios. The two
#' differ, and the ratio of means is the stabler summary when the reference is
#' small, which it is for B1-eff where every method sits near 1.
#'
#' `abs()` in the denominator keeps the sign meaningful for the log-determinant
#' metrics, which are negative.
build_relimp <- function(df, np_keep = NULL) {
  d <- df %>% filter(p %in% P_KEEP, k_ratio %in% KP_KEEP)
  if (!is.null(np_keep)) d <- d %>% filter(n_over_p %in% np_keep)

  missing <- setdiff(METRIC_LEVELS, names(d))
  if (length(missing)) stop("missing metric columns: ", paste(missing, collapse = ", "),
                            call. = FALSE)

  cells <- d %>%
    select(method, p, n_over_p, k_ratio, rep, all_of(METRIC_LEVELS)) %>%
    pivot_longer(all_of(METRIC_LEVELS), names_to = "metric", values_to = "value") %>%
    group_by(k_ratio, p, n_over_p, metric, method) %>%
    summarise(nrep = sum(is.finite(value)), value = mean(value, na.rm = TRUE),
              .groups = "drop")

  ref <- cells %>%
    filter(method == REF_METHOD) %>%
    select(k_ratio, p, n_over_p, metric, ref_value = value)

  if (!nrow(ref)) stop("reference method '", REF_METHOD, "' not found", call. = FALSE)

  cells %>%
    inner_join(ref, by = c("k_ratio", "p", "n_over_p", "metric")) %>%
    filter(method %in% METHOD_LEVELS) %>%
    mutate(rel_imp = 100 * (value - ref_value) / abs(ref_value),
           metric  = factor(metric, levels = METRIC_LEVELS),
           method  = factor(method, levels = METHOD_LEVELS))
}

#' Warn about cells the figure expects but the data does not have
#'
#' `filter(p %in% P_KEEP)` drops silently, so a gap shortens a line with no
#' error. Worth seeing before comparing two figures by eye.
report_coverage <- function(df, np_keep = NULL) {
  budgets <- if (is.null(np_keep)) sort(unique(df$n_over_p)) else np_keep
  want <- expand.grid(p = P_KEEP, n_over_p = budgets, k_ratio = KP_KEEP)
  have <- unique(df[, c("p", "n_over_p", "k_ratio")])

  want$present <- mapply(function(pp, np, kr)
    any(have$p == pp & abs(have$n_over_p - np) < 1e-6 & abs(have$k_ratio - kr) < 1e-6),
    want$p, want$n_over_p, want$k_ratio)

  message("cells required: ", nrow(want), "; present: ", sum(want$present))
  if (any(!want$present)) {
    message("MISSING (these lines will have fewer points than the axis suggests):")
    print(want[!want$present, c("p", "n_over_p", "k_ratio")], row.names = FALSE)
  }
  invisible(want)
}


## =============================================================================
##  4. Packed x-axis
##
##  p is categorical here, not continuous: the four values are equally spaced
##  and each n/p budget gets its own block, separated by one empty slot so the
##  lines break between blocks instead of joining across them.
## =============================================================================

GAP <- 1L

pack_x <- function(tbl) {
  budgets <- sort(unique(tbl$n_over_p))
  ps <- sort(unique(tbl$p))
  pos <- setNames(seq_along(ps), as.character(ps))

  tbl %>%
    mutate(block    = match(n_over_p, budgets),
           xpos     = (block - 1) * (length(ps) + GAP) + pos[as.character(p)],
           line_grp = interaction(method, block, drop = TRUE))
}

x_scale <- function(tbl) {
  budgets <- sort(unique(tbl$n_over_p))
  ps <- sort(unique(tbl$p))
  nP <- length(ps)
  single <- length(budgets) == 1L

  breaks <- labels <- NULL
  for (b in seq_along(budgets)) for (i in seq_along(ps)) {
    breaks <- c(breaks, (b - 1) * (nP + GAP) + i)
    ## With one budget the n/p value is constant and goes in the axis title;
    ## with several it has to be repeated under each block.
    labels <- c(labels, if (single) sprintf("%d", ps[i])
                        else sprintf("%d\n%.1f", ps[i], budgets[b]))
  }
  list(breaks = breaks, labels = labels, single = single)
}

#' Midpoint of each empty slot between consecutive budget blocks
block_dividers <- function(tbl) {
  budgets <- sort(unique(tbl$n_over_p))
  if (length(budgets) < 2L) return(numeric(0))
  nP <- length(unique(tbl$p))
  vapply(seq_len(length(budgets) - 1L), function(b) {
    ((b - 1) * (nP + GAP) + nP + b * (nP + GAP) + 1) / 2
  }, numeric(1L))
}


## =============================================================================
##  5. Drawing
## =============================================================================

#' Clip each facet to its central range
#'
#' Optional. One method with a large excursion can flatten every other series in
#' the same panel; clipping bounds the y range per facet and marks the affected
#' points with an open triangle so they are not read as real values.
clip_facets <- function(d, q_lo = 0.02, q_hi = 0.98) {
  d %>%
    group_by(metric) %>%
    mutate(lo = quantile(rel_imp, q_lo, na.rm = TRUE),
           hi = quantile(rel_imp, q_hi, na.rm = TRUE),
           clipped = rel_imp < lo | rel_imp > hi,
           rel_imp_plot = pmin(pmax(rel_imp, lo), hi)) %>%
    ungroup()
}

#' One row of the figure: all five metrics at a single k/p level
plot_one_regime <- function(tbl, kp, clip = FALSE, line_w = 0.4, point_s = 0.9) {
  d <- tbl %>% filter(k_ratio == kp) %>% pack_x()
  if (!nrow(d)) stop("no rows for k/p = ", kp, call. = FALSE)

  d <- if (clip) clip_facets(d) else mutate(d, rel_imp_plot = rel_imp, clipped = FALSE)

  xs <- x_scale(d)
  labs_parsed <- setNames(parse(text = METHOD_LABELS[METHOD_LEVELS]), METHOD_LEVELS)

  g <- ggplot(d, aes(xpos, rel_imp_plot, color = method, group = line_grp)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    geom_vline(xintercept = block_dividers(d), linetype = "dotted",
               color = "grey55", linewidth = 0.4) +
    ## Everything else first, then CE_phi, so the proposed method is never
    ## hidden underneath a competitor where the series overlap.
    geom_line(data = filter(d, method != "CE_phi"), linewidth = line_w, alpha = 0.9) +
    geom_point(data = filter(d, method != "CE_phi"), size = point_s, alpha = 0.9) +
    geom_line(data = filter(d, method == "CE_phi"), linewidth = line_w) +
    geom_point(data = filter(d, method == "CE_phi"), size = point_s)

  if (any(d$clipped)) {
    g <- g + geom_point(data = filter(d, clipped), shape = 2, size = 2.2,
                        stroke = 0.6, show.legend = FALSE)
  }

  g +
    facet_wrap(~ metric, nrow = 1, scales = "free_y",
               labeller = labeller(metric = as_labeller(METRIC_LABELS, label_parsed))) +
    scale_x_continuous(breaks = xs$breaks, labels = xs$labels) +
    scale_color_manual(values = METHOD_COLORS, breaks = METHOD_LEVELS,
                       labels = labs_parsed[METHOD_LEVELS], name = NULL, drop = FALSE) +
    labs(x = if (xs$single) sprintf("p  (n/p = %.1f)", unique(d$n_over_p))
             else "p (top) and n/p (bottom)",
         y = NULL,
         title = bquote(k/p == .(sprintf("%.2f", kp)))) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 9),
          axis.text.x = element_text(size = 8),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
}

#' The whole figure: one row per k/p level, legend collected at the bottom
#'
#' Replaces the three near-identical drivers in the original script. A single
#' regime is `regimes = 0.25`; the appendix version is all three with
#' `np_keep = NULL`.
plot_relimp <- function(df, regimes = KP_KEEP, np_keep = 1.5,
                        out_pdf = NULL, clip = FALSE,
                        width = 8.5, row_height = 2.3) {

  tbl <- build_relimp(df, np_keep = np_keep)

  ## A partial run -- one cell, or a few jobs from the grid -- has data for only
  ## some k/p levels. Draw the rows that exist and say which were skipped,
  ## rather than failing: a single-cell check run is a normal thing to plot.
  have <- regimes[vapply(regimes, function(kp) any(tbl$k_ratio == kp), logical(1L))]
  if (!length(have)) {
    stop("no data for any of the requested k/p levels (",
         paste(regimes, collapse = ", "), "). Available: ",
         paste(sort(unique(tbl$k_ratio)), collapse = ", "), call. = FALSE)
  }
  if (length(have) < length(regimes)) {
    message("skipping k/p levels with no data: ",
            paste(setdiff(regimes, have), collapse = ", "))
  }
  regimes <- have

  mid <- ceiling(length(regimes) / 2)          # only the middle row keeps the y title

  panels <- lapply(seq_along(regimes), function(i) {
    g <- plot_one_regime(tbl, regimes[i], clip = clip)
    if (i == mid) g + labs(y = "Relative improvement over Greedy-Rep-Pair (%)") else g
  })

  height <- row_height * length(regimes)

  if (HAVE_PATCHWORK) {
    fig <- patchwork::wrap_plots(panels, ncol = 1, guides = "collect") &
      theme(legend.position = "bottom")
    if (!is.null(out_pdf)) {
      ggsave(out_pdf, fig, width = width, height = height, device = cairo_pdf)
      message("wrote ", out_pdf)
    }
    return(list(table = tbl, figure = fig))
  }

  if (HAVE_GRIDEXTRA) {
    fig <- gridExtra::arrangeGrob(grobs = panels, ncol = 1)
    if (!is.null(out_pdf)) {
      ggsave(out_pdf, fig, width = width, height = height, device = cairo_pdf)
      message("wrote ", out_pdf, "  (gridExtra layout; legend repeats per row)")
    }
    return(list(table = tbl, figure = fig))
  }

  ## Neither layout package available: one page per k/p level in a single PDF.
  if (!is.null(out_pdf)) {
    grDevices::cairo_pdf(out_pdf, width = width, height = row_height, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (g in panels) print(g)
    message("wrote ", out_pdf, "  (", length(panels),
            " pages, one per k/p level; install patchwork for a single stacked figure)")
  }
  list(table = tbl, figure = panels)
}


## =============================================================================
##  6. Command line
##
##  Skipped when the file is sourced, so the functions above can be used
##  interactively without anything being drawn.
## =============================================================================

if (sys.nframe() == 0L) {

  args <- commandArgs(trailingOnly = TRUE)
  arg_get <- function(k, d = NULL) {
    h <- grep(paste0("^--", k, "="), args, value = TRUE)
    if (!length(h)) d else sub(paste0("^--", k, "="), "", h[1L])
  }

  in_dir  <- arg_get("dir")
  out_dir <- arg_get("out", "figures")
  np_arg  <- arg_get("np", "1.5")
  tag     <- arg_get("tag", "main")
  w1type  <- arg_get("w1type", "one")
  do_clip <- any(args == "--clip")

  if (is.null(in_dir) || !dir.exists(in_dir)) {
    stop("--dir must point at a directory of .rds result files", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ## b_efficiency() comes from the library when it is available; otherwise
  ## add_efficiencies() falls back to the same formula inline.
  pkg_root <- normalizePath(file.path(dirname(sub(
    "^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), ".."))
  loader <- file.path(pkg_root, "scripts", "load_library.R")
  if (file.exists(loader)) {
    source(loader)
    load_tcard_library(pkg_root, quiet = TRUE)
  }

  df <- load_designs(in_dir, w1type) %>% add_efficiencies()

  np_keep <- if (identical(tolower(np_arg), "all")) NULL else as.numeric(np_arg)
  report_coverage(df, np_keep)

  suffix <- if (is.null(np_keep)) "npall" else paste0("np", gsub("\\.", "p", np_arg))
  out_pdf <- file.path(out_dir, sprintf("relimp_%s_%s.pdf", tag, suffix))

  res <- plot_relimp(df, regimes = KP_KEEP, np_keep = np_keep,
                     out_pdf = out_pdf, clip = do_clip)

  out_csv <- file.path(out_dir, sprintf("relimp_%s_%s.csv", tag, suffix))
  write.csv(res$table, out_csv, row.names = FALSE)
  message("wrote ", out_csv)
}
