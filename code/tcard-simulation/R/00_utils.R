## =============================================================================
##  00_utils.R -- generic helpers: RNG control, safe summaries, validation
##
##  No TCARD-specific logic lives here.
## =============================================================================


## -----------------------------------------------------------------------------
## RNG control
## -----------------------------------------------------------------------------

#' Evaluate an expression under a temporary RNG seed
#'
#' The caller's `.Random.seed` is restored on exit, so a seeded block never
#' perturbs the surrounding random stream. `seed = NULL` evaluates `expr`
#' with the ambient stream untouched.
#'
#' @param seed integer or NULL.
#' @param expr expression to evaluate.
#' @return the value of `expr`.
with_seed <- function(seed, expr) {
  if (is.null(seed)) return(eval.parent(substitute(expr)))

  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  }

  set.seed(seed)
  eval.parent(substitute(expr))
}

#' Deterministic seed for one random stream
#'
#' Every random draw in the study is addressed by
#' (base seed, job, replication, named stream). Mixing the four into a single
#' integer means a result depends only on its own address, never on how many
#' workers ran, in what order, or which other jobs shared the session. This is
#' what makes the study re-runnable piecewise.
#'
#' @param base integer study-level seed.
#' @param job integer job index (one scenario x weight configuration).
#' @param rep integer replication index within a job.
#' @param stream character stream label, e.g. "plan", "ce", "diag".
#' @return a single integer seed.
stream_seed <- function(base, job = 0L, rep = 0L, stream = "") {
  ## Stream label -> stable integer offset. Byte codes are position-weighted so
  ## that "ce" and "ec" differ; no external hashing dependency is needed.
  bytes <- as.integer(charToRaw(stream))
  bytes <- utils::head(bytes, 16L)
  soff <- if (!length(bytes)) 0 else sum(bytes * seq_along(bytes) * 7919)

  val <- (as.numeric(base) +
            as.numeric(job) * 1000003 +
            as.numeric(rep) * 10007 +
            as.numeric(soff)) %% .Machine$integer.max
  as.integer(val)
}


## -----------------------------------------------------------------------------
## Safe summaries (never error, always return NA on empty / all-non-finite input)
## -----------------------------------------------------------------------------

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) NA_real_ else stats::sd(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else stats::median(x)
}

safe_quantile <- function(x, probs) {
  x <- x[is.finite(x)]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  as.numeric(stats::quantile(x, probs = probs, names = FALSE, type = 7L))
}

#' Named NA vector with a fixed key set
#'
#' Diagnostic blocks must return the same column names whether or not the
#' computation succeeded, otherwise `rbind` across replications silently
#' misaligns columns.
make_na_vec <- function(keys) {
  stats::setNames(rep(NA_real_, length(keys)), keys)
}


## -----------------------------------------------------------------------------
## Name tags used in output columns
## -----------------------------------------------------------------------------

#' Format a numeric level for use inside a column name: 1.5 -> "1p5"
#'
#' Column names such as `F1_main_mean_q3_D1p5` are parsed by the summarising
#' layer, so this encoding and its inverse must stay in sync.
fmt_num_tag <- function(x) {
  gsub("\\.", "p", format(x, trim = TRUE, scientific = FALSE))
}

#' Inverse of `fmt_num_tag`
parse_num_tag <- function(s) {
  as.numeric(gsub("p", ".", s, fixed = TRUE))
}


## -----------------------------------------------------------------------------
## Validation
## -----------------------------------------------------------------------------

#' Assert that X is a valid TCARD design matrix
#'
#' Checks the defining constraint X 1_p = k 1_n plus 0/1 coding. Called at every
#' point where a design enters or leaves an algorithm, so an infeasible design
#' can never reach the evaluation stage unnoticed.
check_tcard <- function(X, k = NULL, n = NULL, p = NULL, what = "design") {
  if (!is.matrix(X)) stop(what, ": not a matrix", call. = FALSE)
  if (!all(X %in% c(0L, 1L))) stop(what, ": entries must be 0/1", call. = FALSE)
  if (!is.null(n) && nrow(X) != n) stop(what, ": expected ", n, " rows", call. = FALSE)
  if (!is.null(p) && ncol(X) != p) stop(what, ": expected ", p, " columns", call. = FALSE)
  rs <- rowSums(X)
  if (is.null(k)) k <- rs[1L]
  if (any(rs != k)) {
    stop(what, ": row sums must all equal k = ", k,
         " (observed range ", min(rs), "-", max(rs), ")", call. = FALSE)
  }
  invisible(TRUE)
}

#' Assert that (n, p, k) is an admissible TCARD configuration
check_npk <- function(n, p, k) {
  if (k < 1 || k > p) stop("need 1 <= k <= p", call. = FALSE)
  if (n < 2) stop("need n >= 2", call. = FALSE)
  invisible(TRUE)
}


## -----------------------------------------------------------------------------
## Small logging helper (worker-safe: writes to stderr, never to stdout)
## -----------------------------------------------------------------------------

log_msg <- function(..., verbose = TRUE) {
  if (!isTRUE(verbose)) return(invisible(NULL))
  cat(format(Sys.time(), "%F %T"), " ", paste0(..., collapse = ""), "\n",
      sep = "", file = stderr())
  invisible(NULL)
}
