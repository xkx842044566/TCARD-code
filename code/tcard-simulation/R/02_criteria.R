## =============================================================================
##  02_criteria.R -- design criteria compared in the simulation study
##
##  Every criterion is written so that SMALLER IS BETTER. Criteria that are
##  naturally maximised (maximin distance, log-determinant, minimum eigenvalue)
##  are returned negated. This convention lets the coordinate-exchange search in
##  04_coordinate_exchange.R treat all criteria identically.
##
##  Two families appear:
##    counts-only   depend on X through (r, Lambda) only: phi, V1, V2, D, A, E
##    run-to-run    depend on the inter-run Hamming distances: phip, maximin,
##                  minimax, Essq
##  The distinction matters because only the counts-only family admits the O(k)
##  incremental update used by the fast search path.
## =============================================================================


## -----------------------------------------------------------------------------
## Phi_BCD -- the proposed criterion (Eq. 14)
## -----------------------------------------------------------------------------

#' Coefficients that multiply the raw sums V1 and V2 inside Phi_BCD
#'
#' Equation (14) defines
#'     Phi_BCD(X) = (w1 / p) V1(X) + (w2 / choose(p,2)) V2(X),
#' i.e. each dispersion sum is put on a PER-COUNT basis before weighting. The
#' function returns the pair of multipliers actually applied, so that the
#' objective value and its incremental update can never drift apart: both call
#' this one function.
#'
#' @param scaling
#'   "paper"  per-count scaling of Eq. (14). Use this for all new runs.
#'   "legacy" no scaling, i.e. coefficients (w1, w2) applied to the raw sums.
#'            This reproduces the archived 2026 runs bit-for-bit. See README
#'            section "Weight scaling" -- legacy w1 corresponds to a paper
#'            weight of w1 * 2 / (p - 1) when w2 = 1.
#' @return named numeric c(c1, c2).
phi_coefs <- function(w1, w2, p, scaling = c("paper", "legacy")) {
  scaling <- match.arg(scaling)
  if (scaling == "paper") {
    c(c1 = w1 / p, c2 = w2 / choose(p, 2))
  } else {
    c(c1 = w1, c2 = w2)
  }
}

#' Phi_BCD from precomputed (r, Lambda)
obj_phi <- function(r, Lambda, n, p, k, w1, w2, scaling = "paper") {
  cf <- phi_coefs(w1, w2, p, scaling)
  cf[["c1"]] * compute_V1(r, n, p, k) + cf[["c2"]] * compute_V2(Lambda, n, p, k)
}


## -----------------------------------------------------------------------------
## The two components on their own (Eq. 13, per-count scaled)
## -----------------------------------------------------------------------------

#' Replication dispersion alone, per count: V1 / p
obj_V1 <- function(r, n, p, k) compute_V1(r, n, p, k) / p

#' Concurrence dispersion alone, per count: V2 / choose(p, 2)
obj_V2 <- function(Lambda, n, p, k) compute_V2(Lambda, n, p, k) / choose(p, 2)


## -----------------------------------------------------------------------------
## Model-based criteria on C (post-hoc diagnostics, and optional search targets)
## -----------------------------------------------------------------------------

#' D-optimality: minimise -log det C over the positive spectrum
obj_Dopt <- function(r, Lambda, n, eps = 1e-8) {
  e <- eig_pos(compute_C(r, Lambda, n), eps)
  if (!length(e$ev_pos)) return(Inf)
  -sum(log(e$ev_pos))
}

#' A-optimality: minimise the trace of the generalised inverse of C
obj_Aopt <- function(r, Lambda, n, eps = 1e-8) {
  e <- eig_pos(compute_C(r, Lambda, n), eps)
  if (!length(e$ev_pos)) return(Inf)
  sum(1 / e$ev_pos)
}

#' E-optimality: minimise -lambda_min(C) over the positive spectrum
obj_Eopt <- function(r, Lambda, n, eps = 1e-8) {
  e <- eig_pos(compute_C(r, Lambda, n), eps)
  if (!length(e$ev_pos)) return(Inf)
  -min(e$ev_pos)
}


## -----------------------------------------------------------------------------
## Run-to-run criteria based on inter-run Hamming distance
##
## For rows with a common sum k, the Hamming distance is determined by the
## row-wise overlap: d_ij = 2 (k - <x_i, x_j>). All four criteria below use this
## identity, so each needs only one crossproduct.
## -----------------------------------------------------------------------------

#' Upper-triangular inter-run Hamming distances (NA on and below the diagonal)
hamming_upper <- function(X) {
  k <- sum(X[1L, ])
  G <- tcrossprod(X)
  D <- 2 * (k - G)
  D[lower.tri(D, diag = TRUE)] <- NA
  D[!is.na(D)]
}

#' Maximin: maximise the minimum inter-run distance (returned negated)
obj_maximin <- function(X) -min(hamming_upper(X))

## Candidate sets for the minimax criterion, keyed by (p, k, n_cand, seed).
##
## The coordinate-exchange search scores minimax once per candidate swap, and
## the candidate set is held fixed within a search, so regenerating 5000 random
## rows at every evaluation reproduces the identical matrix thousands of times.
## Caching it turns the dominant cost of a minimax search into a single matrix
## product. Only seeded calls are cached: with seed = NULL the caller is asking
## for a fresh draw each time, which is the legacy behaviour.
.minimax_cache <- new.env(parent = emptyenv())

minimax_candidates <- function(p, k, n_cand, seed) {
  draw <- function() {
    Z <- matrix(0L, n_cand, p)
    for (t in seq_len(n_cand)) Z[t, sample.int(p, k)] <- 1L
    Z
  }
  if (is.null(seed)) return(draw())

  key <- paste(p, k, n_cand, seed, sep = "|")
  hit <- .minimax_cache[[key]]
  if (!is.null(hit)) return(hit)

  ## One key per search; clear rather than grow without bound.
  if (length(ls(.minimax_cache)) > 8L) rm(list = ls(.minimax_cache), envir = .minimax_cache)

  Z <- with_seed(seed, draw())
  .minimax_cache[[key]] <- Z
  Z
}

#' Minimax coverage radius over the feasible set, approximated by sampling
#'
#' Draws `n_cand` feasible candidate runs and reports the largest distance from
#' a candidate to its nearest design run. Smaller is better. Because it is a
#' sampled quantity it is deliberately given its own RNG stream by the caller;
#' see `minimax_candidates` for why that also makes it fast.
obj_minimax <- function(X, n_cand = 5000L, seed = NULL) {
  k <- sum(X[1L, ])
  Z <- minimax_candidates(ncol(X), k, n_cand, seed)

  ## Under a fixed row sum, d(z, x) = 2(k - <z, x>), so the distance from a
  ## candidate to its nearest design run is 2(k - max_j <z, x_j>) and the
  ## coverage radius is 2(k - min over candidates of that row maximum).
  ## Working with the overlaps directly replaces a row-wise apply() over a
  ## 5000-row matrix with one max.col() call, which matters because the search
  ## evaluates this criterion once per candidate swap.
  G <- tcrossprod(Z, X)
  row_max <- G[cbind(seq_len(nrow(G)), max.col(G, ties.method = "first"))]
  2 * (k - min(row_max))
}

#' Morris-Mitchell Phi_p: (sum_{i<j} d_ij^-power)^(1/power), smaller is better
#'
#' Duplicated runs give a zero distance; the criterion is then Inf, which the
#' search treats as the worst possible value and never accepts.
obj_phip <- function(X, power = 2) {
  D <- hamming_upper(X)
  if (any(D == 0)) return(Inf)
  sum(D^(-power))^(1 / power)
}

#' Centered UE(s^2) criterion of Jones and Majumdar (2014)
#'
#' Computed on the +/-1 recoding Z = 2X - 1 with an intercept column: the sum of
#' squared deviations of the intercept-factor inner products from their mean,
#' plus the same for the factor-factor inner products. Theorem 3 shows this
#' equals 4(p - 4k + 3) V1 + 16 V2 for a TCARD, which is why it is included as a
#' benchmark targeting the same structural quantities as Phi_BCD.
obj_Essq <- function(X) {
  p <- ncol(X)
  S <- crossprod(cbind(1, 2 * X - 1))

  s1 <- S[1L, 2:(p + 1L)]
  FF <- S[2:(p + 1L), 2:(p + 1L)]
  off <- FF[upper.tri(FF, diag = FALSE)]

  sum((s1 - mean(s1))^2) + sum((off - mean(off))^2)
}


## -----------------------------------------------------------------------------
## Registry and dispatcher
## -----------------------------------------------------------------------------

#' Criterion registry
#'
#' `counts_only` marks criteria computable from (r, Lambda) alone; those are the
#' ones the CE search can update incrementally. `fast_update` marks the subset
#' for which an O(k) swap delta is implemented in 04_coordinate_exchange.R.
CRITERIA <- list(
  phi     = list(counts_only = TRUE,  fast_update = TRUE,
                 label = "Phi_BCD"),
  V1      = list(counts_only = TRUE,  fast_update = FALSE,
                 label = "replication dispersion"),
  V2      = list(counts_only = TRUE,  fast_update = FALSE,
                 label = "concurrence dispersion"),
  D       = list(counts_only = TRUE,  fast_update = FALSE, label = "D-optimality"),
  A       = list(counts_only = TRUE,  fast_update = FALSE, label = "A-optimality"),
  E       = list(counts_only = TRUE,  fast_update = FALSE, label = "E-optimality"),
  Essq    = list(counts_only = FALSE, fast_update = FALSE, label = "UE(s^2)"),
  phip    = list(counts_only = FALSE, fast_update = FALSE, label = "Morris-Mitchell Phi_p"),
  maximin = list(counts_only = FALSE, fast_update = FALSE, label = "maximin distance"),
  minimax = list(counts_only = FALSE, fast_update = FALSE, label = "minimax coverage")
)

#' Evaluate any registered criterion (smaller is better)
#'
#' Single entry point used by both the search and the diagnostic block, so a
#' criterion can never be defined twice with different conventions.
#'
#' @param X design matrix.
#' @param criterion one of `names(CRITERIA)`.
#' @param r,Lambda optional precomputed counts; recomputed from X when absent.
#' @param w1,w2 weights, used by "phi" only.
#' @param phi_scaling passed to `phi_coefs`, used by "phi" only.
#' @param minimax_seed RNG seed for the sampled minimax criterion.
criterion_value <- function(X, criterion, n = nrow(X), p = ncol(X), k = sum(X[1L, ]),
                            r = NULL, Lambda = NULL,
                            w1 = 1, w2 = 1, phi_scaling = "paper",
                            eps = 1e-8, minimax_seed = NULL) {

  if (!criterion %in% names(CRITERIA)) {
    stop("unknown criterion: ", criterion,
         " (available: ", paste(names(CRITERIA), collapse = ", "), ")", call. = FALSE)
  }

  if (isTRUE(CRITERIA[[criterion]]$counts_only) && (is.null(r) || is.null(Lambda))) {
    rl <- compute_r_lambda(X)
    r <- rl$r; Lambda <- rl$Lambda
  }

  switch(criterion,
    phi     = obj_phi(r, Lambda, n, p, k, w1, w2, phi_scaling),
    V1      = obj_V1(r, n, p, k),
    V2      = obj_V2(Lambda, n, p, k),
    D       = obj_Dopt(r, Lambda, n, eps),
    A       = obj_Aopt(r, Lambda, n, eps),
    E       = obj_Eopt(r, Lambda, n, eps),
    Essq    = obj_Essq(X),
    phip    = obj_phip(X),
    maximin = obj_maximin(X),
    minimax = obj_minimax(X, seed = minimax_seed)
  )
}

#' Evaluate a set of criteria on one design, returned as `obj_<name>` columns
criterion_profile <- function(X, criteria = names(CRITERIA),
                              n = nrow(X), p = ncol(X), k = sum(X[1L, ]),
                              w1 = 1, w2 = 1, phi_scaling = "paper",
                              eps = 1e-8, minimax_seed = NULL) {
  rl <- compute_r_lambda(X)
  vals <- vapply(criteria, function(cr) {
    as.numeric(criterion_value(X, cr, n, p, k, r = rl$r, Lambda = rl$Lambda,
                               w1 = w1, w2 = w2, phi_scaling = phi_scaling,
                               eps = eps, minimax_seed = minimax_seed))
  }, numeric(1L))
  stats::setNames(vals, paste0("obj_", criteria))
}


## -----------------------------------------------------------------------------
## Weight presets for Phi_BCD
## -----------------------------------------------------------------------------

#' Weights implied by the UE(s^2) equivalence of Theorem 3
#'
#' Theorem 3 gives UE(s^2)(X) = 4(p - 4k + 3) V1 + 16 V2, so minimising UE(s^2)
#' is minimising Phi_BCD with w1 = (p - 4k + 3) / (4p), w2 = (p - 1) / (2p).
#' Only the ratio matters for the argmin, so the pair is renormalised to w2 = 1.
#'
#' Valid only when p > 4k - 3; otherwise the V1 coefficient is negative and
#' UE(s^2) would reward replication dispersion. NA is returned in that case.
weights_ue_s2 <- function(p, k) {
  if (p <= 4 * k - 3) return(c(w1 = NA_real_, w2 = 1))
  c(w1 = (p - 4 * k + 3) / (2 * (p - 1)), w2 = 1)
}
