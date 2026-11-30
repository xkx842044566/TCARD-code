## =============================================================================
##  03_construction.R -- fast constructions of a feasible TCARD design
##
##  All three return an n x p integer matrix with every row sum equal to k.
##  They serve two purposes: as competitors in their own right (Random-TCARD,
##  greedy-rep, greedy-rep-pair) and as starting points for the CE search.
## =============================================================================


#' Random TCARD: each row an independent uniform k-subset
#'
#' The reference point with no structural targeting at all.
gen_random <- function(n, p, k) {
  X <- matrix(0L, n, p)
  for (t in seq_len(n)) X[t, ] <- sample_row_k(p, k)
  X
}

#' Greedy replication balance
#'
#' Each run activates the k factors used least often so far, ties broken at
#' random. This drives r towards rbar but ignores which factors appear together,
#' so pairwise concurrences are left to chance.
gen_greedy_rep <- function(n, p, k) {
  X <- matrix(0L, n, p)
  r <- integer(p)
  for (t in seq_len(n)) {
    S <- order(r, stats::runif(p))[seq_len(k)]
    X[t, S] <- 1L
    r[S] <- r[S] + 1L
  }
  X
}

#' Greedy replication balance with a pairwise concurrence penalty
#'
#' Builds each run one factor at a time, choosing the candidate that minimises
#'     alpha * r_i  +  sum_{j in S} lam_ij,
#' where S holds the factors already selected for this run. The first term
#' targets replication balance, the second discourages repeating factor pairs
#' that have already co-occurred. A tiny uniform jitter breaks ties at random.
#'
#' This is the default CE initialisation: it costs O(n k p) yet already supplies
#' a design with both dispersion components well below random, so every CE
#' variant starts from the same competitive seed.
#'
#' @param alpha relative weight on replication balance versus pair regularity.
gen_greedy_rep_pair <- function(n, p, k, alpha = 1.0) {
  X <- matrix(0L, n, p)
  r <- integer(p)
  Lambda <- matrix(0, p, p)

  for (t in seq_len(n)) {
    S <- integer(0)
    for (s in seq_len(k)) {
      cand <- setdiff(seq_len(p), S)
      pair_cost <- if (!length(S)) rep(0, length(cand)) else
        rowSums(Lambda[cand, S, drop = FALSE])
      cost <- alpha * r[cand] + pair_cost
      S <- c(S, cand[which.min(cost + 1e-6 * stats::runif(length(cost)))])
    }

    X[t, S] <- 1L
    r[S] <- r[S] + 1L
    if (k >= 2L) {
      Lambda[S, S] <- Lambda[S, S] + 1
      Lambda[cbind(S, S)] <- Lambda[cbind(S, S)] - 1  # off-diagonal counts only
    }
  }
  X
}

#' Dispatch a construction by name
#'
#' @param method one of "random", "greedy_rep", "greedy_rep_pair".
construct_design <- function(method, n, p, k, alpha = 1.0) {
  X <- switch(method,
    random          = gen_random(n, p, k),
    greedy_rep      = gen_greedy_rep(n, p, k),
    greedy_rep_pair = gen_greedy_rep_pair(n, p, k, alpha = alpha),
    stop("unknown construction: ", method, call. = FALSE)
  )
  check_tcard(X, k = k, n = n, p = p, what = paste0("construct_design('", method, "')"))
  X
}
