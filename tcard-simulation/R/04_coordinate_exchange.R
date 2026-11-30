## =============================================================================
##  04_coordinate_exchange.R -- feasibility-preserving local search (Algorithm 1)
##
##  The search moves within the feasible set D(n, 2^p, k) by within-row swaps:
##  in run t, one active factor a is switched off and one inactive factor b is
##  switched on. Row sums are unchanged, so feasibility holds at every step and
##  no repair is ever needed.
##
##  Two evaluation paths:
##
##    fast path       Phi_BCD only. A swap changes exactly two replication
##                    counts and the 2(k-1) concurrences incident to a and b, so
##                    the change in the objective is available in O(k) without
##                    recomputing any global summary. Used for all k(p-k)
##                    candidate swaps in a row.
##
##    generic path    every other criterion. The swap is applied, the criterion
##                    recomputed, and the swap undone. Costs a full evaluation
##                    per candidate, so `max_eval_per_row` caps the number of
##                    randomly sampled candidates per row.
##
##  Both paths use best-improvement within a row: all admissible candidates are
##  scored, and the single best strictly improving swap is applied. A pass is one
##  sweep over all n rows; the search stops when a pass yields no improvement or
##  when `max_pass` is reached. The objective decreases at every accepted swap
##  and the feasible set is finite, so termination is guaranteed.
## =============================================================================


## -----------------------------------------------------------------------------
## Mutable search state
##
## Held in an environment so that swap updates are applied in place. Copying an
## n x p matrix and a p x p matrix per candidate swap would dominate the runtime.
## -----------------------------------------------------------------------------

#' Build the search state for design X
#'
#' Carries the design, its counts (r, Lambda), the raw dispersion sums (V1, V2)
#' and the arithmetic targets. V1 and V2 are maintained incrementally alongside
#' the counts so that the objective is always available in O(1).
ce_state <- function(X, n, p, k) {
  rl <- compute_r_lambda(X)
  tg <- tcard_targets(n, p, k)

  e <- new.env(parent = emptyenv())
  e$X      <- X
  e$r      <- rl$r
  e$Lambda <- rl$Lambda
  e$V1     <- compute_V1(rl$r, n, p, k)
  e$V2     <- compute_V2(rl$Lambda, n, p, k)
  e$rbar   <- tg$rbar
  e$lambar <- tg$lambar
  e
}

#' Apply the swap (row t: factor `on` -> 0, factor `off` -> 1) in place
#'
#' Only the entries of Lambda that pair the two swapped factors with the other
#' k-1 active factors of row t change. The pair (on, off) itself is untouched:
#' the two are never simultaneously active in row t, before or after.
ce_swap <- function(env, t, on, off) {
  others <- which(env$X[t, ] == 1L)
  others <- others[others != on]

  if (length(others)) {
    env$Lambda[on, others]  <- env$Lambda[on, others]  - 1L
    env$Lambda[others, on]  <- env$Lambda[others, on]  - 1L
    env$Lambda[off, others] <- env$Lambda[off, others] + 1L
    env$Lambda[others, off] <- env$Lambda[others, off] + 1L
  }

  env$r[on]  <- env$r[on]  - 1L
  env$r[off] <- env$r[off] + 1L
  env$X[t, on]  <- 0L
  env$X[t, off] <- 1L
  invisible(NULL)
}


## -----------------------------------------------------------------------------
## O(k) swap deltas for the two dispersion sums
## -----------------------------------------------------------------------------

#' Change in V1 = sum_i (r_i - rbar)^2 under a swap
#'
#' r_on drops by 1 and r_off rises by 1; with u = r_on - rbar, v = r_off - rbar,
#'   (u-1)^2 - u^2 + (v+1)^2 - v^2 = 2(v - u) + 2.
delta_V1 <- function(r, on, off, rbar) 2 * (r[off] - r[on]) + 2

#' Change in V2 = sum_{i<j} (lam_ij - lambar)^2 under a swap
#'
#' Only the 2(k-1) pairs joining the swapped factors to the other active factors
#' of the row move, each by exactly one unit:
#'   decrement: (x-1-c)^2 - (x-c)^2 = -2(x-c) + 1
#'   increment: (x+1-c)^2 - (x-c)^2 =  2(x-c) + 1
delta_V2 <- function(Lambda, others, on, off, lambar) {
  if (!length(others)) return(0)
  sum(-2 * (Lambda[on, others] - lambar) + 1) +
    sum(2 * (Lambda[off, others] - lambar) + 1)
}


## -----------------------------------------------------------------------------
## Core search
## -----------------------------------------------------------------------------

#' Coordinate-exchange minimisation of a criterion over D(n, 2^p, k)
#'
#' @param criterion name from `CRITERIA`.
#' @param X0 optional feasible starting design; otherwise built by `init`.
#' @param init "rep_pair" (greedy seed, the default and the paper's protocol) or
#'   "random".
#' @param w1,w2,phi_scaling weights for criterion "phi"; ignored otherwise.
#' @param max_pass maximum number of sweeps over the rows.
#' @param max_eval_per_row cap on candidate swaps scored per row on the generic
#'   path. NULL evaluates all k(p-k) candidates. Ignored on the fast path, which
#'   always evaluates all candidates.
#' @param improve_tol a swap is accepted only if it improves the objective by
#'   more than this, which prevents cycling on numerically tied swaps.
#' @param seed RNG seed; controls the starting design and, on the generic path,
#'   the sampling of candidate swaps.
#'
#' @return list(X, r, Lambda, obj, time_sec, passes, accepted_swaps, converged).
#'   `obj` is always the criterion recomputed from scratch on the returned
#'   design, so it is directly comparable across starts and across methods.
coordinate_exchange <- function(n, p, k, criterion,
                                X0 = NULL,
                                init = c("rep_pair", "random"),
                                alpha = 1.0,
                                w1 = 1, w2 = 1, phi_scaling = "paper",
                                eps = 1e-8,
                                max_pass = 20L,
                                max_eval_per_row = NULL,
                                improve_tol = 1e-8,
                                seed = NULL,
                                minimax_seed = NULL,
                                verbose = FALSE) {

  check_npk(n, p, k)
  init <- match.arg(init)
  if (!criterion %in% names(CRITERIA)) {
    stop("unknown criterion: ", criterion, call. = FALSE)
  }

  res <- with_seed(seed, {

    ## ---- starting design -----------------------------------------------------
    X <- if (!is.null(X0)) X0 else
      construct_design(if (init == "rep_pair") "greedy_rep_pair" else "random",
                       n, p, k, alpha = alpha)
    check_tcard(X, k = k, n = n, p = p, what = "coordinate_exchange(X0)")
    storage.mode(X) <- "integer"

    env <- ce_state(X, n, p, k)

    ## ---- objective, consistent across both paths -----------------------------
    ## The fast path needs the same linear form that its deltas describe, so the
    ## Phi coefficients are resolved once here and reused for value and delta.
    fast <- isTRUE(CRITERIA[[criterion]]$fast_update)
    cf <- phi_coefs(w1, w2, p, phi_scaling)

    ## The minimax criterion is estimated from a sampled candidate set. Holding
    ## that set fixed for the whole search means two candidate swaps are scored
    ## against the same reference points, so an apparent improvement is a real
    ## one rather than resampling noise.
    mm_seed <- if (is.null(minimax_seed)) stream_seed(if (is.null(seed)) 1L else seed,
                                                      stream = "minimax") else minimax_seed

    current_obj <- function() {
      if (fast) cf[["c1"]] * env$V1 + cf[["c2"]] * env$V2
      else criterion_value(env$X, criterion, n, p, k,
                           r = env$r, Lambda = env$Lambda,
                           w1 = w1, w2 = w2, phi_scaling = phi_scaling, eps = eps,
                           minimax_seed = mm_seed)
    }

    obj <- current_obj()
    t0 <- proc.time()
    passes <- 0L
    accepted <- 0L
    converged <- FALSE

    for (pass in seq_len(max_pass)) {
      passes <- passes + 1L
      improved_pass <- FALSE

      for (t in seq_len(n)) {
        ones  <- which(env$X[t, ] == 1L)
        zeros <- which(env$X[t, ] == 0L)
        if (!length(ones) || !length(zeros)) next

        ## ---- candidate swaps for this row ------------------------------------
        if (fast || is.null(max_eval_per_row)) {
          cand_on  <- rep(ones,  each  = length(zeros))
          cand_off <- rep(zeros, times = length(ones))
        } else {
          M <- min(max_eval_per_row, length(ones) * length(zeros))
          cand_on  <- ones[sample.int(length(ones),   M, replace = TRUE)]
          cand_off <- zeros[sample.int(length(zeros), M, replace = TRUE)]
        }

        best_obj  <- obj
        best_pair <- NULL
        best_dV   <- NULL

        if (fast) {
          ## ---- O(k) delta path ----
          for (u in seq_along(cand_on)) {
            on <- cand_on[u]; off <- cand_off[u]
            others <- ones[ones != on]

            dV1 <- delta_V1(env$r, on, off, env$rbar)
            dV2 <- delta_V2(env$Lambda, others, on, off, env$lambar)
            new_obj <- obj + cf[["c1"]] * dV1 + cf[["c2"]] * dV2

            if (new_obj < best_obj - improve_tol) {
              best_obj  <- new_obj
              best_pair <- c(on = on, off = off)
              best_dV   <- c(dV1 = dV1, dV2 = dV2)
            }
          }

          if (!is.null(best_pair)) {
            ce_swap(env, t, best_pair[["on"]], best_pair[["off"]])
            env$V1 <- env$V1 + best_dV[["dV1"]]
            env$V2 <- env$V2 + best_dV[["dV2"]]
            obj <- best_obj
            accepted <- accepted + 1L
            improved_pass <- TRUE
          }

        } else {
          ## ---- evaluate / undo path ----
          for (u in seq_along(cand_on)) {
            on <- cand_on[u]; off <- cand_off[u]

            ce_swap(env, t, on, off)
            new_obj <- current_obj()
            ce_swap(env, t, off, on)                       # undo

            if (is.finite(new_obj) && new_obj < best_obj - improve_tol) {
              best_obj  <- new_obj
              best_pair <- c(on = on, off = off)
            }
          }

          if (!is.null(best_pair)) {
            ce_swap(env, t, best_pair[["on"]], best_pair[["off"]])
            obj <- best_obj
            accepted <- accepted + 1L
            improved_pass <- TRUE
          }
        }
      }

      if (verbose) log_msg("  pass ", pass, ": obj = ", signif(obj, 8),
                           ", accepted = ", accepted)
      if (!improved_pass) { converged <- TRUE; break }
    }

    time_sec <- as.numeric((proc.time() - t0)[["elapsed"]])
    check_tcard(env$X, k = k, n = n, p = p, what = "coordinate_exchange(result)")

    ## Recompute from scratch: guards against any drift in the incremental sums
    ## and puts every method's reported objective on one footing.
    obj_final <- criterion_value(env$X, criterion, n, p, k,
                                 w1 = w1, w2 = w2, phi_scaling = phi_scaling,
                                 eps = eps, minimax_seed = mm_seed)

    list(X = env$X, r = env$r, Lambda = env$Lambda,
         obj = obj_final, time_sec = time_sec,
         passes = passes, accepted_swaps = accepted, converged = converged)
  })

  res
}


#' Multi-start coordinate exchange
#'
#' Runs `nstart` independent searches from independently seeded starting designs
#' and returns the one with the smallest recomputed objective. Timing attributes
#' report the whole budget, not just the winning start, so the cost column is
#' comparable across methods.
#'
#' @return the winning design matrix, carrying attributes
#'   `time_total_sec`, `time_avg_sec`, `n_starts`, `best_obj`, `passes`,
#'   `accepted_swaps`.
multi_start_ce <- function(n, p, k, criterion,
                           nstart = 1L,
                           init = c("rep_pair", "random"),
                           alpha = 1.0,
                           w1 = 1, w2 = 1, phi_scaling = "paper",
                           eps = 1e-8,
                           max_pass = 20L,
                           max_eval_per_row = NULL,
                           improve_tol = 1e-8,
                           seed = 1L,
                           minimax_seed = NULL,
                           verbose = FALSE) {

  init <- match.arg(init)
  stopifnot(nstart >= 1L)

  best <- NULL
  best_obj <- Inf
  times <- numeric(nstart)
  passes <- integer(nstart)
  swaps <- integer(nstart)

  for (s in seq_len(nstart)) {
    res <- coordinate_exchange(
      n, p, k, criterion,
      init = init, alpha = alpha,
      w1 = w1, w2 = w2, phi_scaling = phi_scaling, eps = eps,
      max_pass = max_pass, max_eval_per_row = max_eval_per_row,
      improve_tol = improve_tol,
      seed = seed + s, minimax_seed = minimax_seed, verbose = verbose
    )

    times[s]  <- res$time_sec
    passes[s] <- res$passes
    swaps[s]  <- res$accepted_swaps

    if (is.finite(res$obj) && res$obj < best_obj) {
      best_obj <- res$obj
      best <- res
    }
  }

  ## Every start returned a non-finite objective: fall back to the last design
  ## rather than failing the whole replication.
  if (is.null(best)) {
    warning("multi_start_ce: no finite objective for criterion '", criterion,
            "'; returning the final start.", call. = FALSE)
    best <- res
    best_obj <- res$obj
  }

  X <- best$X
  attr(X, "time_total_sec") <- sum(times)
  attr(X, "time_avg_sec")   <- mean(times)
  attr(X, "n_starts")       <- nstart
  attr(X, "best_obj")       <- best_obj
  attr(X, "passes")         <- sum(passes)
  attr(X, "accepted_swaps") <- sum(swaps)
  X
}


#' Extract the search-cost attributes as a named numeric vector
#'
#' Constructions carry no attributes, so they yield NA and remain comparable in
#' the same output columns.
search_cost <- function(X) {
  get1 <- function(nm) {
    a <- attr(X, nm)
    if (is.null(a)) NA_real_ else as.numeric(a)
  }
  c(time_total_sec = get1("time_total_sec"),
    time_avg_sec   = get1("time_avg_sec"),
    n_starts       = get1("n_starts"),
    best_obj       = get1("best_obj"),
    passes         = get1("passes"),
    accepted_swaps = get1("accepted_swaps"))
}
