## =============================================================================
##  05_diagnostics.R -- post-hoc evaluation of a returned design
##
##  Nothing here is ever used as a search target. The paper compares model-free
##  criteria, so information-matrix quantities enter only as diagnostics; keeping
##  them in a separate file makes that separation checkable rather than a claim.
##
##  All blocks return a named numeric vector with a FIXED key set, filled with NA
##  when a computation is not possible. Replications are combined with rbind, and
##  a block that sometimes returned fewer keys would silently misalign columns.
## =============================================================================


## -----------------------------------------------------------------------------
## Projection stability
## -----------------------------------------------------------------------------

#' Spectral summaries of randomly projected information matrices
#'
#' For each projection order q, samples `n_draw` subsets J of size q and
#' summarises the projected centered information matrix
#'     C_J = X_J' X_J - r_J r_J' / n.
#' Larger mean log-determinant means better-conditioned low-dimensional
#' projections, which is the property that matters when the active subspace is
#' small and unknown.
#'
#' Full C is rank-deficient whenever n - 1 < p, so its log-determinant is
#' uninformative; projecting to q << p restores a well-defined quantity and is
#' the reason this diagnostic replaces plain D-efficiency here.
#'
#' @param seed RNG seed. Pass the SAME seed for every method within a
#'   replication: the designs are then scored on identical subsets J, making the
#'   comparison paired and removing subset-sampling noise from method contrasts.
#' @return named numeric, keys `proj_q{q}_{logdet_mean,logdet_sd,logdet_q10,
#'   logdet_q50,logdet_q90,trC2_mean,trC2_q50,cond_q50,cond_q90}`.
proj_subset_stats <- function(X, q_vec = c(3, 4, 5), n_draw = 200L,
                              eps = 1e-8, tol = NULL, seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  stopifnot(all(q_vec >= 2), all(q_vec <= p))

  keys <- unlist(lapply(q_vec, function(q) paste0(
    "proj_q", q, "_",
    c("logdet_mean", "logdet_sd", "logdet_q10", "logdet_q50", "logdet_q90",
      "trC2_mean", "trC2_q50", "cond_q50", "cond_q90")
  )))
  out <- make_na_vec(keys)

  with_seed(seed, {
    for (q in q_vec) {
      logdet <- numeric(n_draw); trC2 <- numeric(n_draw); cond <- numeric(n_draw)

      for (b in seq_len(n_draw)) {
        XS <- X[, sample.int(p, q), drop = FALSE]
        rl <- compute_r_lambda(XS)
        CS <- compute_C(rl$r, rl$Lambda, n)

        logdet[b] <- logdet_pos(CS, eps = eps, tol = tol)
        st <- matrix_stats(CS, eps = eps, tol = tol)
        trC2[b] <- st$trC2
        cond[b] <- st$cond
      }

      qs <- safe_quantile(logdet, c(0.10, 0.50, 0.90))
      out[paste0("proj_q", q, "_logdet_mean")] <- safe_mean(logdet)
      out[paste0("proj_q", q, "_logdet_sd")]   <- safe_sd(logdet)
      out[paste0("proj_q", q, "_logdet_q10")]  <- qs[1L]
      out[paste0("proj_q", q, "_logdet_q50")]  <- qs[2L]
      out[paste0("proj_q", q, "_logdet_q90")]  <- qs[3L]
      out[paste0("proj_q", q, "_trC2_mean")]   <- safe_mean(trC2)
      out[paste0("proj_q", q, "_trC2_q50")]    <- safe_quantile(trC2, 0.50)
      out[paste0("proj_q", q, "_cond_q50")]    <- safe_quantile(cond, 0.50)
      out[paste0("proj_q", q, "_cond_q90")]    <- safe_quantile(cond, 0.90)
    }
  })

  out
}


## -----------------------------------------------------------------------------
## Robustness to lost runs and to dropped factors
## -----------------------------------------------------------------------------

#' Effect of deleting a fraction of runs
#'
#' Reports changes relative to the intact design, so the numbers are comparable
#' across scenarios of different size: log-determinant differences (additive on
#' the log scale) and trace / condition-number ratios.
#'
#' @return named numeric, keys `dropRow_{frac}_{dlogdet_med,dlogdet_q10,
#'   trC_ratio_med,trC2_ratio_med,cond_ratio_q90}`.
robust_drop_rows <- function(X, frac_vec = 0.10, R = 50L,
                             eps = 1e-8, tol = NULL, seed = NULL) {
  n <- nrow(X)
  stopifnot(all(frac_vec > 0), all(frac_vec < 1))

  rl0 <- compute_r_lambda(X)
  C0 <- compute_C(rl0$r, rl0$Lambda, n)
  st0 <- matrix_stats(C0, eps = eps, tol = tol)
  logdet0 <- logdet_pos(C0, eps = eps, tol = tol)

  keys <- unlist(lapply(frac_vec, function(f) paste0(
    "dropRow_", fmt_num_tag(f), "_",
    c("dlogdet_med", "dlogdet_q10", "trC_ratio_med", "trC2_ratio_med", "cond_ratio_q90")
  )))
  out <- make_na_vec(keys)

  with_seed(seed, {
    for (f in frac_vec) {
      tag <- fmt_num_tag(f)
      keep_n <- floor((1 - f) * n)
      if (keep_n < 2L) next

      d_logdet <- d_trC <- d_trC2 <- d_cond <- numeric(R)

      for (b in seq_len(R)) {
        Xd <- X[sample.int(n, keep_n), , drop = FALSE]
        rld <- compute_r_lambda(Xd)
        Cd <- compute_C(rld$r, rld$Lambda, nrow(Xd))
        std <- matrix_stats(Cd, eps = eps, tol = tol)

        d_logdet[b] <- logdet_pos(Cd, eps = eps, tol = tol) - logdet0
        d_trC[b]  <- if (st0$trC  == 0) NA_real_ else std$trC  / st0$trC
        d_trC2[b] <- if (st0$trC2 == 0) NA_real_ else std$trC2 / st0$trC2
        d_cond[b] <- if (!is.finite(st0$cond) || st0$cond == 0) NA_real_ else std$cond / st0$cond
      }

      out[paste0("dropRow_", tag, "_dlogdet_med")]    <- safe_median(d_logdet)
      out[paste0("dropRow_", tag, "_dlogdet_q10")]    <- safe_quantile(d_logdet, 0.10)
      out[paste0("dropRow_", tag, "_trC_ratio_med")]  <- safe_median(d_trC)
      out[paste0("dropRow_", tag, "_trC2_ratio_med")] <- safe_median(d_trC2)
      out[paste0("dropRow_", tag, "_cond_ratio_q90")] <- safe_quantile(d_cond, 0.90)
    }
  })

  out
}

#' Effect of restricting attention to a random subset of factors
#'
#' Complements `proj_subset_stats` at a much larger projection size: there the
#' interest is q around the plausible active-set size, here it is whether the
#' design degrades gracefully when a sizeable block of factors turns out to be
#' irrelevant.
#'
#' @return named numeric, keys `dropCol_{frac}_{logdet_med,logdet_q10,
#'   cond_q90,trC2_med}`.
robust_drop_cols <- function(X, frac_vec = 0.10, R = 50L,
                             eps = 1e-8, tol = NULL, seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  stopifnot(all(frac_vec > 0), all(frac_vec < 1))

  keys <- unlist(lapply(frac_vec, function(f) paste0(
    "dropCol_", fmt_num_tag(f), "_",
    c("logdet_med", "logdet_q10", "cond_q90", "trC2_med")
  )))
  out <- make_na_vec(keys)

  with_seed(seed, {
    for (f in frac_vec) {
      tag <- fmt_num_tag(f)
      p_keep <- floor((1 - f) * p)
      if (p_keep < 2L) next

      logdet <- trC2 <- cond <- numeric(R)

      for (b in seq_len(R)) {
        XS <- X[, sample.int(p, p_keep), drop = FALSE]
        rl <- compute_r_lambda(XS)
        CS <- compute_C(rl$r, rl$Lambda, n)

        logdet[b] <- logdet_pos(CS, eps = eps, tol = tol)
        st <- matrix_stats(CS, eps = eps, tol = tol)
        trC2[b] <- st$trC2
        cond[b] <- st$cond
      }

      out[paste0("dropCol_", tag, "_logdet_med")] <- safe_median(logdet)
      out[paste0("dropCol_", tag, "_logdet_q10")] <- safe_quantile(logdet, 0.10)
      out[paste0("dropCol_", tag, "_cond_q90")]   <- safe_quantile(cond, 0.90)
      out[paste0("dropCol_", tag, "_trC2_med")]   <- safe_median(trC2)
    }
  })

  out
}


## -----------------------------------------------------------------------------
## Full diagnostic block
## -----------------------------------------------------------------------------

#' Default diagnostic controls
#'
#' Values match the archived runs. `robust` is off by default because the
#' dropout profiles are not reported in the paper and account for a large share
#' of the evaluation cost; switch it on to regenerate the supplementary panels.
diag_control <- function(proj_q = c(3, 4, 5),
                         proj_n_draw = 200L,
                         robust = FALSE,
                         drop_row_frac = 0.10,
                         drop_col_frac = 0.10,
                         robust_R = 50L,
                         criteria = names(CRITERIA),
                         eps = 1e-8) {
  list(proj_q = proj_q, proj_n_draw = proj_n_draw,
       robust = robust, drop_row_frac = drop_row_frac,
       drop_col_frac = drop_col_frac, robust_R = robust_R,
       criteria = criteria, eps = eps)
}

#' Evaluate one design and return every reported diagnostic as a flat vector
#'
#' Sections, in output order:
#'   structural  V1, V2, B1, B2 and their efficiencies
#'   spectral    trC, trC2, lam_min, lam_max, cond, rank_pos of full C
#'   criteria    obj_<name> for every registered criterion
#'   projection  proj_q{q}_*
#'   robustness  dropRow_*, dropCol_*  (only when control$robust is TRUE)
#'
#' @param w1,w2,phi_scaling used for the reported `obj_phi` value only. The
#'   design has already been built at this point, so these affect reporting, not
#'   construction.
#' @param seed shared across methods within a replication; see `proj_subset_stats`.
design_diagnostics <- function(X, k, w1 = 1, w2 = 1, phi_scaling = "paper",
                               control = diag_control(), seed = NULL) {

  n <- nrow(X); p <- ncol(X)
  check_tcard(X, k = k, what = "design_diagnostics")

  rl <- compute_r_lambda(X)
  C <- compute_C(rl$r, rl$Lambda, n)
  st <- matrix_stats(C, eps = control$eps)

  V1 <- compute_V1(rl$r, n, p, k)
  V2 <- compute_V2(rl$Lambda, n, p, k)
  B <- compute_B1B2(X)
  Beff <- b_efficiency(B[["B1"]], B[["B2"]], n, p, k)

  structural <- c(
    V1 = V1, V2 = V2,
    V1_per_count = V1 / p, V2_per_count = V2 / choose(p, 2),
    V1_min = V1_min(n, p, k),
    B, Beff
  )

  spectral <- c(trC = st$trC, trC2 = st$trC2,
                lam_min = st$lam_min, lam_max = st$lam_max,
                cond = st$cond, rank_pos = st$rank_pos)

  crit <- criterion_profile(X, control$criteria, n, p, k,
                            w1 = w1, w2 = w2, phi_scaling = phi_scaling,
                            eps = control$eps,
                            minimax_seed = stream_seed(if (is.null(seed)) 1L else seed,
                                                       stream = "diag_minimax"))

  proj <- proj_subset_stats(X, q_vec = control$proj_q, n_draw = control$proj_n_draw,
                            eps = control$eps, seed = seed)

  out <- c(structural, spectral, crit, proj)

  if (isTRUE(control$robust)) {
    out <- c(out,
             robust_drop_rows(X, control$drop_row_frac, control$robust_R,
                              eps = control$eps, seed = seed),
             robust_drop_cols(X, control$drop_col_frac, control$robust_R,
                              eps = control$eps, seed = seed))
  }

  out
}
