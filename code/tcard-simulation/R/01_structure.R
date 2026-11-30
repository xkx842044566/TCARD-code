## =============================================================================
##  01_structure.R -- combinatorial and spectral summaries of a TCARD design
##
##  Notation follows the paper:
##    X       n x p binary design, X 1_p = k 1_n                        (Eq. 1)
##    r_i     replication count of factor i,  r = X' 1_n
##    lam_ij  pairwise concurrence of factors i,j,  Lambda = X'X
##    rbar    = n k / p            arithmetic replication target        (Eq. 4)
##    lambar  = n k (k-1) / (p(p-1)) arithmetic concurrence target      (Eq. 4)
##    C       = X' H X = Lambda - r r'/n, intercept-eliminated
##              information matrix for main effects                     (Eq. 16)
##    V1      = sum_i (r_i - rbar)^2                                    (Eq. 13)
##    V2      = sum_{i<j} (lam_ij - lambar)^2                           (Eq. 13)
##    B1, B2  GWLP components of order 1 and 2                          (Eq. 6)
## =============================================================================


## -----------------------------------------------------------------------------
## Counts and information matrix
## -----------------------------------------------------------------------------

#' Draw one feasible design row: a uniformly random k-subset of {1,...,p}
sample_row_k <- function(p, k) {
  row <- integer(p)
  row[sample.int(p, k)] <- 1L
  row
}

#' Replication vector r and concurrence matrix Lambda
#'
#' `Lambda = X'X` has the replication counts on its diagonal and the pairwise
#' concurrences off it, so both summaries come from a single crossproduct.
#'
#' @return list(r = numeric(p), Lambda = p x p matrix).
compute_r_lambda <- function(X) {
  Lambda <- crossprod(X)
  list(r = as.numeric(diag(Lambda)), Lambda = Lambda)
}

#' Intercept-eliminated information matrix C = Lambda - r r'/n
compute_C <- function(r, Lambda, n) Lambda - tcrossprod(r, r) / n

#' Arithmetic targets (rbar, lambar) of Eq. (4)
tcard_targets <- function(n, p, k) {
  list(rbar   = n * k / p,
       lambar = n * k * (k - 1) / (p * (p - 1)))
}

#' Upper-triangular concurrences as a plain vector (diagonal excluded)
upper_concurrences <- function(Lambda) {
  L <- Lambda
  diag(L) <- 0
  L[upper.tri(L, diag = FALSE)]
}


## -----------------------------------------------------------------------------
## Dispersion summaries V1, V2  (Eq. 13)
## -----------------------------------------------------------------------------

#' Replication imbalance V1(X) = sum_i (r_i - rbar)^2
#'
#' Raw sum, NOT divided by p. The per-count scaling 1/p appears only in
#' Phi_BCD (Eq. 14) and is applied there; see 02_criteria.R.
compute_V1 <- function(r, n, p, k) {
  sum((r - n * k / p)^2)
}

#' Concurrence dispersion V2(X) = sum_{i<j} (lam_ij - lambar)^2
#'
#' Raw sum, NOT divided by choose(p, 2). See `compute_V1`.
compute_V2 <- function(Lambda, n, p, k) {
  lambar <- n * k * (k - 1) / (p * (p - 1))
  sum((upper_concurrences(Lambda) - lambar)^2)
}

#' Smallest attainable value of V1 for the given (n, p, k)
#'
#' When p does not divide nk the target rbar is not an integer and V1 cannot
#' reach 0. The minimum is attained by the two-level replication vector with
#' entries in {floor(rbar), ceiling(rbar)}. Used as the reference point for
#' B1-efficiency and for interpreting how much replication slack a design has.
V1_min <- function(n, p, k) {
  rbar <- n * k / p
  lo <- floor(rbar); hi <- ceiling(rbar)
  n_lo <- p * hi - n * k                 # number of columns held at floor(rbar)
  r_ideal <- c(rep(lo, n_lo), rep(hi, p - n_lo))
  sum((r_ideal - rbar)^2)
}


## -----------------------------------------------------------------------------
## Generalised word-length pattern components B1, B2  (Eq. 6)
## -----------------------------------------------------------------------------

#' GWLP components of order 1 and 2 from the J-characteristics
#'
#' With the +/-1 recoding implied by the J-characteristics,
#'   J1_i  = n - 2 r_i,   J2_ij = n - 2(r_i + r_j) + 4 lam_ij,
#'   B1    = sum_i J1_i^2 / n^2,   B2 = sum_{i<j} J2_ij^2 / n^2.
#' B1 and B2 measure aliasing of main effects with the intercept and with each
#' other; they are reported as efficiencies (see `b_efficiency`).
#'
#' @return named numeric c(B1, B2).
compute_B1B2 <- function(X) {
  n <- nrow(X)
  rl <- compute_r_lambda(X)
  r <- rl$r

  rsum <- outer(r, r, "+")
  upper_rsum <- rsum[upper.tri(rsum, diag = FALSE)]
  upper_lam <- upper_concurrences(rl$Lambda)

  J1 <- n - 2 * r
  J2 <- n - 2 * upper_rsum + 4 * upper_lam

  c(B1 = sum(J1^2) / n^2,
    B2 = sum(J2^2) / n^2)
}

#' Reference values of B1 and B2 at perfect balance
#'
#' Evaluating the B1/B2 formulas at r_i == rbar and lam_ij == lambar gives the
#' value attained by the full k-combination design X_full (all choose(p,k) runs),
#' which the paper uses as the ideal reference. X_full generally has a different
#' run size, so this is a bound rather than an attainable competitor at run size n.
#'
#' @return named numeric c(B1_ref, B2_ref).
b_reference <- function(n, p, k) {
  tg <- tcard_targets(n, p, k)
  J1_star <- n - 2 * tg$rbar
  J2_star <- n - 4 * tg$rbar + 4 * tg$lambar
  c(B1_ref = p * J1_star^2 / n^2,
    B2_ref = choose(p, 2) * J2_star^2 / n^2)
}

#' B1- and B2-efficiency: reference / observed, capped at 1 up to rounding
#'
#' Values near 1 mean the design is close to the best aliasing structure
#' available under the cardinality constraint. `eps` guards the case where both
#' numerator and denominator vanish (perfectly balanced design at an integer
#' target), which would otherwise give 0/0.
b_efficiency <- function(B1, B2, n, p, k, eps = 1e-10) {
  ref <- b_reference(n, p, k)
  c(B1_eff = (ref[["B1_ref"]] + eps) / (B1 + eps),
    B2_eff = (ref[["B2_ref"]] + eps) / (B2 + eps))
}


## -----------------------------------------------------------------------------
## Spectral summaries of C
## -----------------------------------------------------------------------------

#' Eigenvalues of C with a relative positivity threshold
#'
#' C is singular by construction (the centering projection kills 1_p) and is
#' further rank-deficient whenever n - 1 < p, which is the norm in these
#' settings. A relative tolerance separates structural zeros from genuinely
#' small positive eigenvalues, so `lam_min` and `logdet` describe the design's
#' estimable subspace rather than numerical noise.
#'
#' @param eps ridge added before decomposition, for numerical stability only.
#' @param tol absolute positivity threshold; default 1e-8 * max eigenvalue.
eig_pos <- function(C, eps = 1e-8, tol = NULL) {
  ev <- eigen(C + diag(eps, ncol(C)), symmetric = TRUE, only.values = TRUE)$values
  ev <- sort(ev)
  if (is.null(tol)) tol <- 1e-8 * max(ev)
  list(ev = ev, ev_pos = ev[ev > tol], tol = tol)
}

#' Log-determinant over the positive spectrum of C
logdet_pos <- function(C, eps = 1e-8, tol = NULL) {
  e <- eig_pos(C, eps = eps, tol = tol)
  if (!length(e$ev_pos)) return(NA_real_)
  sum(log(e$ev_pos))
}

#' Trace, squared Frobenius norm, extreme positive eigenvalues, condition number
#'
#' `trC2 = sum(C * C)` is the (M,S)-optimality S-criterion; with trace held
#' fixed, smaller trC2 means less eigenvalue dispersion.
matrix_stats <- function(C, eps = 1e-8, tol = NULL) {
  e <- eig_pos(C, eps = eps, tol = tol)
  has_pos <- length(e$ev_pos) > 0L

  list(
    trC      = sum(diag(C)),
    trC2     = sum(C * C),
    lam_min  = if (has_pos) min(e$ev_pos) else 0,
    lam_max  = if (has_pos) max(e$ev_pos) else 0,
    cond     = if (has_pos) max(e$ev_pos) / min(e$ev_pos) else Inf,
    rank_pos = if (has_pos) length(e$ev_pos) else 0L,
    tol      = e$tol
  )
}
