############################################################
## TCARD Simulation Framework (R)
## Each row has exactly k ones; X is n x p binary matrix.
## Baselines: Random, Greedy replication, Greedy + pair penalty
## Optimizers: Local search under different objectives:
##   - Phi (your criterion)
##   - D-opt (max logdet(C))
##   - A-opt (min tr((C+epsI)^-1))
##   - E-opt (max lambda_min(C))
## Weight tuning: sweep w1 (fix w2=1) and evaluate.
############################################################

## --------------------------
## Utilities: initialization
## --------------------------
set.seed(1)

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


comb2 <- function(x) x * (x - 1) / 2

## Build an n x p binary row with exactly k ones
sample_row_k <- function(p, k) {
  idx <- sample.int(p, k)
  row <- integer(p)
  row[idx] <- 1L
  row
}

## Compute r (replications) and Lambda (pair concurrences) from X
compute_r_lambda <- function(X) {
  r <- colSums(X)
  Lambda <- crossprod(X)  # p x p; diag= r
  list(r = as.numeric(r), Lambda = Lambda)
}

## For intercept-eliminated main effects: C = X' H X = Lambda - (1/n) r r'
compute_C_from_rLambda <- function(r, Lambda, n) {
  C <- Lambda - tcrossprod(r, r) / n
  C
}

lambda_bar <- function(n, p, k) n * k * (k - 1) / (p * (p - 1))

## Safe eigen-based stats
eig_pos <- function(C, eps = 1e-8, tol = NULL) {
  p <- ncol(C)
  ev <- eigen(C + diag(eps, p), symmetric = TRUE, only.values = TRUE)$values
  ev <- sort(ev)
  if (is.null(tol)) tol <- 1e-8 * max(ev)  # 相对阈值更稳健
  ev_pos <- ev[ev > tol]
  list(ev = ev, ev_pos = ev_pos, tol = tol)
}

lam_min_pos <- function(C, eps = 1e-8) {
  e <- eig_pos(C, eps)
  if (length(e$ev_pos) == 0) return(0)  # 极端秩亏
  min(e$ev_pos)
}

B1B2_stats <- function(X, k) {
  n <- nrow(X); p <- ncol(X)
  rl <- compute_r_lambda(X)
  r <- as.numeric(rl$r)
  Lambda <- rl$Lambda
  
  # Extract upper-triangular concurrences (j < l)
  L <- Lambda
  diag(L) <- 0
  upper_lam <- L[upper.tri(L, diag = FALSE)]
  
  # For each pair (j,l), need r_j + r_l aligned with upper_lam ordering.
  # Build (r_j + r_l) in the same upper-triangular order.
  rsum_mat <- outer(r, r, "+")
  diag(rsum_mat) <- NA
  upper_rsum <- rsum_mat[upper.tri(rsum_mat, diag = FALSE)]
  
  # J-characteristics per your definition
  J1 <- n - 2 * r
  J2 <- n - 2 * upper_rsum + 4 * upper_lam
  
  # Paper definitions (L2)
  B1 <- sum(J1^2) / n^2
  B2 <- sum(J2^2) / n^2
  
  c(
    B1 = B1, B2 = B2
  )
}

GWLP_stats_fast <- function(X,
                            transfer = TRUE,
                            include_A0 = FALSE,
                            block_size = NULL) {
  X <- as.matrix(X)
  n <- nrow(X); m <- ncol(X)
  if (n == 0L || m == 0L) stop("X must be a non-empty matrix.")
  
  # Map 0/1 -> +/-1 if requested: 0 -> +1, 1 -> -1
  # (matches your previous transfer convention)
  if (transfer) {
    storage.mode(X) <- "double"
    D <- 1 - 2 * X
  } else {
    D <- X
    storage.mode(D) <- "double"
  }
  
  # Count ordered-pair Hamming distances d in {0,...,m} across all (i,i')
  # Using dot product: <Di,Di'> = m - 2 d  => d = (m - dot)/2
  cnt <- integer(m + 1L)
  
  if (is.null(block_size)) {
    G <- tcrossprod(D)  # n x n
    dmat <- (m - G) / 2
    dint <- as.integer(round(dmat))  # guard against tiny FP noise
    cnt <- tabulate(dint + 1L, nbins = m + 1L)
  } else {
    block_size <- as.integer(block_size)
    if (block_size <= 0L) stop("block_size must be a positive integer or NULL.")
    
    for (s in seq.int(1L, n, by = block_size)) {
      idx <- s:min(n, s + block_size - 1L)
      Gblk <- D[idx, , drop = FALSE] %*% t(D)  # (|idx|) x n
      dblk <- as.integer(round((m - Gblk) / 2))
      cnt <- cnt + tabulate(dblk + 1L, nbins = m + 1L)
    }
  }
  
  # Compute S_k = sum_{i,i'} K_k(d_{ii'}) via recurrence (vectorized over d)
  dvals <- 0:m
  S <- numeric(m + 1L)
  
  # K_0(d) = 1
  K_prev <- rep(1, m + 1L)
  S[1L] <- sum(cnt * K_prev)
  
  if (m >= 1L) {
    # K_1(d) = m - 2d
    K_curr <- m - 2 * dvals
    S[2L] <- sum(cnt * K_curr)
    
    if (m >= 2L) {
      # Recurrence:
      # (k+1) K_{k+1}(d) = (m-2d) K_k(d) - (m-k+1) K_{k-1}(d),  k>=1
      for (k in 1:(m - 1L)) {
        K_next <- ((m - 2 * dvals) * K_curr - (m - k + 1L) * K_prev) / (k + 1L)
        S[k + 2L] <- sum(cnt * K_next)
        K_prev <- K_curr
        K_curr <- K_next
      }
    }
  }
  
  A <- S / (n^2)
  
  if (!include_A0) {
    A <- A[-1L]
    names(A) <- paste0("A", 1:m)
  } else {
    names(A) <- paste0("A", 0:m)
  }
  A
}

matrix_stats <- function(C, eps = 1e-8, tol = NULL) {
  p <- ncol(C)
  e <- eig_pos(C, eps = eps, tol = tol)
  trC  <- sum(diag(C))
  trC2 <- sum(C * C)
  if (length(e$ev_pos) == 0) {
    lam_min_pos <- 0
    lam_max_pos <- 0
    cond_pos <- Inf
    rank_pos <- 0L
  } else {
    lam_min_pos <- min(e$ev_pos)
    lam_max_pos <- max(e$ev_pos)
    cond_pos <- lam_max_pos / lam_min_pos
    rank_pos <- length(e$ev_pos)
  }
  
  list(
    trC = trC,
    trC2 = trC2,
    lam_min = lam_min_pos,
    lam_max = lam_max_pos,
    cond = cond_pos,
    rank_pos = rank_pos,
    tol = e$tol
  )
}


## --------------------------
## Helpers for "strong unified" outputs
## --------------------------

fmt_frac <- function(frac) {
  # 0.10 -> "0p1", 0.05 -> "0p05"
  s <- format(frac, scientific = FALSE, trim = TRUE)
  s <- gsub("\\.", "p", s)
  s
}

safe_quantile <- function(x, probs) {
  if (length(x) == 0 || all(!is.finite(x))) return(rep(NA_real_, length(probs)))
  as.numeric(stats::quantile(x, probs = probs, names = FALSE, na.rm = TRUE))
}

safe_mean <- function(x) {
  if (length(x) == 0 || all(!is.finite(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}
safe_sd <- function(x) {
  if (length(x) == 0 || all(!is.finite(x))) return(NA_real_)
  sd(x, na.rm = TRUE)
}
safe_median <- function(x) {
  if (length(x) == 0 || all(!is.finite(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

# logdet on positive spectrum (consistent with rank-deficiency + eig_pos)
logdet_pos <- function(C, eps = 1e-8, tol = NULL) {
  e <- eig_pos(C, eps = eps, tol = tol)
  if (length(e$ev_pos) == 0) return(NA_real_)
  sum(log(e$ev_pos))
}

# Create a named numeric vector filled with NA for a fixed set of keys
make_na_vec <- function(keys) {
  out <- rep(NA_real_, length(keys))
  names(out) <- keys
  out
}

## --------------------------
## 1) Projection subset stability (strong unified)
## --------------------------
proj_subset_stats_strong <- function(X,
                                     q_vec = c(3,4,5),
                                     n_draw = 200,
                                     eps = 1e-8,
                                     tol = NULL,
                                     seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  stopifnot(all(q_vec >= 2), all(q_vec <= p))
  
  # fixed keys
  keys <- unlist(lapply(q_vec, function(q) {
    c(
      paste0("proj_q", q, "_logdet_mean"),
      paste0("proj_q", q, "_logdet_sd"),
      paste0("proj_q", q, "_logdet_q10"),
      paste0("proj_q", q, "_logdet_q50"),
      paste0("proj_q", q, "_logdet_q90"),
      paste0("proj_q", q, "_trC2_mean"),
      paste0("proj_q", q, "_trC2_q50"),
      paste0("proj_q", q, "_cond_q50"),
      paste0("proj_q", q, "_cond_q90")
    )
  }))
  out <- make_na_vec(keys)
  
  with_seed(seed, {
    for (q in q_vec) {
      logdet_vals <- numeric(n_draw)
      trC2_vals   <- numeric(n_draw)
      cond_vals   <- numeric(n_draw)
      
      for (b in seq_len(n_draw)) {
        S <- sample.int(p, q)
        XS <- X[, S, drop = FALSE]
        rl <- compute_r_lambda(XS)
        CS <- compute_C_from_rLambda(rl$r, rl$Lambda, n)
        
        logdet_vals[b] <- logdet_pos(CS, eps = eps, tol = tol)
        
        st <- matrix_stats(CS, eps = eps, tol = tol)
        trC2_vals[b] <- st$trC2
        cond_vals[b] <- st$cond
      }
      
      q10q50q90 <- safe_quantile(logdet_vals, c(0.10, 0.50, 0.90))
      out[paste0("proj_q", q, "_logdet_mean")] <- safe_mean(logdet_vals)
      out[paste0("proj_q", q, "_logdet_sd")]   <- safe_sd(logdet_vals)
      out[paste0("proj_q", q, "_logdet_q10")]  <- q10q50q90[1]
      out[paste0("proj_q", q, "_logdet_q50")]  <- q10q50q90[2]
      out[paste0("proj_q", q, "_logdet_q90")]  <- q10q50q90[3]
      
      out[paste0("proj_q", q, "_trC2_mean")]   <- safe_mean(trC2_vals)
      out[paste0("proj_q", q, "_trC2_q50")]    <- safe_quantile(trC2_vals, 0.50)
      
      out[paste0("proj_q", q, "_cond_q50")]    <- safe_quantile(cond_vals, 0.50)
      out[paste0("proj_q", q, "_cond_q90")]    <- safe_quantile(cond_vals, 0.90)
    }
  })
  
  out
}

## --------------------------
## 2) Robustness: drop rows (strong unified)
## --------------------------
robust_drop_rows_stats_strong <- function(X,
                                          frac_vec = c(0.05, 0.10, 0.20),
                                          R = 50,
                                          eps = 1e-8,
                                          tol = NULL,
                                          seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  stopifnot(all(frac_vec > 0), all(frac_vec < 1))
  
  # baseline
  rl0 <- compute_r_lambda(X)
  C0 <- compute_C_from_rLambda(rl0$r, rl0$Lambda, n)
  st0 <- matrix_stats(C0, eps = eps, tol = tol)
  logdet0 <- logdet_pos(C0, eps = eps, tol = tol)
  
  # fixed keys
  keys <- unlist(lapply(frac_vec, function(frac) {
    ftag <- fmt_frac(frac)
    c(
      paste0("dropRow_", ftag, "_dlogdet_med"),
      paste0("dropRow_", ftag, "_dlogdet_q10"),
      paste0("dropRow_", ftag, "_trC_ratio_med"),
      paste0("dropRow_", ftag, "_trC2_ratio_med"),
      paste0("dropRow_", ftag, "_cond_ratio_q90")
    )
  }))
  out <- make_na_vec(keys)
  
  with_seed(seed, {
    for (frac in frac_vec) {
      ftag <- fmt_frac(frac)
      keep_n <- floor((1 - frac) * n)
      if (keep_n < 2) next
      
      d_logdet <- numeric(R)
      d_trC    <- numeric(R)
      d_trC2   <- numeric(R)
      d_cond   <- numeric(R)
      
      for (r in seq_len(R)) {
        keep <- sample.int(n, size = keep_n)
        Xd <- X[keep, , drop = FALSE]
        rld <- compute_r_lambda(Xd)
        Cd  <- compute_C_from_rLambda(rld$r, rld$Lambda, nrow(Xd))
        std <- matrix_stats(Cd, eps = eps, tol = tol)
        logdetd <- logdet_pos(Cd, eps = eps, tol = tol)
        
        d_logdet[r] <- logdetd - logdet0
        d_trC[r]    <- ifelse(st0$trC  == 0, NA_real_, std$trC  / st0$trC)
        d_trC2[r]   <- ifelse(st0$trC2 == 0, NA_real_, std$trC2 / st0$trC2)
        d_cond[r]   <- ifelse(!is.finite(st0$cond) || st0$cond == 0, NA_real_, std$cond / st0$cond)
      }
      
      out[paste0("dropRow_", ftag, "_dlogdet_med")]    <- safe_median(d_logdet)
      out[paste0("dropRow_", ftag, "_dlogdet_q10")]    <- safe_quantile(d_logdet, 0.10)
      out[paste0("dropRow_", ftag, "_trC_ratio_med")]  <- safe_median(d_trC)
      out[paste0("dropRow_", ftag, "_trC2_ratio_med")] <- safe_median(d_trC2)
      out[paste0("dropRow_", ftag, "_cond_ratio_q90")] <- safe_quantile(d_cond, 0.90)
    }
  })
  
  out
}

## --------------------------
## 3) Robustness: drop cols (strong unified)
## --------------------------
robust_drop_cols_stats_strong <- function(X,
                                          frac_vec = c(0.10, 0.20, 0.30),
                                          R = 50,
                                          eps = 1e-8,
                                          tol = NULL,
                                          seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  stopifnot(all(frac_vec > 0), all(frac_vec < 1))
  
  keys <- unlist(lapply(frac_vec, function(frac) {
    ftag <- fmt_frac(frac)
    c(
      paste0("dropCol_", ftag, "_logdet_med"),
      paste0("dropCol_", ftag, "_logdet_q10"),
      paste0("dropCol_", ftag, "_cond_q90"),
      paste0("dropCol_", ftag, "_trC2_med")
    )
  }))
  out <- make_na_vec(keys)
  
  with_seed(seed, {
    for (frac in frac_vec) {
      ftag <- fmt_frac(frac)
      p_keep <- floor((1 - frac) * p)
      if (p_keep < 2) next
      
      logdet_vals <- numeric(R)
      trC2_vals   <- numeric(R)
      cond_vals   <- numeric(R)
      
      for (r in seq_len(R)) {
        S <- sample.int(p, p_keep)
        XS <- X[, S, drop = FALSE]
        rl <- compute_r_lambda(XS)
        CS <- compute_C_from_rLambda(rl$r, rl$Lambda, n)
        
        logdet_vals[r] <- logdet_pos(CS, eps = eps, tol = tol)
        
        st <- matrix_stats(CS, eps = eps, tol = tol)
        trC2_vals[r] <- st$trC2
        cond_vals[r] <- st$cond
      }
      
      out[paste0("dropCol_", ftag, "_logdet_med")] <- safe_median(logdet_vals)
      out[paste0("dropCol_", ftag, "_logdet_q10")] <- safe_quantile(logdet_vals, 0.10)
      out[paste0("dropCol_", ftag, "_cond_q90")]   <- safe_quantile(cond_vals, 0.90)
      out[paste0("dropCol_", ftag, "_trC2_med")]   <- safe_median(trC2_vals)
    }
  })
  
  out
}

## --------------------------
## Optional: one wrapper that returns ALL stability metrics with fixed keys
## --------------------------
evaluate_stability_block <- function(X,
                                     proj_q_vec = c(3,4,5),
                                     proj_n_draw = 200,
                                     drop_row_frac_vec = c(0.10),
                                     drop_col_frac_vec = c(0.10),
                                     robust_R = 50,
                                     eps = 1e-8,
                                     tol = NULL,
                                     seed = NULL) {
  c(
    proj_subset_stats_strong(X, q_vec = proj_q_vec, n_draw = proj_n_draw, eps = eps, tol = tol, seed = seed),
    robust_drop_rows_stats_strong(X, frac_vec = drop_row_frac_vec, R = robust_R, eps = eps, tol = tol, seed = seed),
    robust_drop_cols_stats_strong(X, frac_vec = drop_col_frac_vec, R = robust_R, eps = eps, tol = tol, seed = seed)
  )
}

## --------------------------
## Objectives
## --------------------------
## Your Phi: w1 * replication imbalance + w2 * concurrence dispersion vs global bar-lambda
term1_min_theory <- function(n, p, k) {
  rbar <- n * k / p
  f <- floor(rbar); cnum <- ceiling(rbar)
  s <- p * cnum - n * k
  r_vec <- c(rep(f, s), rep(cnum, p - s))
  sum((r_vec - rbar)^2) / p   # <-- this matches term1's scale
}


## --------------------------
## Maximin (packing): maximize min pairwise Hamming distance
## Return NEGATIVE so you can MINIMIZE it.
## --------------------------
obj_maximin <- function(X) {
  k <- sum(X[1,])
  G <- tcrossprod(X); diag(G) <- NA
  D <- 2 * (k - G)                    # Hamming since fixed k
  D[lower.tri(D, diag = TRUE)] <- NA
  -min(D, na.rm = TRUE)
}

## --------------------------
## Minimax (covering radius) on Z_k (approx via random candidates)
## Smaller is better.
## --------------------------
obj_minimax <- function(X, n_cand = 5000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X); p <- ncol(X); k <- sum(X[1,])
  
  # random candidates z in {0,1}^p with exactly k ones
  Z <- matrix(0L, n_cand, p)
  for (t in 1:n_cand) Z[t, sample.int(p, k)] <- 1L
  
  # distances: d(z, x) = 2*(k - overlap), overlap = Z %*% t(X)
  Dzx <- 2L * (k - (Z %*% t(X)))
  d_near <- apply(Dzx, 1, min)
  max(d_near)
}

## --------------------------
## Average pairwise distance (maximize spread)
## Return NEGATIVE mean so you can MINIMIZE it.
## --------------------------
obj_avgdist <- function(X) {
  k <- sum(X[1,])
  G <- tcrossprod(X); diag(G) <- NA
  D <- 2 * (k - G)
  D[lower.tri(D, diag = TRUE)] <- NA
  -mean(D, na.rm = TRUE)
}

## --------------------------
## Variance of pairwise distances (regularity; smaller is better)
## --------------------------
obj_vardist <- function(X) {
  k <- sum(X[1,])
  G <- tcrossprod(X); diag(G) <- NA
  D <- 2 * (k - G)
  D[lower.tri(D, diag = TRUE)] <- NA
  var(D, na.rm = TRUE)
}

## --------------------------
## Riesz / Energy: sum d^{-s}  (smaller is better)
## (Your current "maxmin" potential is essentially this family.)
## --------------------------
obj_riesz <- function(X, s = 2) {
  k <- sum(X[1,])
  G <- tcrossprod(X); diag(G) <- NA
  D <- 2 * (k - G)
  D[lower.tri(D, diag = TRUE)] <- NA
  if (any(D == 0, na.rm = TRUE)) return(Inf)
  sum(D^(-s), na.rm = TRUE)
}

## Morris–Mitchell Phi_p: (sum d^{-p})^(1/p)  (smaller is better)
obj_phip <- function(X, power = 2) {
  k_row <- sum(X[1,])
  
  # overlap counts: lambda_ij = x_i^T x_j
  G <- tcrossprod(X)   # n x n
  diag(G) <- NA     # ignore i=j
  
  # Hamming distance under fixed row-sum k_row
  D <- 2 * (k_row - G)
  
  # keep upper triangle only
  D[lower.tri(D, diag = TRUE)] <- NA
  
  # handle duplicates (distance 0) -> objective becomes Inf (worst)
  if (any(D == 0, na.rm = TRUE)) return(Inf)
  
  inv_dk <- (1 / (D^power))[!is.na(D)]
  delta <- sum(inv_dk)^(1 / power)
  
  return(delta)
}


## --------------------------
## Marginal balance (replication imbalance): term1 scale
## (Uses your r vector)
## --------------------------
obj_V1 <- function(r, n, p, k) {
  rbar <- n * k / p
  sum((r - rbar)^2) / p
}

## --------------------------
## Pairwise balance (concurrence dispersion): term2 scale
## (Uses your Lambda and your lambda_bar(n,p,k))
## --------------------------
obj_V2 <- function(Lambda, n, p, k) {
  lam_bar <- lambda_bar(n, p, k)
  L <- Lambda; diag(L) <- 0
  u <- L[upper.tri(L)]
  sum((u - lam_bar)^2) / choose(p, 2)
}




obj_phi <- function(r, Lambda, n, p, k, w1, w2, rho=0.10) {
  rbar <- n * k / p
  lam_bar <- lambda_bar(n, p, k)
  # replication imbalance
  term1 <- sum((r - rbar)^2)/p
  # concurrence dispersion (upper triangle only)
  L <- Lambda
  diag(L) <- 0
  upper <- L[upper.tri(L)]
  term2 <- sum((upper - lam_bar)^2)/choose(p, 2)
  #w1 * term1 + w2 * term2
  # 带宽阈值：允许 term1 在 (1+rho)*B1_min 以内自由波动
  tau <- (1 + rho) * term1_min_theory(n, p, k)
  
  # 只惩罚超出带宽的部分（避免把 r 锁死）
  w2 * term2 + w1 * pmax(term1 - tau, 0)
}


## Model-aligned objective Psi (optional; stronger theory):
## w1 * sum(r-rbar)^2 + w2 * sum_{i<j} (lambda_ij - r_i r_j/n)^2
obj_phiold <- function(r, Lambda, n, p, k, w1, w2) {
  rbar <- n * k / p
  lam_bar <- lambda_bar(n, p, k)
  term1 <- sum((r - rbar)^2)/p
  L <- Lambda
  diag(L) <- 0
  # targets vary with r
  target <- tcrossprod(r, r) / n
  diag(target) <- 0
  upper <- L[upper.tri(L)]
  term2 <- sum((upper - lam_bar)^2)/choose(p, 2)
  # targ_u <- target[upper.tri(target)]
  # term2 <- sum((upper - targ_u)^2)/choose(p, 2)
  w1 * term1 + w2 * term2
}


obj_psi <- function(r, Lambda, n, p, k, w1, w2) {
  rbar <- n * k / p
  term1 <- sum((r - rbar)^2)/p
  L <- Lambda
  diag(L) <- 0
  # targets vary with r
  target <- tcrossprod(r, r) / n
  diag(target) <- 0
  upper <- L[upper.tri(L)]
  #term2 <- sum((upper - lam_bar)^2)/choose(p, 2)
  targ_u <- target[upper.tri(target)]
  term2 <- sum((upper - targ_u)^2)/choose(p, 2)
  w1 * term1 + w2 * term2
}

## D-opt: maximize logdet(C+epsI) <=> minimize -logdet
obj_Dopt <- function(r, Lambda, n, eps = 1e-8) {
  C <- compute_C_from_rLambda(r, Lambda, n)
  # p <- length(r)
  # Ce <- C + diag(eps, p)
  # ev <- eigen(Ce, symmetric = TRUE, only.values = TRUE)$values
  # -sum(log(ev))
  e <- eig_pos(C, eps)
  if (length(e$ev_pos) == 0) return(Inf)
  -sum(log(e$ev_pos))
}

## A-opt: minimize tr((C+epsI)^-1)
obj_Aopt <- function(r, Lambda, n, eps = 1e-8) {
  C <- compute_C_from_rLambda(r, Lambda, n)
  # p <- length(r)
  # Ce <- C + diag(eps, p)
  # ev <- eigen(Ce, symmetric = TRUE, only.values = TRUE)$values
  # sum(1 / ev)
  e <- eig_pos(C, eps)
  if (length(e$ev_pos) == 0) return(Inf)
  sum(1 / e$ev_pos)
}

## E-opt: maximize lambda_min(C+epsI) <=> minimize -lambda_min
obj_Eopt <- function(r, Lambda, n, eps = 1e-8) {
  C <- compute_C_from_rLambda(r, Lambda, n)
  # p <- length(r)
  # Ce <- C + diag(eps, p)
  # ev <- eigen(Ce, symmetric = TRUE, only.values = TRUE)$values
  # -min(ev)
  e <- eig_pos(C, eps)
  if (length(e$ev_pos) == 0) return(Inf)
  -min(e$ev_pos)
}

## --------------------------
## MATLAB E(s^2) Criterion Integration
## --------------------------

## 核心 E(s^2) 函数
## 对应 MATLAB: ESsq=sum(sum(triu(M,1).^2))/((k*(k+1))/2)
obj_Essq <- function(X) {
  n <- nrow(X); p <- ncol(X)
  Z <- 2*X - 1
  Xtil <- cbind(1, Z)
  S <- crossprod(Xtil)  # (p+1)x(p+1)
  
  # intercept-factor block (u=1, v=2..p+1)
  s1 <- S[1, 2:(p+1)]
  s1_bar <- mean(s1)
  term_IF <- sum((s1 - s1_bar)^2)
  
  # factor-factor block (u,v=2..p+1, u<v)
  FF <- S[2:(p+1), 2:(p+1)]
  off <- FF[upper.tri(FF, diag = FALSE)]
  off_bar <- mean(off)
  term_FF <- sum((off - off_bar)^2)
  
  term_IF + term_FF
}

criteria_fc <- function(D, OC, k, w1=1, w2=1, eps=1e-8, gamma=0) {
  n <- nrow(D); p <- ncol(D)
  rl <- compute_r_lambda(D)
  r <- rl$r; Lambda <- rl$Lambda
  #C <- compute_C_from_rLambda(r, Lambda, n)
  
  if (OC == "phi") return(obj_phi(r, Lambda, n, p, k, w1, w2))
  if (OC == "phiold") return(obj_phiold(r, Lambda, n, p, k, w1, w2))
  if (OC == "psi") return(obj_psi(r, Lambda, n, p, k, w1, w2))
  if (OC == "D")   return(obj_Dopt(r, Lambda, n, eps))
  if (OC == "A")   return(obj_Aopt(r, Lambda, n, eps))
  if (OC == "E")   return(obj_Eopt(r, Lambda, n, eps))
  if (OC == "Essq") return(obj_Essq(D)) 
  if (OC == "phip") return(obj_phip(D))
  if (OC == "maximin") return(obj_maximin(D))
  if (OC == "minimax") return(obj_minimax(D))
  if (OC == "avgdist") return(obj_avgdist(D))
  if (OC == "V1") return(obj_V1(r, n, p, k))
  if (OC == "V2") return(obj_V2(Lambda, n, p, k))
  stop("Unknown OC")
}


criteria_from_rLambda <- function(r, Lambda, D, OC, n, p, k, w1 = 1, w2 = 1, eps = 1e-8, gamma = 0) {
  if (OC == "phi")    return(obj_phi(r, Lambda, n, p, k, w1, w2))
  if (OC == "phiold") return(obj_phiold(r, Lambda, n, p, k, w1, w2))
  if (OC == "psi")    return(obj_psi(r, Lambda, n, p, k, w1, w2))
  if (OC == "D")      return(obj_Dopt(r, Lambda, n, eps))
  if (OC == "A")      return(obj_Aopt(r, Lambda, n, eps))
  if (OC == "E")      return(obj_Eopt(r, Lambda, n, eps))
  if (OC == "Essq")   return(obj_Essq(D))
  if (OC == "phip") return(obj_phip(D))
  if (OC == "maximin") return(obj_maximin(D))
  if (OC == "minimax") return(obj_minimax(D))
  if (OC == "avgdist") return(obj_avgdist(D))
  if (OC == "V1") return(obj_V1(r, n, p, k))
  if (OC == "V2") return(obj_V2(Lambda, n, p, k))
  stop("Unknown OC")
}

## --------------------------
## Baseline design generators
## --------------------------

## Random TCARD: each row is random k-subset
gen_random_tcard <- function(n, p, k) {
  X <- matrix(0L, n, p)
  for (t in 1:n) X[t, ] <- sample_row_k(p, k)
  X
}

## Greedy replication: each row picks currently least used factors (ties random)
gen_greedy_rep <- function(n, p, k) {
  X <- matrix(0L, n, p)
  r <- integer(p)
  for (t in 1:n) {
    ord <- order(r, runif(p))  # random tie-break
    S <- ord[1:k]
    X[t, S] <- 1L
    r[S] <- r[S] + 1L
  }
  X
}

## Greedy replication + pair penalty:
## Each row chooses k factors minimizing (alpha * replication + pair_count)
gen_greedy_rep_pair <- function(n, p, k, alpha = 1.0) {
  X <- matrix(0L, n, p)
  r <- integer(p)
  Lambda <- matrix(0, p, p)
  for (t in 1:n) {
    S <- integer(0)
    for (s in 1:k) {
      candidates <- which(!(1:p %in% S))
      # cost = alpha * r_i + current co-occurrence with already chosen S
      pair_cost <- if (length(S) == 0) rep(0, length(candidates)) else {
        rowSums(Lambda[candidates, S, drop = FALSE])
      }
      cost <- alpha * r[candidates] + pair_cost
      i <- candidates[which.min(cost + 1e-6 * runif(length(cost)))]
      S <- c(S, i)
    }
    X[t, S] <- 1L
    r[S] <- r[S] + 1L
    # update Lambda for pairs in S
    if (k >= 2) {
      for (a in 1:(k-1)) for (b in (a+1):k) {
        i <- S[a]; j <- S[b]
        Lambda[i, j] <- Lambda[i, j] + 1
        Lambda[j, i] <- Lambda[j, i] + 1
      }
    }
  }
  X
}

## --------------------------
## GA search on TCARD 
## --------------------------

#### my function ####
make_pool_sample <- function(p, k, n_pool=choose(p,k), unique = TRUE, max_tries = 20, enumerate_if_full = TRUE,
                             seed = NULL) {
  stopifnot(1 <= k, k <= p)
  stopifnot(n_pool >= 1)
  total <- choose(p, k)
  if (n_pool > total) stop("n_pool cannot exceed choose(p,k).")
  
  #if (!is.null(seed)) set.seed(seed)
  
  # If user asks for the full set, enumerate exactly (guaranteed, fast for small/moderate total)
  if (enumerate_if_full && n_pool == total) {
    combs <- combn(p, k)                 # k x total
    pool <- matrix(0L, ncol(combs), p)   # total x p
    for (j in 1:ncol(combs)) pool[j, combs[, j]] <- 1L
    return(pool)
  }
  
  with_seed(seed,{
    draw_rows <- function(n_draw) {
      pool <- matrix(0L, n_draw, p)
      for (i in 1:n_draw) {
        idx <- sample.int(p, k)
        pool[i, idx] <- 1L
      }
      pool
    }
    
    if (!unique) {
      return(draw_rows(n_pool))
    }
    
    # Row-wise unique using a stable key (paste of row entries)
    keys_seen <- character(0)
    pool_out <- matrix(0L, 0, p)
    
    tries <- 0
    while (nrow(pool_out) < n_pool && tries < max_tries) {
      need <- n_pool - nrow(pool_out)
      batch <- draw_rows(max(need, ceiling(1.5 * need)))
      
      # create row keys, remove duplicates within batch and against previous
      keys <- apply(batch, 1, paste0, collapse = "")
      keep <- !(keys %in% keys_seen)
      batch2 <- batch[keep, , drop = FALSE]
      keys2 <- keys[keep]
      
      if (nrow(batch2) > 0) {
        pool_out <- rbind(pool_out, batch2)
        keys_seen <- c(keys_seen, keys2)
        # also remove duplicates that slipped in (rare) by unique keys
        dedup <- !duplicated(keys_seen)
        keys_seen <- keys_seen[dedup]
        pool_out <- pool_out[dedup, , drop = FALSE]
      }
      
      tries <- tries + 1
    }
    
    if (nrow(pool_out) < n_pool) {
      warning(sprintf("Could not reach requested n_pool=%d unique rows after %d tries; returning %d.",
                      n_pool, max_tries, nrow(pool_out)))
    }
    
    pool_out[seq_len(min(n_pool, nrow(pool_out))), , drop = FALSE]
  })
}

# Example:
# pool <- make_pool_sample(p=40, k=8, n_pool=5000, unique=TRUE)
# dim(pool)
# range(rowSums(pool))  # should be exactly k

GA_COA_col <- function(n, p, m = 10, N = 20, pmut = 1/(p-1), replace = TRUE,
                       initial_design, OC = "distham_maxpro_mix", 
                       sparsek, maxtime = 5, w1=1, w2=1) {
  
  # Convert time limit to seconds
  maxtime <- maxtime * 60  
  timeALL <- NULL  # Track computation time per iteration
  
  C <- 1  # Generation Counter
  #N <- 10
  #m <- 2*n
  n_COA <- nrow(initial_design)  # Total available rows in initial design
  
  # Step 2: Initialize Population (Each design selects n rows & permutes columns)
  X <- array(0, dim = c(n, p, m))
  row_indices <- matrix(0, nrow = n, ncol = m)  # Store selected row indices
  
  for (i in 1:m) {
    row_indices[, i] <- sample(1:n_COA, n, replace = replace)  # Select rows
    X[,,i] <- initial_design[row_indices[, i], ]
  }
  
  # Step 3: Compute Initial Fitness Scores
  result <- rep(0, m)
  for (i in 1:m) {
    result[i] <- criteria_fc(X[,,i], OC, sparsek, w1=w1, w2=w2)
  }
  
  #progressbar <- utils::txtProgressBar(min = 0, max = N, style = 3)
  
  # Main Evolutionary Process
  while (C <= N) {
    
    time0 <- Sys.time()
    
    # Step 4: Select Survivors (Top Half of Population)
    temp <- cbind(result, 1:m)
    temp <- temp[order(temp[,1]),]  # Sort by fitness (lower is better)
    SI <- temp[1:(m/2), 2]  # Survivors' Indices
    
    Xnew <- array(0, dim = c(n, p, m/2))
    row_indices_new <- matrix(0, nrow = n, ncol = m/2)
    
    for (i in 1:(m/2)) {
      Xnew[,,i] <- X[,,SI[i]]
      row_indices_new[, i] <- row_indices[, SI[i]]
    }
    
    # Step 5: Identify Best Survivor
    Xbest <- Xnew[,,1]
    row_best <- row_indices_new[,1]
    
    # Step 6-9: Generate New Population Using Crossover
    for (i in 2:(m/2)) {
      rrow <- sample(1:n, 1)  # Random row for crossover
      
      # Exchange Rows between Parents
      row_indices[,i] <- row_best
      row_indices[rrow,i] <- row_indices_new[rrow,i]
      
      # Apply new row selections
      X[,,i] <- Xbest
      X[rrow,,i] <- Xnew[rrow,,i]
    }
    
    X[,,1] <- Xbest  # Keep the best survivor
    
    for (i in 2:(m/2)) {
      rrow <- sample(1:n, 1)  # Random row for crossover
      
      # Exchange Rows between Parents
      row_indices[, (i + m/2)] <- row_indices_new[, i]
      row_indices[rrow, (i + m/2)] <- row_best[rrow]
      
      # Apply new row selections
      X[,,(i+(m/2))] <- Xnew[,,i]
      X[rrow,,(i+(m/2))] <- Xbest[rrow,]
    }
    
    X[,,(1 + m/2)] <- Xbest  # Keep the best survivor
    
    # Step 10-18: Apply Mutation
    for (i in 2:m) {      #step 14
      for (j in 1:n) {    #step 15
        
        z=stats::runif(1,0,1)             #step 16
        
        if (z<pmut){
          
          X[,,i]=exchange(X=X[,,i],j=j,type="row")   #step 17
          
        } #step 18: end if
        
      }   #step 19: end for
    }     #step 20: end for
    
    # Step 19-20: Recalculate Fitness Scores
    for (i in 1:m) {
      result[i] <- criteria_fc(X[,,i], OC, sparsek, w1=w1, w2=w2)
    }
    #print(paste0("result:",min(result)," index:",which.min(result)))
    
    time1 <- Sys.time()
    timediff <- as.numeric(difftime(time1, time0, units = "secs"))
    timeALL <- c(timeALL, timediff)
    
    # utils::setTxtProgressBar(progressbar, C)  # Update Progress Bar
    
    # Check Time Limit
    if(as.numeric(sum(timeALL)+timediff)<=maxtime){C=C+1}
    if(as.numeric(sum(timeALL)+timediff)>maxtime){C=N+1}
  }
  
  # Step 21: Return the Best Design
  temp <- cbind(result, 1:m)
  temp <- temp[order(temp[,1]),]
  best_idx <- temp[1,2]
  Xbest_arr <- X[,,best_idx, drop = FALSE]  # n x p x 1
  Xbest <- Xbest_arr[,,1]                  # n x p matrix
  row_best <- row_indices[, temp[1,2]]
  
  avgtime <- round(mean(timeALL), 2)
  iterations <- length(timeALL)
  
  # close(progressbar)
  # print(paste0("Average CPU time per iteration: ", avgtime, " seconds"))
  # print(paste0("Total iterations completed: ", iterations))
  # print(paste0("Selected Rows: ", paste(row_best, collapse = ", ")))
  attr(Xbest, "avgtime_sec") <- as.numeric(avgtime)
  attr(Xbest, "iterations")  <- as.integer(iterations)
  attr(Xbest, "best_score")  <- as.numeric(temp[1,1])
  
  print(sum(Xbest))
  return(Xbest)
}


exchange=function(X,j,type="col"){
  
  if(type=="col"){
    #Exchange two randomly selected elements within the column j of matrix X
    #return with a new X, which is the matrix after exchange.
    
    location=sample(1:nrow(X),2)    #randomly select two rows
    
    e1=X[location[1],j]             #record the 1st element
    e2=X[location[2],j]             #record the 2nd element
    
    X[location[1],j]=e2
    X[location[2],j]=e1
  }
  
  if(type=="row"){
    #Exchange two randomly selected elements within the row j of matrix X
    #return with a new X, which is the matrix after exchange.
    
    location=sample(1:ncol(X),2)    #randomly select two cols
    
    e1=X[j,location[1]]             #record the 1st element
    e2=X[j,location[2]]             #record the 2nd element
    
    X[j,location[1]]=e2
    X[j,location[2]]=e1
  }
  
  X
}

GA_COA_col_new <- function(n, p, m = 10, N = 20, pmut = 1/(p-1), replace = TRUE,
                           initial_design, OC = "distham_maxpro_mix", 
                           sparsek, maxtime = 5, w1=1, w2=1,eps = 1e-8, gamma = 0,
                           # speed/quality knobs
                           elite_frac = 0.10,
                           imm_frac   = 0.05,
                           polish_frac = 0.10,   # only polish top ~10% children
                           polish_M = 10L,
                           polish_S = 15L,
                           tsize = 3L,
                           greedy_seed = NULL) {
  
  # Convert time limit to seconds
  maxtime <- maxtime * 60  
  t_start <- Sys.time()
  
  k <- sparsek
  if (is.null(k) || length(k) != 1) stop("sparsek (k) must be a single integer.")
  if (!is.matrix(initial_design)) stop("initial_design must be a matrix.")
  if (ncol(initial_design) != p) stop("initial_design must have p columns.")
  if (any(rowSums(initial_design) != k)) stop("Each row of initial_design must have row sum exactly k.")
  
  n_pool <- nrow(initial_design)
  if (m < 4) stop("m must be >= 4.")
  if (m %% 2 != 0) m <- m + 1  # keep even for convenience
  pmut <- max(0, min(1, pmut))
  
  
  # -----------------------------
  # helpers
  # -----------------------------
  time_exceeded <- function() {
    as.numeric(difftime(Sys.time(), t_start, units = "secs")) >= maxtime
  }
  
  # Directed swap to reduce replication imbalance (M-stage forcing)
  # Finds a,b with max/min replication, then finds a row having (a=1,b=0) and swaps them.
  directed_balance_swap <- function(D, r, sign_w1 = 1) {
    # if (sign_w1 >= 0) {
    #   a <- which.max(r); b <- which.min(r)   # balance
    # } else {
    #   a <- which.min(r); b <- which.max(r)   # anti-balance
    # }
    # if (r[a] <= r[b] + 1 && sign_w1 >= 0) return(list(D=D,r=r,changed=FALSE))
    # if (r[b] <= r[a] + 1 && sign_w1 < 0)  return(list(D=D,r=r,changed=FALSE))
    
    a <- which.max(r) 
    b <- which.min(r) 
    if (r[a] <= r[b] + 1) return(list(D = D, r = r, changed = FALSE))
    
    idx <- which(D[, a] == 1 & D[, b] == 0)
    if (length(idx) == 0) return(list(D=D,r=r,changed=FALSE))
    
    s <- idx[sample.int(length(idx), 1)]
    D[s, a] <- 0; D[s, b] <- 1
    r[a] <- r[a] - 1; r[b] <- r[b] + 1
    list(D=D,r=r,changed=TRUE)
  }
  
  # Rectangle swap within same replication class (S-stage move, preserves r)
  # Pick i,j with r_i==r_j and try to find rows (1,0) and (0,1)
  rectangle_swap <- function(D, r) {
    # choose a replication class with at least 2 columns
    # (we do this cheaply by sampling)
    tries <- 20
    for (tt in seq_len(tries)) {
      i <- sample.int(p, 1)
      same <- which(r == r[i])
      if (length(same) < 2) next
      j <- same[sample.int(length(same), 1)]
      if (j == i) next
      
      s_idx <- which(D[, i] == 1 & D[, j] == 0)
      t_idx <- which(D[, i] == 0 & D[, j] == 1)
      if (length(s_idx) == 0 || length(t_idx) == 0) next
      
      s <- s_idx[sample.int(length(s_idx), 1)]
      t <- t_idx[sample.int(length(t_idx), 1)]
      
      # perform rectangle swap:
      # row s: (1,0)->(0,1); row t: (0,1)->(1,0)
      D[s, i] <- 0; D[s, j] <- 1
      D[t, i] <- 1; D[t, j] <- 0
      return(list(D = D, changed = TRUE))
    }
    list(D = D, changed = FALSE)
  }
  
  # Random row mutation: swap two columns in a row (keeps row sum k)
  random_row_swap_mut <- function(D) {
    rr <- sample.int(n, 1)
    cc <- sample.int(p, 2)
    tmp <- D[rr, cc[1]]
    D[rr, cc[1]] <- D[rr, cc[2]]
    D[rr, cc[2]] <- tmp
    D
  }
  
  # Random row replacement from pool (diversity), preserves row sum k
  random_row_replace_from_pool <- function(D) {
    rr <- sample.int(n, 1)
    D[rr, ] <- initial_design[sample.int(n_pool, 1), ]
    D
  }
  
  # Memetic improvement: limited steps; accept only improving moves (greedy)
  local_improve <- function(D, max_steps_M = 50, max_steps_S = 80, w1, w2) {
    if (time_exceeded()) return(D)
    f0 <- criteria_fc(D, OC, k,w1=w1,w2=w2)
    rl <- compute_r_lambda(D)
    r <- rl$r
    sign_w1 <- ifelse(w1 >= 0, 1, -1)
    
    # Phase M: replication balancing via directed swaps
    steps <- 0
    while (steps < max_steps_M && !time_exceeded()) {
      out <- directed_balance_swap(D, r, sign_w1)
      if (!out$changed) break
      D_try <- out$D
      f_try <- criteria_fc(D_try, OC, k,w1=w1,w2=w2)
      if (f_try <= f0) {
        D <- D_try
        f0 <- f_try
        r <- out$r
      } else {
        # reject; undo by breaking (you can also continue)
        break
      }
      steps <- steps + 1
    }
    
    # Phase S: rectangle swaps (preserve r), smooth concurrence structure
    steps <- 0
    while (steps < max_steps_S && !time_exceeded()) {
      outS <- rectangle_swap(D, r)
      if (!outS$changed) break
      D_try <- outS$D
      f_try <- criteria_fc(D_try, OC, k,w1=w1,w2=w2)
      if (f_try <= f0) {
        D <- D_try
        f0 <- f_try
        # r unchanged by rectangle swap
      }
      steps <- steps + 1
    }
    
    D
  }
  
  # Tournament selection (minimization)
  tournament_pick <- function(scores, tsize = 3) {
    cand <- sample.int(length(scores), tsize, replace = TRUE)
    cand[which.min(scores[cand])]
  }
  
  # Uniform row-wise crossover: each row from parent1 or parent2
  crossover_uniform_rows <- function(P1, P2) {
    mask <- stats::runif(n) < 0.5
    child <- P1
    if (any(!mask)) child[!mask, ] <- P2[!mask, ]
    child
  }
  
  # ---------- VERY CHEAP polish: only a few steps, score not every step ----------
  # We only call score_design a few times here.
  local_polish <- function(D, maxM = 10L, maxS = 15L, w1, w2) {
    if (time_exceeded()) return(D)
    
    f_best <- criteria_fc(D, OC, k, w1=w1,w2=w2)
    rl <- compute_r_lambda(D)
    r <- rl$r
    D_old <- D
    r_old <- r
    sign_w1 <- ifelse(w1 >= 0, 1, -1)
    
    # M-stage: do several swaps first, then evaluate once
    changed_any <- FALSE
    for (tt in seq_len(maxM)) {
      out <- directed_balance_swap(D, r, sign_w1)
      if (!out$changed) break
      D <- out$D; r <- out$r
      changed_any <- TRUE
    }
    if (changed_any) {
      f_new <- criteria_fc(D, OC, k, w1=w1,w2=w2)
      if (f_new > f_best) {
        # revert if worse (no need to be fancy)
        D <- D_old
        r <- r_old
        return(D) # keep; in practice you could store old D, but speed-first
      } else {
        f_best <- f_new
        D_old <- D
        r_old <- r
      }
    }
    
    # S-stage: do a few rectangle swaps, but evaluate sparsely
    for (tt in seq_len(maxS)) {
      outS <- rectangle_swap(D, r)
      if (!outS$changed) break
      D_try <- outS$D
      f_try <- criteria_fc(D_try, OC, k, w1=w1,w2=w2)
      if (f_try <= f_best) {
        D <- D_try
        f_best <- f_try
      }
    }
    D
  }
  
  # Step 2: Initialize Population (Each design selects n rows & permutes columns)
  X <- array(0L, dim = c(n, p, m))
  start_idx <- 1
  
  # Inject Greedy Seed if provided
  if (!is.null(greedy_seed)) {
    if (is.matrix(greedy_seed) && nrow(greedy_seed) == n && ncol(greedy_seed) == p) {
      X[, , 1] <- greedy_seed
      start_idx <- 2
      # print("Greedy seed injected.")
    } else {
      warning("greedy_seed dimension mismatch. Ignoring.")
    }
  }
  
  for (i in start_idx:m) {
    rows <- sample.int(n_pool, n, replace = replace)
    X[, , i] <- initial_design[rows, , drop = FALSE]
    # small randomization at init: a few row swaps
    ns <- max(1, floor(0.05 * n))
    for (tt in seq_len(ns)) X[, , i] <- random_row_swap_mut(X[, , i])
  }
  
  scores <- numeric(m)
  for (i in seq_len(m)) scores[i] <- criteria_fc(X[, , i], OC, k, w1=w1,w2=w2)
  
  # keep timing stats similar to your original
  timeALL <- numeric(0)
  C <- 1L
  
  E <- max(2L, floor(elite_frac * m))
  n_imm   <- max(1L, floor(imm_frac * m))
  polish_L <- max(1L, floor(polish_frac * m))
  
  #progressbar <- utils::txtProgressBar(min = 0, max = N, style = 3)
  while (C <= N && !time_exceeded()) {
    t0 <- Sys.time()
    
    # rank population
    ord <- order(scores)  # ascending
    X <- X[, , ord, drop = FALSE]
    scores <- scores[ord]
    
    # elitism: keep top E
    E <- max(2, floor(0.1 * m))
    X_next <- array(0L, dim = c(n, p, m))
    scores_next <- rep(Inf, m)
    X_next[, , 1:E] <- X[, , 1:E, drop = FALSE]
    scores_next[1:E] <- scores[1:E]
    
    # inject a few random immigrants for diversity
    #n_imm <- max(1, floor(0.05 * m))
    imm_idx <- (m - n_imm + 1):m
    for (ii in imm_idx) {
      rows <- sample.int(n_pool, n, replace = replace)
      X_next[, , ii] <- initial_design[rows, , drop = FALSE]
      # quick local improve on immigrants helps
      #X_next[, , ii] <- local_improve(X_next[, , ii], max_steps_M = 20, max_steps_S = 30)
      scores_next[ii] <- criteria_fc(X_next[, , ii], OC, k, w1=w1,w2=w2)
      if (time_exceeded()) break
    }
    
    # fill the rest by breeding
    fill_idx <- setdiff(seq_len(m), c(seq_len(E), imm_idx))
    children <- vector("list", length(fill_idx))
    child_scores <- rep(Inf, length(fill_idx))
    
    kk_max <- 0L
    for (kk in seq_along(fill_idx)) {
      if (time_exceeded()) break
      
      p1 <- tournament_pick(scores, tsize = tsize)
      p2 <- tournament_pick(scores, tsize = tsize)
      while (p2 == p1) p2 <- tournament_pick(scores, tsize = tsize)
      
      #child <- crossover_uniform_rows(X[, , p1], X[, , p2])
      P1 <- X[, , p1, drop = FALSE][, , 1]
      P2 <- X[, , p2, drop = FALSE][, , 1]
      child <- crossover_uniform_rows(P1, P2)
      
      # mutation (light)
      if (stats::runif(1) < 0.25) {
        rl <- compute_r_lambda(child)
        out <- directed_balance_swap(child, rl$r)
        if (out$changed) child <- out$D
      }
      if (stats::runif(1) < pmut) child <- random_row_swap_mut(child)
      if (stats::runif(1) < 0.10) child <- random_row_replace_from_pool(child)
      
      children[[kk]] <- child
      child_scores[kk] <- criteria_fc(child, OC, k, w1=w1,w2=w2)
      kk_max <- kk
    }
    
    # polish only top few children
    if (!time_exceeded() && length(children) > 0) {
      ordc <- order(child_scores)
      top <- ordc[seq_len(min(polish_L, length(ordc)))]
      for (idx in top) {
        if (time_exceeded()) break
        Dp <- local_polish(children[[idx]], maxM = polish_M, maxS = polish_S, w1=w1,w2=w2)
        fp <- criteria_fc(Dp, OC, k, w1=w1,w2=w2)
        if (fp <= child_scores[idx]) {
          children[[idx]] <- Dp
          child_scores[idx] <- fp
        }
      }
    }
    
    for (kk in seq_len(kk_max)) {
      pos <- fill_idx[kk]
      child <- children[[kk]]
      
      if (is.null(child)) stop(sprintf("child is NULL at kk=%d pos=%d", kk, pos))
      if (!is.matrix(child)) stop(sprintf("child not matrix: class=%s kk=%d pos=%d", class(child)[1], kk, pos))
      if (nrow(child) != n || ncol(child) != p) {
        stop(sprintf("child dim mismatch: got %dx%d expected %dx%d (kk=%d pos=%d)",
                     nrow(child), ncol(child), n, p, kk, pos))
      }
      
      X_next[, , pos] <- child
      scores_next[pos] <- child_scores[kk]
    }
    
    if (kk_max < length(fill_idx)) {
      for (kk in (kk_max+1):length(fill_idx)) {
        pos <- fill_idx[kk]
        rows <- sample.int(n_pool, n, replace = replace)
        Dfill <- initial_design[rows, , drop = FALSE]
        X_next[, , pos] <- Dfill
        scores_next[pos] <- criteria_fc(Dfill, OC, k, w1=w1, w2=w2)
      }
    }
    
    # update population
    X <- X_next
    scores <- scores_next
    
    t1 <- Sys.time()
    timeALL <- c(timeALL, as.numeric(difftime(t1, t0, units = "secs")))
    C <- C + 1L
    # Progress Bar Update
    #utils::setTxtProgressBar(progressbar, C)
  }
  # Main Evolutionary Process
  
  # Step 21: Return the Best Design
  ord <- order(scores)
  best_idx <- ord[1]
  Xbest <- X[, , best_idx, drop = FALSE][, , 1]
  
  attr(Xbest, "avgtime_sec") <- as.numeric(round(mean(timeALL), 2))
  attr(Xbest, "totaltime_sec") <- as.numeric(round(sum(timeALL), 2))
  attr(Xbest, "iterations")  <- as.integer(length(timeALL))
  attr(Xbest, "best_score")  <- as.numeric(min(scores))
  
  print(sum(Xbest))
  return(Xbest)
}


get_ga_cost <- function(X) {
  a1 <- attr(X, "avgtime_sec")
  a2 <- attr(X, "totaltime_sec")
  a3 <- attr(X, "iterations")
  a4 <- attr(X, "best_score")
  c(
    ga_avgtime_sec = if (is.null(a1)) NA_real_ else as.numeric(a1),
    ga_totaltime_sec = if (is.null(a1)) NA_real_ else as.numeric(a2),
    ga_iters       = if (is.null(a2)) NA_real_ else as.numeric(a3),
    ga_best_score  = if (is.null(a3)) NA_real_ else as.numeric(a4)
  )
}


optimize_GA <- function(n, p, k,
                        initial_design,
                        n_pool = min(choose(p,k),50*n),
                        pool_unique = TRUE,
                        OC = c("phi","phiold","D","A","E","Essq","phip","maximin","minimax","avgdist","V1","V2"),
                        m = 20, N = 50, pmut = NULL,
                        replace = TRUE,
                        maxtime_min = 5,
                        w1 = 1, w2 = 1,
                        eps = 1e-8,
                        gamma = 0,
                        alpha_greedy = 1.0,
                        use_normalized = TRUE) {
  
  OC <- match.arg(OC)
  
  # defaults
  if (is.null(pmut)) pmut <- 1 / max(1, p - 1)
  pmut <- max(0, min(1, pmut))
  
  if (is.null(initial_design)) {
    initial_design <- make_pool_sample(p, k, n_pool = n_pool, unique = pool_unique)
  }
  
  # --- sanity checks ---
  stopifnot(is.matrix(initial_design))
  if (ncol(initial_design) != p) stop("initial_design must have exactly p columns.")
  if (any(!initial_design %in% c(0, 1))) stop("initial_design must be binary (0/1).")
  rs <- rowSums(initial_design)
  if (!all(rs == k)) stop("Each row of initial_design must have row sum exactly k (the cardinality constraint).")
  
  #assign("criteria_fc", criteria_fc, envir = .GlobalEnv)
  #on.exit(rm("criteria_fc", envir = .GlobalEnv), add = TRUE)
  
  greedy_sol <- gen_greedy_rep_pair(n = n, p = p, k = k, alpha = alpha_greedy)
  
  Xbest <- GA_COA_col_new(
    n = n,
    p = p,                 # <-- yes: GA's "k" is actually number of columns
    m = m,
    N = N,
    pmut = pmut,
    replace = replace,
    initial_design = initial_design,
    OC = OC,
    sparsek = k,           # <-- real row-sum constraint
    maxtime = maxtime_min,
    greedy_seed = greedy_sol,
    w1=w1,
    w2=w2,
    eps = eps,
    gamma = gamma
  )
  
  
  # Xbest <- GA_COA_col(
  #   n = n,
  #   p = p,                 # <-- yes: GA's "k" is actually number of columns
  #   m = m,
  #   N = N,
  #   pmut = pmut,
  #   replace = replace,
  #   initial_design = initial_design,
  #   OC = OC,
  #   sparsek = k,           # <-- real row-sum constraint
  #   maxtime = maxtime_min,
  #   w1=w1,
  #   w2=w2
  # )
  
  
  if (is.null(Xbest)) stop("GA_COA_col returned NULL unexpectedly.")
  if (!is.matrix(Xbest)) Xbest <- as.matrix(Xbest)
  if (any(dim(Xbest) != c(n, p))) stop("GA_COA_col returned an object with wrong dimensions.")
  
  return(Xbest)
}

## --------------------------
## Coordinate exchange
## --------------------------

apply_row_swap_update <- function(X, r, Lambda, t, i1, i0) {
  stopifnot(X[t, i1] == 1L, X[t, i0] == 0L)
  
  ones_excl <- which(X[t, ] == 1L)
  ones_excl <- ones_excl[ones_excl != i1]
  
  if (length(ones_excl) > 0) {
    # remove i1 with others
    Lambda[i1, ones_excl] <- Lambda[i1, ones_excl] - 1L
    Lambda[ones_excl, i1] <- Lambda[ones_excl, i1] - 1L
    # add i0 with others
    Lambda[i0, ones_excl] <- Lambda[i0, ones_excl] + 1L
    Lambda[ones_excl, i0] <- Lambda[ones_excl, i0] + 1L
  }
  
  r[i1] <- r[i1] - 1
  r[i0] <- r[i0] + 1
  
  X[t, i1] <- 0L
  X[t, i0] <- 1L
  invisible(NULL)
}

# ---------- helpers: compute B1/B2 once ----------
compute_B1_B2 <- function(r, Lambda, n, p, k) {
  rbar <- n * k / p
  lam_bar <- n * k * (k - 1) / (p * (p - 1))
  L <- Lambda
  diag(L) <- 0
  upper <- L[upper.tri(L)]
  B1 <- sum((r - rbar)^2)
  B2 <- sum((upper - lam_bar)^2)
  list(B1 = B1, B2 = B2, rbar = rbar, lam_bar = lam_bar)
}

make_state_env <- function(X, n, p, k) {
  rl <- compute_r_lambda(X)
  bb <- compute_B1_B2(rl$r, rl$Lambda, n, p, k)
  e <- new.env(parent = emptyenv())
  e$X <- X
  e$r <- rl$r
  e$Lambda <- rl$Lambda
  e$B1 <- bb$B1
  e$B2 <- bb$B2
  e$rbar <- bb$rbar
  e$lam_bar <- bb$lam_bar
  e
}

swap_update_env_inplace <- function(env, t, i1, i0) {
  X <- env$X
  stopifnot(X[t, i1] == 1L, X[t, i0] == 0L)
  
  ones_excl <- which(X[t, ] == 1L)
  ones_excl <- ones_excl[ones_excl != i1]
  
  if (length(ones_excl) > 0) {
    env$Lambda[i1, ones_excl] <- env$Lambda[i1, ones_excl] - 1L
    env$Lambda[ones_excl, i1] <- env$Lambda[ones_excl, i1] - 1L
    
    env$Lambda[i0, ones_excl] <- env$Lambda[i0, ones_excl] + 1L
    env$Lambda[ones_excl, i0] <- env$Lambda[ones_excl, i0] + 1L
  }
  
  env$r[i1] <- env$r[i1] - 1L
  env$r[i0] <- env$r[i0] + 1L
  
  env$X[t, i1] <- 0L
  env$X[t, i0] <- 1L
  invisible(NULL)
}

# ---------- delta for B1 under swap (i1:1->0, i0:0->1) ----------
delta_B1_swap <- function(r, i1, i0, rbar) {
  u <- r[i1] - rbar
  v <- r[i0] - rbar
  # (u-1)^2 - u^2 + (v+1)^2 - v^2
  2 * (v - u) + 2
}

# ---------- delta for B2 under swap: only pairs with ones_excl are affected ----------
delta_B2_swap <- function(Lambda, ones_excl, i1, i0, lam_bar) {
  if (length(ones_excl) == 0) return(0)
  
  L1 <- Lambda[i1, ones_excl]  # will decrease by 1
  L0 <- Lambda[i0, ones_excl]  # will increase by 1
  
  # (x-1-c)^2 - (x-c)^2 = -2(x-c)+1
  d1 <- (-2 * (L1 - lam_bar) + 1)
  
  # (x+1-c)^2 - (x-c)^2 =  2(x-c)+1
  d0 <- ( 2 * (L0 - lam_bar) + 1)
  
  sum(d1) + sum(d0)
}

# ---------- delta for phi = w1*B1 + w2*B2 ----------
delta_phi_swap <- function(r, Lambda, ones_excl, i1, i0, rbar, lam_bar, w1, w2) {
  dB1 <- delta_B1_swap(r, i1, i0, rbar)
  dB2 <- delta_B2_swap(Lambda, ones_excl, i1, i0, lam_bar)
  list(dphi = w1 * dB1 + w2 * dB2, dB1 = dB1, dB2 = dB2)
}


coordinate_exchange_OC <- function(n, p, k, OC,
                             X0 = NULL,
                             w1 = 1, w2 = 1, eps = 1e-8,
                             rho = 0.10,    
                             init = c("rep_pair", "random"),
                             alpha = 1.0,
                             max_pass = 30,
                             max_eval_per_row = NULL,
                             improve_tol = 1e-12,
                             seed = NULL,
                             verbose = FALSE) {
  
  #if (!is.null(seed)) set.seed(seed)
  init <- match.arg(init)
  
  # ---- initialize X
  if (!is.null(X0)) {
    X <- X0
    stopifnot(nrow(X) == n, ncol(X) == p)
    stopifnot(all(rowSums(X) == k))
    storage.mode(X) <- "integer"
  } else if (init == "rep_pair") {
    X <- gen_greedy_rep_pair(n, p, k, alpha = alpha)
  } else {
    X <- matrix(0L, n, p)
    for (t in 1:n) X[t, sample.int(p, k)] <- 1L
  }
  
  env <- make_state_env(X, n, p, k)
  
  # ---- initialize r, Lambda
  # rl <- compute_r_lambda(X)
  # r <- rl$r
  # Lambda <- rl$Lambda
  
  # ---- objective wrapper: smaller is better
  #      IMPORTANT: use YOUR criteria_from_rLambda (which calls your obj_* functions)
  obj_val_expensive <- function() {
    #if (OC == "Essq") return(obj_Essq(X))
    # phi uses default rho inside obj_phi via criteria_from_rLambda; keep consistent with your current pipeline.
    criteria_from_rLambda(env$r, env$Lambda, env$X, OC, n, p, k, w1 = w1, w2 = w2, eps = eps)
  }
  
  is_fast_phi <- OC %in% c("phi", "phiold")  # adjust names as you use
  if (is_fast_phi) {
    best_obj <- w1 * env$B1 + w2 * env$B2
  } else {
    best_obj <- obj_val_expensive()
  }
  if (verbose) cat("Init obj =", best_obj, "\n")
  
  t0 <- proc.time()
  passes <- 0L
  accepted_swaps <- 0L
  
  best_obj <- obj_val_expensive()
  if (verbose) cat("Init obj =", best_obj, "\n")
  
  for (pass in 1:max_pass) {
    passes <- passes + 1L
    improved_pass <- FALSE
    
    # 通常 coordinate exchange 用固定顺序扫行；这里也可打乱
    for (t in 1:n) {
      Xrow <- env$X[t, ]
      ones <- which(Xrow == 1L)
      zeros <- which(Xrow == 0L)
      if (length(ones) != k || length(zeros) != (p - k)) next
      
      # 构造候选 swap 对
      # 全枚举：k*(p-k)
      # 若 max_eval_per_row 给了，就随机抽样那么多对（用于 D/A/E/Essq 这种很贵的目标）
      if (is.null(max_eval_per_row)) {
        # 生成所有组合索引
        cand_i1 <- rep(ones, each = length(zeros))
        cand_i0 <- rep(zeros, times = length(ones))
        idx <- seq_along(cand_i1)
      } else {
        M <- max_eval_per_row
        # 随机采样 M 个 (i1,i0) 对
        cand_i1 <- ones[sample.int(length(ones), M, replace = TRUE)]
        cand_i0 <- zeros[sample.int(length(zeros), M, replace = TRUE)]
        idx <- seq_len(M)
      }
      
      # 在这一行里找 best-improvement
      best_row_obj <- best_obj
      best_pair <- NULL
      best_delta <- NULL  # for fast phi: store dB1/dB2
      
      if (is_fast_phi) {
      for (u in idx) {
        i1 <- cand_i1[u]; i0 <- cand_i0[u]
        
        ones_excl <- ones[ones != i1]   # length k-1
        
        d <- delta_phi_swap(env$r, env$Lambda, ones_excl, i1, i0,
                            rbar = env$rbar, lam_bar = env$lam_bar, w1 = w1, w2 = w2)
        new_obj <- best_obj + d$dphi
        
        if (new_obj < best_row_obj - improve_tol) {
          best_row_obj <- new_obj
          best_pair <- c(i1 = i1, i0 = i0)
          best_delta <- d
        }
    
      }
      
      # 如果这一行确实有改进，执行最优 swap
        if (!is.null(best_pair)) {
          # apply swap once
          swap_update_env_inplace(env, t, best_pair["i1"], best_pair["i0"])
          # update B1/B2 in env by stored deltas
          env$B1 <- env$B1 + best_delta$dB1
          env$B2 <- env$B2 + best_delta$dB2
          
          best_obj <- best_row_obj
          improved_pass <- TRUE
          accepted_swaps <- accepted_swaps + 1L
          
          if (verbose) cat(sprintf("pass %d row %d improved -> %.6g\n", pass, t, best_obj))
        }
      } else {
        # ---- EXPENSIVE PATH: swap + compute + undo
        for (u in idx) {
          i1 <- cand_i1[u]; i0 <- cand_i0[u]
          
          swap_update_env_inplace(env, t, i1, i0)
          new_obj <- obj_val_expensive()
          swap_update_env_inplace(env, t, i0, i1)  # undo
          
          if (new_obj < best_row_obj - improve_tol) {
            best_row_obj <- new_obj
            best_pair <- c(i1 = i1, i0 = i0)
          }
        }
        
        if (!is.null(best_pair)) {
          swap_update_env_inplace(env, t, best_pair["i1"], best_pair["i0"])
          # Note: for expensive path we do not maintain B1/B2; not needed
          best_obj <- best_row_obj
          improved_pass <- TRUE
          accepted_swaps <- accepted_swaps + 1L
          
          if (verbose) cat(sprintf("pass %d row %d improved -> %.6g\n", pass, t, best_obj))
        }
      }
    }
    
    if (!improved_pass) break
  }
  
  time_sec <- as.numeric((proc.time() - t0)[["elapsed"]])
  
  list(X = env$X, r = env$r, Lambda = env$Lambda, obj = best_obj,
       time_sec = time_sec,
       passes = passes,
       accepted_swaps = accepted_swaps)
}


multi_start_coordinate_exchange_OC <- function(n, p, k, OC,
                                               nstart = 30,
                                               w1 = 1, w2 = 1, eps = 1e-8,
                                               init = c("rep_pair", "random"),
                                               alpha = 1.0,
                                               max_pass = 20,
                                               max_eval_per_row = NULL,
                                               improve_tol = 1e-12,
                                               seed0 = 1,
                                               verbose_every = 10) {
  init <- match.arg(init)
  
  best <- NULL
  best_obj <- Inf
  
  timeALL <- numeric(nstart)
  passesALL <- integer(nstart)
  acceptedALL <- integer(nstart)
  objALL <- numeric(nstart)
  
  for (s in 1:nstart) {
    if (!is.null(seed0)) {
      res <- with_seed(seed0 + s, { coordinate_exchange_OC(n, p, k, OC,
                                      X0 = NULL,
                                      w1 = w1, w2 = w2, eps = eps,
                                      init = init, alpha = alpha,
                                      max_pass = max_pass,
                                      max_eval_per_row = max_eval_per_row,
                                      improve_tol = improve_tol,
                                      seed = NULL,
                                      verbose = FALSE)
      })
    }
    
    timeALL[s] <- res$time_sec
    passesALL[s] <- res$passes
    acceptedALL[s] <- res$accepted_swaps
    objALL[s] <- res$obj
    
    if (is.finite(res$obj) && res$obj < best_obj) {
      best_obj <- res$obj
      best_res <- res
    }
    if (s %% verbose_every == 0) {
      cat(sprintf("[%s] start %d/%d, best obj = %.6g\n", OC, s, nstart, best_obj))
    }
  }
  
  Xbest <- best_res$X
  
  # ——按你 GA 的输出方式写 attr——
  attr(Xbest, "avgtime_sec") <- as.numeric(round(mean(timeALL), 2))
  attr(Xbest, "totaltime_sec") <- as.numeric(round(sum(timeALL), 2))
  attr(Xbest, "iterations") <- as.integer(length(timeALL))
  attr(Xbest, "best_score") <- best_obj
  
  print(sum(Xbest))
  return(Xbest)
}


## --------------------------
## Data generation + inference metrics
## --------------------------


center_scale_equalL2 <- function(X) {
  X <- as.matrix(X)
  Xc <- scale(X, center = TRUE, scale = FALSE)
  cn <- sqrt(colSums(Xc^2))
  cn[cn == 0] <- 1
  Xcs <- sweep(Xc, 2, cn, "/")
  list(Xcs = Xcs, col_norm = cn, col_center = attr(Xc, "scaled:center"))
}

bic_from_rss <- function(rss, n, df) {
  rss <- max(rss, 1e-12)
  n * log(rss / n) + df * log(n)
}

format_D <- function(D) gsub("\\.", "p", format(D, trim = TRUE, scientific = FALSE))

f1_from_sets <- function(hat, tru) {
  hat <- unique(hat)
  tru <- unique(tru)
  tp <- length(intersect(hat, tru))
  fp <- length(setdiff(hat, tru))
  fn <- length(setdiff(tru, hat))
  prec <- if (length(hat) == 0) 1 else tp / (tp + fp)
  rec  <- if (length(tru) == 0) 1 else tp / (tp + fn)
  f1   <- if ((prec + rec) == 0) 0 else 2 * prec * rec / (prec + rec)
  c(Prec = prec, Rec = rec, F1 = f1, TP = tp, FP = fp, FN = fn, size = length(hat))
}

## ============================================================
##  1) Plan: random subspace-only main-effect truth per replication
## ============================================================

make_subspace_plan_rep <- function(n, p, k, B,
                                   q_levels = c(3, 4, 5),
                                   D_levels = c(1, 2),
                                   sigma = 1,
                                   mu = 0,
                                   nfolds = 5,
                                   seed = 1,
                                   beta_scale = c("D", "D_over_2"),
                                   int_ratio = NULL,   # deprecated, kept only for backward compatibility
                                   t_fixed = NULL) {   # deprecated, kept only for backward compatibility
  set.seed(seed)

  beta_scale <- match.arg(beta_scale)

  q_levels <- sort(unique(as.integer(q_levels)))
  q_levels <- q_levels[q_levels >= 1 & q_levels <= p]
  if (length(q_levels) == 0) stop("No valid q_levels after enforcing 1<=q<=p.")

  scen <- list()

  for (q in q_levels) {
    scen[[as.character(q)]] <- list()

    for (D in D_levels) {
      scen_qD <- vector("list", B)

      for (b in seq_len(B)) {
        # choose subspace J, and set active mains S = J
        J <- sort(sample.int(p, q, replace = FALSE))
        S <- J

        beta <- rep(0, p)

        # In 0/1 coding, using beta_j = D makes the mean shift from 0 to 1 equal to D
        beta_val <- if (beta_scale == "D") D else D / 2
        beta[S] <- beta_val

        # baseline at X=0 equals mu
        beta0 <- mu

        scen_qD[[b]] <- list(
          q = q,
          D = D,
          J = J,
          S = S,
          beta0 = beta0,
          beta = beta,
          eps = rnorm(n, 0, sigma),
          foldid = sample(rep(1:nfolds, length.out = n))
        )
      }

      scen[[as.character(q)]][[as.character(D)]] <- scen_qD
    }
  }

  list(
    n = n, p = p, k = k, B = B,
    sigma = sigma, mu = mu, nfolds = nfolds,
    q_levels = q_levels, D_levels = D_levels,
    beta_scale = beta_scale,
    scen = scen
  )
}

## ============================================================
##  2) Fit: single-stage main-effect lasso + OLS refit + BIC
## ============================================================

fit_one_y_main_lasso_cv_refit_bic <- function(Xraw, Xcs, y,
                                              S_true,
                                              sigma = 1,
                                              nfolds = 5,
                                              foldid,
                                              thresh = sigma / 6,
                                              known_positive = TRUE,
                                              nlambda = 80,
                                              lambda_log_span = 8,
                                              cv_filter = TRUE,
                                              mse_mode = c("both", "mu", "pred"),
                                              mu_vec = NULL) {
  mse_mode <- match.arg(mse_mode)

  n <- nrow(Xraw)
  p <- ncol(Xraw)
  yc <- y - mean(y)

  make_na_metrics <- function() {
    out <- c(
      Prec_main = NA, Rec_main = NA, F1_main = NA, size_main = NA
    )
    if (mse_mode %in% c("mu", "both")) out <- c(out, MSE_mu = NA)
    if (mse_mode %in% c("pred", "both")) out <- c(out, MSE_pred = NA)
    out
  }

  # guard against zero-variance columns in the standardized matrix
  v <- apply(Xcs, 2, var)
  keep <- which(!is.na(v) & v > 1e-12)

  if (length(keep) == 0) return(make_na_metrics())

  Xcs_sub <- Xcs[, keep, drop = FALSE]

  lam_max <- max(abs(crossprod(Xcs_sub, yc))) / n
  if (!is.finite(lam_max) || lam_max <= 1e-12) {
    best_S <- integer(0)
    best_b0 <- mean(y)
    best_beta <- rep(0, p)
  } else {
    lambda_seq <- exp(seq(log(lam_max), log(lam_max) - lambda_log_span, length.out = nlambda))

    cv1 <- tryCatch({
      cv.glmnet(
        Xcs_sub, yc,
        family = "gaussian",
        alpha = 1,
        intercept = FALSE,
        standardize = FALSE,
        lambda = lambda_seq,
        nfolds = nfolds,
        foldid = foldid
      )
    }, error = function(e) NULL)

    if (is.null(cv1)) {
      best_S <- integer(0)
      best_b0 <- mean(y)
      best_beta <- rep(0, p)
    } else {
      fit1 <- cv1$glmnet.fit
      coef1 <- as.matrix(coef(fit1))[-1, , drop = FALSE]  # length(keep) x nlambda

      cand1 <- seq_along(lambda_seq)
      if (cv_filter) {
        cand1 <- which(lambda_seq <= cv1$lambda.1se & lambda_seq >= cv1$lambda.min)
        if (length(cand1) == 0) cand1 <- seq_along(lambda_seq)
      }

      best_bic <- Inf
      best_S <- integer(0)
      best_b0 <- mean(y)
      best_beta <- rep(0, p)

      for (j in cand1) {
        bhat_sub <- coef1[, j]

        # threshold + optional positivity
        bhat_sub[abs(bhat_sub) < thresh] <- 0
        if (known_positive) bhat_sub[bhat_sub < 0] <- 0

        S1 <- keep[which(bhat_sub != 0)]

        # OLS refit for BIC
        if (length(S1) == 0) {
          b0_hat <- mean(y)
          rss <- sum((y - b0_hat)^2)
          df <- 1
          beta_hat <- rep(0, p)
        } else {
          # keep df < n for stable refit
          if (length(S1) >= n) S1 <- S1[seq_len(n - 1)]
          Z <- cbind(1, Xraw[, S1, drop = FALSE])
          lmfit <- lm.fit(Z, y)
          b <- lmfit$coefficients
          b0_hat <- b[1]
          beta_hat <- rep(0, p)
          beta_hat[S1] <- b[-1]
          rss <- sum(lmfit$residuals^2)
          df <- lmfit$rank
        }

        bic <- bic_from_rss(rss, n, df)
        if (bic < best_bic) {
          best_bic <- bic
          best_S <- S1
          best_b0 <- b0_hat
          best_beta <- beta_hat
        }
      }
    }
  }

  ## ---- metrics: main-effect F1 + MSE ----
  met_main <- f1_from_sets(best_S, S_true)

  out <- c(
    Prec_main = unname(met_main["Prec"]),
    Rec_main  = unname(met_main["Rec"]),
    F1_main   = unname(met_main["F1"]),
    size_main = unname(met_main["size"])
  )

  if (!is.null(mu_vec) && mse_mode %in% c("mu", "both", "pred")) {
    mu_hat <- rep(best_b0, n)
    if (length(best_S) > 0) {
      mu_hat <- mu_hat + as.numeric(Xraw[, best_S, drop = FALSE] %*% best_beta[best_S])
    }

    if (mse_mode %in% c("mu", "both")) {
      out <- c(out, MSE_mu = mean((mu_hat - mu_vec)^2))
    }
    if (mse_mode %in% c("pred", "both")) {
      y_new <- mu_vec + rnorm(n, 0, sigma)
      out <- c(out, MSE_pred = mean((y_new - mu_hat)^2))
    }
  }

  out
}

## ============================================================
##  3) Evaluate: run all scenarios in plan, return wide summary
## ============================================================

evaluate_subspace_selection_from_plan_wide <- function(X, plan,
                                                       known_positive = TRUE,
                                                       nlambda = 80,
                                                       lambda_log_span = 8,
                                                       cv_filter = TRUE,
                                                       mse_mode = c("both", "mu", "pred")) {
  mse_mode <- match.arg(mse_mode)

  X <- as.matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  stopifnot(n == plan$n, p == plan$p)

  ux <- sort(unique(as.vector(X)))
  if (!all(ux %in% c(0, 1))) stop("This main-effect-only version expects X coded as 0/1.")

  Xcs <- center_scale_equalL2(X)$Xcs
  out <- list()

  for (q in plan$q_levels) {
    for (D in plan$D_levels) {

      scen_list <- plan$scen[[as.character(q)]][[as.character(D)]]
      met_mat <- NULL

      for (b in seq_len(plan$B)) {
        scen <- scen_list[[b]]

        S_true <- scen$S

        # truth model: main effects only, in 0/1 coding
        mu_vec <- as.numeric(scen$beta0 + X %*% scen$beta)
        y <- mu_vec + scen$eps

        met <- fit_one_y_main_lasso_cv_refit_bic(
          Xraw = X,
          Xcs = Xcs,
          y = y,
          S_true = S_true,
          sigma = plan$sigma,
          nfolds = plan$nfolds,
          foldid = scen$foldid,
          thresh = plan$sigma / 8,
          known_positive = known_positive,
          nlambda = nlambda,
          lambda_log_span = lambda_log_span,
          cv_filter = cv_filter,
          mse_mode = mse_mode,
          mu_vec = mu_vec
        )

        if (is.null(met_mat)) {
          met_mat <- matrix(NA_real_, nrow = length(met), ncol = plan$B)
          rownames(met_mat) <- names(met)
        }
        met_mat[, b] <- met
      }

      suf <- paste0("_q", q, "_D", format_D(D))
      for (nm in rownames(met_mat)) {
        v <- met_mat[nm, ]
        v <- v[is.finite(v)]
        if (length(v) == 0) next

        m <- mean(v)
        s <- stats::sd(v)
        q0 <- as.numeric(stats::quantile(v, probs = 0.1, na.rm = TRUE, type = 7))
        snr <- m / max(s, 1e-12)

        out[[paste0(nm, "_mean", suf)]] <- m
        out[[paste0(nm, "_sd",   suf)]] <- s
        out[[paste0(nm, "_q",    gsub("\\.", "p", as.character(0.1)), suf)]] <- q0
        out[[paste0(nm, "_SNR",  suf)]] <- snr
      }
    }
  }

  if (length(out) == 0) {
    warning("No scenarios were evaluated; returning empty data.frame(). Check plan structure.")
    return(data.frame())
  }

  as.data.frame(out, check.names = FALSE)
}

## Robustness: drop a fraction of rows and recompute matrix stats
drop_rows <- function(X, frac = 0.1) {
  n <- nrow(X)
  keep <- sample.int(n, size = floor((1 - frac) * n))
  X[keep, , drop = FALSE]
}

## --------------------------
## One-run evaluation of a design X
## --------------------------
evaluate_design <- function(X, k,
                            w1 = 1, w2 = 1,
                            eps = 1e-8,
                            OC_set = c("phi","phiold","D","A","E","Essq","phip","maximin","minimax","avgdist","V1","V2"),
                            sigma = 1.0,
                            eta = 0.2,
                            drop_frac = 0.1) {
  n <- nrow(X); p <- ncol(X)
  #if (is.null(beta_true)) beta_true <- gen_beta_sparse(p)$beta
  
  tmp <- compute_r_lambda(X)
  r <- tmp$r; Lambda <- tmp$Lambda
  C <- compute_C_from_rLambda(r, Lambda, n)
  st <- matrix_stats(C)
  
  rbar <- n * k / p
  lam_bar <- lambda_bar(n, p, k)
  # design intrinsic
  L <- Lambda; diag(L) <- 0
  upper <- L[upper.tri(L)]
  metrics <- list(
    rep_imbalance = sum((r - rbar)^2),
    conc_disp = sum((upper - lam_bar)^2),
    trC = st$trC,
    trC2 = st$trC2,
    lam_min = st$lam_min,
    cond = st$cond,
    B1B2_stats(X, k),
    GWLP_stats_fast(X)
  )
  
  # ---- NEW: unified intrinsic criteria values (same design, all criteria) ----
  crit_vals <- setNames(
    lapply(OC_set, function(OC) {
      criteria_from_rLambda(r, Lambda, X, OC, n, p, k, w1 = w1, w2 = w2, eps = eps)
    }),
    paste0("obj_", OC_set)
  )
  metrics <- c(metrics, crit_vals)
  
  ## extra: projection stability + robustness profiles (strong unified)
    stab <- evaluate_stability_block(
      X,
      proj_q_vec = c(3,4,5),
      proj_n_draw = 200,
      drop_row_frac_vec = c(0.10),
      drop_col_frac_vec = c(0.10),
      robust_R = 50,
      eps = 1e-8,
      tol = NULL,
      seed = 2026 + as.integer(sum(X))  # 或者直接 NULL
    )
    metrics <- c(metrics, as.list(stab))
    
  unlist(metrics)
}


## --------------------------
## Tune w1 based on screening
## --------------------------
extract_screening_score <- function(scr_1row, plan,
                                    metric = "F1_main",
                                    stat = "SNR",
                                    agg = c("mean","min","median"),
                                    q_prob = 0.10) {
  agg <- match.arg(agg)
  qtag <- paste0("q", gsub("\\.", "p", as.character(q_prob)))  # "q0p1"
  
  cols <- character(0)
  for (q in plan$q_levels) {
    for (D in plan$D_levels) {
      suf <- paste0("_q", q, "_D", format_D(D))
      col <- if (stat == "q10") paste0(metric, "_", qtag, suf) else paste0(metric, "_", stat, suf)
      cols <- c(cols, col)
    }
  }
  cols <- cols[cols %in% names(scr_1row)]
  if (length(cols) == 0) return(NA_real_)
  
  v <- as.numeric(scr_1row[1, cols, drop = TRUE])
  v <- v[is.finite(v)]
  if (length(v) == 0) return(NA_real_)
  
  if (agg == "mean")   return(mean(v))
  if (agg == "min")    return(min(v))
  if (agg == "median") return(stats::median(v))
  NA_real_
}

# ---- tune w1：返回 best_w1 + best_X + best_scr + 全部记录 ----
tune_w1_for_phi_by_q <- function(n, p, k,
                                 screen_plan,
                                 ce_ctrl,
                                 w2_fixed = 1,
                                 w1_grid = 10^seq(-3, 2, by = 0.5),
                                 metric = "F1_main",
                                 stat = "SNR",
                                 aggD = c("mean","min","median"),
                                 mse_mode = "both",
                                 seed_base = 1,
                                 standardize = c("zscore","minmax","none"),
                                 q_prob = 0.10,
                                 eps = 1e-12,
                                 verbose = TRUE) {
  
  aggD <- match.arg(aggD)
  standardize <- match.arg(standardize)
  
  q_levels <- screen_plan$q_levels
  D_levels <- screen_plan$D_levels
  
  # ---- helper: parse D tag used in column names ----
  format_D <- function(D) gsub("\\.", "p", format(D, trim=TRUE, scientific=FALSE))
  
  # ---- helper: extract raw score for ONE (q,D) from scr_1row ----
  # supports stat = "mean" / "SNR" / "q10"
  extract_score_qD <- function(scr_1row, q, D) {
    suf <- paste0("_q", q, "_D", format_D(D))
    qtag <- paste0("q", gsub("\\.", "p", as.character(q_prob)))  # e.g. q0p1
    
    if (stat == "mean") {
      col <- paste0(metric, "_mean", suf)
      return(if (col %in% names(scr_1row)) as.numeric(scr_1row[1, col]) else NA_real_)
    }
    
    if (stat == "q10") {
      col <- paste0(metric, "_", qtag, suf)   # e.g. F1_int_q0p1_q3_D1p5
      return(if (col %in% names(scr_1row)) as.numeric(scr_1row[1, col]) else NA_real_)
    }
    
    if (stat == "SNR") {
      col <- paste0(metric, "_SNR", suf)
      if (col %in% names(scr_1row)) return(as.numeric(scr_1row[1, col]))
      
      # fallback if SNR column not present: compute from mean/sd
      col_m <- paste0(metric, "_mean", suf)
      col_s <- paste0(metric, "_sd",   suf)
      if (col_m %in% names(scr_1row) && col_s %in% names(scr_1row)) {
        m <- as.numeric(scr_1row[1, col_m])
        s <- as.numeric(scr_1row[1, col_s])
        return(m / max(s, eps))
      }
      return(NA_real_)
    }
    
    stop("Unsupported stat: ", stat)
  }
  
  # ---- storage across w1 ----
  X_store  <- vector("list", length(w1_grid))
  scr_store <- vector("list", length(w1_grid))
  raw_rows <- list()
  
  for (i in seq_along(w1_grid)) {
    w1 <- w1_grid[i]
    seed_i <- seed_base + 10000L * i
    if (verbose) message(sprintf("[tune_w1_by_q] %d/%d  w1=%.4g", i, length(w1_grid), w1))
    
    X_try <- tryCatch({
      multi_start_coordinate_exchange_OC(
        n, p, k, OC = "phi",
        nstart = ce_ctrl$nstart,
        w1 = w1, w2 = w2_fixed,
        init = ce_ctrl$init, alpha = ce_ctrl$alpha,
        max_pass = ce_ctrl$max_pass,
        max_eval_per_row = ce_ctrl$max_eval_per_row,
        improve_tol = ce_ctrl$improve_tol,
        seed0 = seed_i
      )
    }, error = function(e) {
      if (verbose) message("  -> CE failed: ", e$message)
      return(NULL)
    })
    if (is.null(X_try)) next
    
    scr_try <- tryCatch({
      evaluate_subspace_selection_from_plan_wide(X_try, screen_plan, mse_mode = mse_mode)
    }, error = function(e) {
      if (verbose) message("  -> Eval failed: ", e$message)
      return(data.frame())
    })
    if (ncol(scr_try) == 0) next
    
    X_store[[i]] <- X_try
    scr_store[[i]] <- scr_try
    
    # collect raw scores for all (q,D)
    for (q in q_levels) {
      for (D in D_levels) {
        sc_raw <- extract_score_qD(scr_try, q, D)
        raw_rows[[length(raw_rows) + 1]] <- data.frame(
          w1_idx = i, w1 = w1, q = q, D = D, score_raw = sc_raw
        )
      }
    }
  }
  
  raw_df <- if (length(raw_rows) == 0) data.frame() else do.call(rbind, raw_rows)
  if (nrow(raw_df) == 0) {
    warning("No scores computed; returning empty results.")
    return(list(
      best_w1_by_q = setNames(rep(NA_real_, length(q_levels)), as.character(q_levels)),
      best_score_by_q = setNames(rep(NA_real_, length(q_levels)), as.character(q_levels)),
      best_X_by_q = setNames(vector("list", length(q_levels)), as.character(q_levels)),
      best_scr_by_q = setNames(vector("list", length(q_levels)), as.character(q_levels)),
      log_raw = raw_df,
      log_std = data.frame()
    ))
  }
  
  # ---- standardize across w1 within each (q,D) so each D is comparable ----
  raw_df <- raw_df[is.finite(raw_df$score_raw), , drop = FALSE]
  if (nrow(raw_df) == 0) stop("All score_raw are NA/Inf. Check metric/stat columns exist in scr_try.")
  
  raw_df$score_std <- NA_real_
  
  split_key <- paste(raw_df$q, raw_df$D, sep="|")
  for (key in unique(split_key)) {
    idx <- which(split_key == key)
    x <- raw_df$score_raw[idx]
    if (standardize == "none") {
      z <- x
    } else if (standardize == "zscore") {
      mu <- mean(x); sdv <- stats::sd(x)
      if (!is.finite(sdv) || sdv < eps) {
        z <- rep(0, length(x))  # no variation across w1 => contributes nothing
      } else {
        z <- (x - mu) / sdv
      }
    } else if (standardize == "minmax") {
      mn <- min(x); mx <- max(x)
      if (!is.finite(mx - mn) || (mx - mn) < eps) {
        z <- rep(0, length(x))
      } else {
        z <- (x - mn) / (mx - mn)
      }
    }
    raw_df$score_std[idx] <- z
  }
  
  # ---- aggregate standardized score over D for each (q,w1) ----
  agg_fun <- switch(aggD,
                    mean = base::mean,
                    min = base::min,
                    median = stats::median)
  
  agg_df <- aggregate(score_std ~ q + w1_idx + w1, data = raw_df, FUN = function(v) agg_fun(v, na.rm = TRUE))
  
  # ---- pick best w1 per q ----
  best_w1 <- setNames(rep(NA_real_, length(q_levels)), as.character(q_levels))
  best_score <- setNames(rep(-Inf, length(q_levels)), as.character(q_levels))
  best_X <- setNames(vector("list", length(q_levels)), as.character(q_levels))
  best_scr <- setNames(vector("list", length(q_levels)), as.character(q_levels))
  
  for (q in q_levels) {
    sub <- agg_df[agg_df$q == q & is.finite(agg_df$score_std), , drop = FALSE]
    if (nrow(sub) == 0) next
    j <- which.max(sub$score_std)
    w1_idx_star <- sub$w1_idx[j]
    best_w1[as.character(q)] <- sub$w1[j]
    best_score[as.character(q)] <- sub$score_std[j]
    best_X[[as.character(q)]] <- X_store[[w1_idx_star]]
    best_scr[[as.character(q)]] <- scr_store[[w1_idx_star]]
  }
  
  list(
    best_w1_by_q = best_w1,
    best_score_by_q = best_score,     # 这是“标准化后再聚合”的 score
    best_X_by_q = best_X,
    best_scr_by_q = best_scr,
    log_raw = raw_df,                 # 每个 (w1,q,D) 的原始分数 + 标准化分数
    log_std = agg_df                  # 每个 (w1,q) 聚合后的标准化分数（用于画 w1 曲线）
  )
}
## --------------------------
## Run simulation for one scenario (n,p,k)
## --------------------------
run_scenario_new <- function(n, p, k,
                            M = 30, #M replication
                            B = 200, #B monte carlo
                            s_main = k,
                            n_int = choose(k,2),
                            main_scale = 1.0,
                            int_scale  = 1.0,
                            weight = list(w1 = 50, w2 = 1),
                            ga_ctrl = list(m = 20, N = 50, pmut = NULL, maxtime_min = 3, replace = TRUE,
                                           n_pool = NULL, pool_unique = TRUE),
                            ce_ctrl = list(
                              nstart = 1,
                              init = "rep_pair",     # 建议跟你公平：用同样的 greedy 初始化更稳
                              alpha = 1.0,
                              max_pass = 20,
                              max_eval_per_row = NULL, # phi/psi/phiold: NULL 全枚举; D/A/E/Essq 建议给一个数
                              max_eval_map = NULL,
                              improve_tol = 1e-8,
                              seed0 = 777
                            ),
                            seed = 1) {
  set.seed(seed)
  out <- list()
  scn_id <- paste0("n", n, "_p", p, "_k", k)
  
  if (is.null(ga_ctrl$n_pool)) ga_ctrl$n_pool <- min(choose(p,k),50*n)
  if (is.null(ga_ctrl$replace)) ga_ctrl$replace <- TRUE
  if (is.null(ga_ctrl$pool_unique)) ga_ctrl$pool_unique <- TRUE
  if (is.null(ga_ctrl$pmut)) ga_ctrl$pmut <- NULL
  
  if (is.null(ce_ctrl$nstart)) ce_ctrl$nstart <- 20
  if (is.null(ce_ctrl$init)) ce_ctrl$init <- "rep_pair"
  if (is.null(ce_ctrl$alpha)) ce_ctrl$alpha <- 1.0
  if (is.null(ce_ctrl$max_pass)) ce_ctrl$max_pass <- 20
  if (is.null(ce_ctrl$max_eval_per_row)) ce_ctrl$max_eval_per_row <- NULL
  if (is.null(ce_ctrl$improve_tol)) ce_ctrl$improve_tol <- 1e-12
  if (is.null(ce_ctrl$seed0)) ce_ctrl$seed0 <- 777
  if (is.null(ce_ctrl$max_eval_map)) {
    ce_ctrl$max_eval_map <- list(phi=100, phiold=100, phip=100, minimax=100, maximin=100, avgdist=100, V1=100, V2=100, D=100, A=100, E=100, Essq=100)
  }
  
  # build ONE shared pool per scenario (fair + faster)
  pool <- make_pool_sample(p, k, n_pool = ga_ctrl$n_pool, unique = ga_ctrl$pool_unique)
  
  progressbar <- utils::txtProgressBar(min = 0, max = M, style = 3)
  
  for (rep_id in 1:M) {
    
    q_levels <- c(2,3,4,5)
    D_levels <- c(0.5, 1, 1.5, 2, 2.5, 3)
    
    screen_plan <- make_subspace_plan_rep(
      n = n, p = p, k = k, B = B,
      q_levels = q_levels,
      D_levels = D_levels,
      int_ratio = 0.5,      # interaction effect size relative to main effect
      t_fixed = 3,
      sigma = 1, mu = 0,
      nfolds = 5,
      seed = 990000 + seed + rep_id
    )
    
    #1) Random
    Xr <- gen_random_tcard(n, p, k)
    scr_r <- evaluate_subspace_selection_from_plan_wide(Xr, screen_plan, mse_mode="both")
    print(sum(Xr))
    out[[length(out)+1]] <- c(scn = scn_id, method = "random", rep = rep_id,
                              evaluate_design(Xr, k,
                                              w1 = weight$w1, w2 = weight$w2),
                              unlist(scr_r),
                              get_ga_cost(Xr))
    
    # 2) Greedy rep
    Xg <- gen_greedy_rep(n, p, k)
    print(sum(Xg))
    scr_g <- evaluate_subspace_selection_from_plan_wide(Xg, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn = scn_id, method = "greedy_rep", rep = rep_id,
                              evaluate_design(Xg, k,
                                              w1 = weight$w1, w2 = weight$w2),
                              unlist(scr_g),
                              get_ga_cost(Xg))
    
    # 3) Greedy rep + pair
    Xgp <- gen_greedy_rep_pair(n, p, k, alpha = 1.0)
    print(sum(Xgp))
    scr_gp <- evaluate_subspace_selection_from_plan_wide(Xgp, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn = scn_id, method = "greedy_rep_pair", rep = rep_id,
                              evaluate_design(Xgp, k,
                                              w1 = weight$w1, w2 = weight$w2),
                              unlist(scr_gp),
                              get_ga_cost(Xgp))
    
    # phi
    w1_grid <- 10^seq(-3, 2, by = 0.2)  # 你可以改密一点/粗一点
    
    tune_res <- tune_w1_for_phi_by_q(
          n=n, p=p, k=k,
          screen_plan = screen_plan,
          ce_ctrl = ce_ctrl,
          w2_fixed = 1,
          w1_grid = w1_grid,
          metric = "F1_main",
          stat = "mean",
          aggD = "mean",   # <- 你说的：aggregate on D
          mse_mode = "both",
          standardize = "zscore",
          seed_base = ce_ctrl$seed0 + 100000 + seed + rep_id,
          verbose = FALSE
        )
        
        # ---- 逐个 q 输出一行（每个 q 一个 tuned w1 + 一个 design） ----
        for (q in screen_plan$q_levels) {
          qk <- as.character(q)
          w1_star <- tune_res$best_w1_by_q[qk]
          Xce_phi <- tune_res$best_X_by_q[[qk]]
          scr_phi <- tune_res$best_scr_by_q[[qk]]
          sc_star <- tune_res$best_score_by_q[qk]
          print(qk)
          print(w1_star)
          print(sum(Xce_phi))
          out[[length(out)+1]] <- c(
            scn = scn_id,
            method = paste0("CE_phi_tuned_q", q),
            rep = rep_id,
            evaluate_design(Xce_phi, k, w1 = w1_star, w2 = 1),
            unlist(scr_phi),
            get_ga_cost(Xce_phi),
            w1_tuned = w1_star,
            score_tuned = sc_star
          )
        }
    #
    # 4.1) CE optimize maxmin
    Xce_maximin <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="maximin",
      nstart=ce_ctrl$nstart, w1=weight$w1, w2=weight$w2,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=ce_ctrl$max_pass,
      max_eval_per_row=ce_ctrl$max_eval_per_row,
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 300000 + seed + rep_id
    )
    print(sum(Xce_maximin))
    scr_maximin <- evaluate_subspace_selection_from_plan_wide(Xce_maximin, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_maximin", rep=rep_id,
                              evaluate_design(Xce_maximin, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_maximin),
                              get_ga_cost(Xce_maximin))
    # 5) CE optimize minimax
    Xce_minimax <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="minimax",
      nstart=ce_ctrl$nstart, w1=weight$w1, w2=weight$w2,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=ce_ctrl$max_pass,
      max_eval_per_row=ce_ctrl$max_eval_per_row,
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 300000 + seed + rep_id
    )
    print(sum(Xce_minimax))
    scr_minimax <- evaluate_subspace_selection_from_plan_wide(Xce_minimax, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_minimax", rep=rep_id,
                              evaluate_design(Xce_minimax, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_minimax),
                              get_ga_cost(Xce_minimax))
    
    # 5) CE optimize phip
    Xce_phip <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="phip",
      nstart=ce_ctrl$nstart, w1=weight$w1, w2=weight$w2,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=ce_ctrl$max_pass,
      max_eval_per_row=ce_ctrl$max_eval_per_row,
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 300000 + seed + rep_id
    )
    print(sum(Xce_phip))
    scr_phip <- evaluate_subspace_selection_from_plan_wide(Xce_phip, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_phip", rep=rep_id,
                              evaluate_design(Xce_phip, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_phip),
                              get_ga_cost(Xce_phip))

    # 5) CE optimize V1
    Xce_V1 <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="V1",
      nstart=ce_ctrl$nstart, w1=weight$w1, w2=weight$w2,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=ce_ctrl$max_pass,
      max_eval_per_row=ce_ctrl$max_eval_per_row,
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 300000 + seed + rep_id
    )
    print(sum(Xce_V1))
    scr_V1 <- evaluate_subspace_selection_from_plan_wide(Xce_V1, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_V1", rep=rep_id,
                              evaluate_design(Xce_V1, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_V1),
                              get_ga_cost(Xce_V1))
    # 5) CE optimize V2
    Xce_V2 <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="V2",
      nstart=ce_ctrl$nstart, w1=weight$w1, w2=weight$w2,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=ce_ctrl$max_pass,
      max_eval_per_row=ce_ctrl$max_eval_per_row,
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 300000 + seed + rep_id
    )
    print(sum(Xce_V2))
    scr_V2 <- evaluate_subspace_selection_from_plan_wide(Xce_V2, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_V2", rep=rep_id,
                              evaluate_design(Xce_V2, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_V2),
                              get_ga_cost(Xce_V2))
    
    Xce_Essq <- multi_start_coordinate_exchange_OC(
      n,p,k, OC="Essq",
      nstart=ce_ctrl$nstart,
      init=ce_ctrl$init, alpha=ce_ctrl$alpha,
      max_pass=min(ce_ctrl$max_pass, 10),
      max_eval_per_row=ce_ctrl$max_eval_map[["Essq"]],
      improve_tol=ce_ctrl$improve_tol,
      seed0=ce_ctrl$seed0 + 700000 + seed + rep_id
    )
    print(sum(Xce_Essq))
    scr_Essq <- evaluate_subspace_selection_from_plan_wide(Xce_Essq, screen_plan, mse_mode="both")
    out[[length(out)+1]] <- c(scn=scn_id, method="CE_Essq", rep=rep_id,
                              evaluate_design(Xce_Essq, k,
                                              w1=weight$w1, w2=weight$w2),
                              unlist(scr_Essq),
                              get_ga_cost(Xce_Essq))
    
    utils::setTxtProgressBar(progressbar, rep_id)
  }
  
  df <- do.call(rbind, out)
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  num_cols <- setdiff(names(df), c("scn", "method"))
  df[num_cols] <- lapply(df[num_cols], as.numeric)
  df
}


## --------------------------
## Example usage
## --------------------------


# library(future.apply)
# library(tidyr)
# library(dplyr)
# library(ggplot2)
# library(patchwork)
# 
# ## Choose backend:
# ## - multisession: cross-platform (Windows/macOS/Linux)
# ## - multicore: faster on Linux/macOS, not on Windows
# plan(multicore, workers = max(1, parallel::detectCores() - 1))
# 
# ## Make sure output dir exists
# dir.create("result", showWarnings = FALSE, recursive = TRUE)
# 
# 
# make_npk_grid <- function(p_set = c(20, 40, 60, 80, 100),
#                           n_mult = c(1.5, 3),
#                           k_rule = function(p) c(round(0.1*p), round(0.25*p), p/2 - 1)) {
#   grid <- do.call(rbind, lapply(p_set, function(p) {
#     stopifnot(p %% 2 == 0)  # ensure p/2 integer
#     ks <- unique(as.integer(pmax(1, k_rule(p))))
#     ks <- ks[ks <= (p/2 - 1)]
#     ns <- unique(as.integer(round(n_mult * p)))
#     expand.grid(n = ns, p = p, k = ks, stringsAsFactors = FALSE)
#   }))
#   grid[order(grid$p, grid$n, grid$k), ]
# }
# 
# grid_npk <- make_npk_grid()
# 
# ## Add w1 choices per (n,p,k)
# grid <- grid_npk |>
#   tidyr::expand_grid(w1_type = c("one", "theory")) |>
#   mutate(
#     w1 = ifelse(w1_type == "one",
#                 1,
#                 (p - 4*k + 3) / (2*(p - 1)))
#   ) |>
#   mutate(job_id = row_number())
# 
# grid
# 
# 
# plot_group <- function(df, metrics, title, ncol = 5) {
#   metrics <- intersect(metrics, names(df))
#   if (!length(metrics)) return(ggplot() + theme_void() + labs(title = title))
#   
#   df_long <- df |>
#     select(method, rep, all_of(metrics)) |>
#     pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
#     filter(!is.na(value)) |>
#     mutate(metric = factor(metric, levels = metrics))
#   
#   ggplot(df_long, aes(method, value)) +
#     geom_boxplot(outlier.shape = NA) +
#     geom_jitter(width = 0.15, alpha = 0.35) +
#     facet_wrap(~metric, scales = "free_y", ncol = ncol) +
#     theme_bw() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#     labs(title = title, x = NULL, y = NULL)
# }
# 
# 
# run_one <- function(n, p, k, w1, w1_type, job_id,
#                     seed = 321,
#                     prefix = "greedyGA_fastgreedy") {
#   
#   ## Run your scenario
#   df <- run_scenari_new(
#     n = n, p = p, k = k,
#     M = 30, B = 50,
#     s_main = k, n_int = choose(k, 2),
#     weight = list(w1 = w1, w2 = 1),
#     ga_ctrl = list(m = 20, N = 40, maxtime_min = 2),
#     ce_ctrl = list(
#       nstart = 1,
#       init = "rep_pair",
#       alpha = 1.0,
#       max_pass = 20,
#       max_eval_per_row = NULL,
#       max_eval_map = NULL,
#       improve_tol = 1e-6,
#       seed0 = 777
#     ),
#     seed = seed + job_id  # make runs distinct but reproducible
#   )
#   
#   ## Filenames
#   tag <- paste0(prefix,
#                 "_n", n, "p", p, "k", k,
#                 "_w1type_", w1_type,
#                 "_w1_", signif(w1, 6),
#                 "_job", job_id)
#   
#   rds_file <- file.path("result", paste0(tag, ".rds"))
#   pdf_file <- file.path("result", paste0(tag, ".pdf"))
#   
#   saveRDS(df, rds_file)
#   
#   ## Metric groups (your original)
#   metrics_mse <- c("mse_beta_main","mse_pred_main","mse_beta_int","mse_pred_int")
#   # metrics_mseint <- c("mseint_beta_main_fit","mseint_pred_main_fit",
#   #                     "mseint_beta_mainint_fit_main","mseint_beta_mainint_fit_int",
#   #                     "mseint_pred_mainint_fit")
#   metrics_scr <- c("TPR","FDR","F1","exact","size")
#   metrics_obj <- c("obj_A","obj_D","obj_E","obj_phi","obj_phiold","obj_maxmin","obj_Essq")
#   metrics_design_core <- c("rep_imbalance","conc_disp","trC2","lam_min","cond","B1","B2")
#   
#   metrics_proj   <- grep("^proj_", names(df), value = TRUE)
#   metrics_robust <- grep("^drop(Row|Col)", names(df), value = TRUE)
#   metrics_cost   <- grep("^ga_", names(df), value = TRUE)
#   metrics_design <- intersect(metrics_design_core, names(df))
#   
#   ## Plots
#   p_design <- plot_group(df, metrics_design, "Design criteria", ncol = 4)
#   p_obj    <- plot_group(df, metrics_obj,    "Search criteria", ncol = 4)
#   p_proj   <- plot_group(df, metrics_proj,   "Projection stability", ncol = 5)
#   p_rob    <- plot_group(df, metrics_robust, "Dropout / robustness", ncol = 4)
#   p_cost   <- plot_group(df, metrics_cost,   "Computation cost", ncol = 4)
#   p_mse    <- plot_group(df, metrics_mse,    "Main model (MSE)", ncol = 4)
#   #p_mseint <- plot_group(df, metrics_mseint, "Interaction model (MSE)", ncol = 5)
#   p_scr    <- plot_group(df, metrics_scr,    "Screening", ncol = 4)
#   
#   ## PDF output
#   cairo_pdf(pdf_file, width = 14, height = 8)
#   print(p_design); print(p_obj); print(p_proj); print(p_rob)
#   print(p_cost);   print(p_mse); print(p_mseint); print(p_scr)
#   dev.off()
#   
#   ## Return a small record
#   data.frame(job_id = job_id, n = n, p = p, k = k,
#              w1_type = w1_type, w1 = w1,
#              rds = rds_file, pdf = pdf_file,
#              stringsAsFactors = FALSE)
# }
# 
# 
# res_list <- future_lapply(
#   X = seq_len(nrow(grid)),
#   FUN = function(i) {
#     run_one(n = grid$n[i], p = grid$p[i], k = grid$k[i],
#             w1 = grid$w1[i], w1_type = grid$w1_type[i],
#             job_id = grid$job_id[i],
#             seed = 321)
#   },
#   future.seed = TRUE
# )
# 
# res <- bind_rows(res_list)
# saveRDS(res, file.path("result", "job_index.rds"))
# res


# ## (A) Weight tuning for one scenario
# # # Tune w1 (GA-based)
# n = 80
# p = 60
# #k = 4

# for(k in c(19,9)){

#   for(w1 in c(1, (p-4*k+3)/(2*(p-1)))) {

#     df <- run_scenari_new(
#       n = n, p = p, k = k,
#       M = 20, B = 50,
#       s_main = k, n_int = choose(k,2),
#       weight = list(w1 = w1, w2 = 1), #as.numeric(tune$chosen$w1)
#       ga_ctrl = list(m = 20, N = 40, maxtime_min = 2),
#       ce_ctrl = list(
#         nstart = 1,
#         init = "rep_pair",     # 建议跟你公平：用同样的 greedy 初始化更稳
#         alpha = 1.0,
#         max_pass = 20,
#         max_eval_per_row = NULL, # phi/psi/phiold: NULL 全枚举; D/A/E/Essq 建议给一个数
#         max_eval_map = NULL,
#         improve_tol = 1e-6,
#         seed0 = 777),
#       seed = 321
#     )
#     saveRDS(df, file = paste0("result/CE_modelfree_n",n,"p",p,"k",k,"_w1_",w1,".rds"))

#     library(tidyr)
#     library(dplyr)
#     library(ggplot2)
#     library(patchwork)

#     # 你原来的三组（继续用）
#     metrics_mse <- c("mse_beta_main","mse_pred_main","mse_beta_int","mse_pred_int")
#     #metrics_mseint <- c("mseint_beta_main_fit","mseint_pred_main_fit","mseint_beta_mainint_fit_main","mseint_beta_mainint_fit_int","mseint_pred_mainint_fit")
#     metrics_scr <- c("TPR","FDR","F1","exact","size")
#     metrics_obj <- c("obj_A","obj_D","obj_E","obj_phiold","obj_Essq","obj_maximin","obj_minimax","obj_phip","obj_V1","obj_V2")

#     # Design（你原来 + B1/B2 + 你已有的 cond）
#     metrics_design_core <- c("rep_imbalance","conc_disp","trC2","lam_min","cond",
#                              "B1","B2")

#     # Projection stability / Robustness / Cost（自动抓取）
#     metrics_proj   <- grep("^proj_",   names(df), value = TRUE)
#     metrics_robust <- grep("^drop(Row|Col)", names(df), value = TRUE)
#     metrics_cost   <- grep("^ga_",     names(df), value = TRUE)

#     # 设计指标最终集合（防止缺列）
#     metrics_design <- intersect(metrics_design_core, names(df))


#     plot_group <- function(df, metrics, title, ncol = 5) {
#       metrics <- intersect(metrics, names(df))
#       if (length(metrics) == 0) return(ggplot() + theme_void() + labs(title = title))

#       df_long <- df |>
#         select(method, rep, all_of(metrics)) |>
#         pivot_longer(cols = all_of(metrics), names_to = "metric", values_to = "value") |>
#         filter(!is.na(value)) |>
#         mutate(metric = factor(metric, levels = metrics))

#       ggplot(df_long, aes(x = method, y = value)) +
#         geom_boxplot(outlier.shape = NA) +
#         geom_jitter(width = 0.15, alpha = 0.35) +
#         facet_wrap(~ metric, scales = "free_y", ncol = ncol) +
#         theme_bw() +
#         theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#         labs(title = title, x = NULL, y = NULL)
#     }

#     p_design <- plot_group(df, metrics_design, "Design criteria", ncol = 4)
#     p_proj   <- plot_group(df, metrics_proj,   "Projection stability", ncol = 5)
#     p_rob    <- plot_group(df, metrics_robust, "Dropout / robustness", ncol = 4)
#     p_cost   <- plot_group(df, metrics_cost,   "Computation cost", ncol = 4)

#     p_mse    <- plot_group(df, metrics_mse,    "Main model (MSE)", ncol = 4)
#     #p_mseint <- plot_group(df, metrics_mseint,    "Interaction model (MSE)", ncol = 5)
#     p_scr    <- plot_group(df, metrics_scr,    "Screening", ncol = 4)
#     p_obj    <- plot_group(df, metrics_obj,    "Search criteria", ncol = 4)

#     cairo_pdf(paste0("result/CE_modelfree_n",n,"p",p,"k",k,"_w1_",w1,".pdf"), width = 14, height = 8)
#     print(p_design)
#     print(p_obj)
#     print(p_proj)
#     print(p_rob)
#     print(p_cost)
#     print(p_mse)
#     #print(p_mseint)
#     print(p_scr)
#     dev.off()


#   }
# }

