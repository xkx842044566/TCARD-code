## =============================================================================
##  06_screening.R -- downstream screening performance under a main-effects model
##
##  Used only by the weight-tuning experiment (paper Section 5.4.2). The main
##  comparison in Section 5.4.1 is purely structural and never calls this file.
##
##  Design of the experiment:
##
##    A screening PLAN is drawn once per replication and then applied unchanged
##    to every competing design. The plan fixes, for each setting (q, nu) and
##    each Monte Carlo draw b, the active subspace S, the coefficient vector,
##    the error vector, and the cross-validation fold assignment. Because the
##    errors and folds are shared, two designs are compared on the same noise
##    realisations: the contrast between them is attributable to the design and
##    not to Monte Carlo variation.
##
##    Truth model (paper Eq. 28), main effects only, 0/1 coding:
##        y_i = mu + sum_{j in S} nu x_ij + eps_i,   eps_i ~ N(0, sigma^2)
##    with |S| = q and S drawn uniformly. The active set is set equal to the
##    projection subspace, so the screening task is exactly recovery of a
##    q-dimensional active subspace.
##
##  Requires: glmnet.
## =============================================================================


## -----------------------------------------------------------------------------
## Small helpers
## -----------------------------------------------------------------------------

#' Center each column and rescale to unit L2 norm
#'
#' The lasso path is fitted on this version so that the penalty applies equally
#' to every factor. Zero-variance columns are left at norm 1 rather than
#' dividing by zero; they are dropped downstream.
center_scale_equalL2 <- function(X) {
  Xc <- scale(as.matrix(X), center = TRUE, scale = FALSE)
  cn <- sqrt(colSums(Xc^2))
  cn[cn == 0] <- 1
  list(Xcs = sweep(Xc, 2L, cn, "/"), col_norm = cn,
       col_center = attr(Xc, "scaled:center"))
}

#' Gaussian BIC from a residual sum of squares
bic_from_rss <- function(rss, n, df) {
  n * log(max(rss, 1e-12) / n) + df * log(n)
}

#' Precision, recall and F1 for a selected set against the truth
#'
#' An empty selection is given precision 1 by convention, so that F1 is driven
#' by recall rather than being undefined; an empty truth is given recall 1.
f1_from_sets <- function(hat, tru) {
  hat <- unique(hat); tru <- unique(tru)
  tp <- length(intersect(hat, tru))
  fp <- length(setdiff(hat, tru))
  fn <- length(setdiff(tru, hat))

  prec <- if (!length(hat)) 1 else tp / (tp + fp)
  rec  <- if (!length(tru)) 1 else tp / (tp + fn)
  f1   <- if ((prec + rec) == 0) 0 else 2 * prec * rec / (prec + rec)

  c(Prec = prec, Rec = rec, F1 = f1, size = length(hat))
}


## -----------------------------------------------------------------------------
## Screening plan
## -----------------------------------------------------------------------------

#' Draw the Monte Carlo screening plan for one replication
#'
#' @param n,p,k design dimensions the plan will be applied to.
#' @param B Monte Carlo draws per (q, nu) setting.
#' @param q_levels sizes of the active subspace.
#' @param signal_levels values of nu, the common active coefficient. Under 0/1
#'   coding nu is exactly the mean shift from inactive to active.
#' @param sigma error standard deviation; mu the intercept.
#' @param nfolds folds for the cross-validated lasso.
#' @param seed RNG seed for the whole plan.
#'
#' @return list with the settings and `scen[[q]][[nu]][[b]]` holding
#'   `S`, `beta0`, `beta`, `eps`, `foldid`.
make_screening_plan <- function(n, p, k, B = 50L,
                                q_levels = c(2, 3, 4, 5),
                                signal_levels = c(0.5, 1, 1.5, 2, 2.5, 3),
                                sigma = 1, mu = 0, nfolds = 5L, seed = 1L) {

  q_levels <- sort(unique(as.integer(q_levels)))
  q_levels <- q_levels[q_levels >= 1L & q_levels <= p]
  if (!length(q_levels)) stop("no valid q_levels for p = ", p, call. = FALSE)

  scen <- list()

  with_seed(seed, {
    for (q in q_levels) {
      scen[[as.character(q)]] <- list()
      for (nu in signal_levels) {
        draws <- vector("list", B)
        for (b in seq_len(B)) {
          S <- sort(sample.int(p, q, replace = FALSE))
          beta <- rep(0, p)
          beta[S] <- nu

          draws[[b]] <- list(
            q = q, signal = nu, S = S,
            beta0 = mu, beta = beta,
            eps = stats::rnorm(n, 0, sigma),
            foldid = sample(rep(seq_len(nfolds), length.out = n))
          )
        }
        scen[[as.character(q)]][[as.character(nu)]] <- draws
      }
    }
  })

  list(n = n, p = p, k = k, B = B,
       sigma = sigma, mu = mu, nfolds = nfolds,
       q_levels = q_levels, signal_levels = signal_levels,
       scen = scen)
}


## -----------------------------------------------------------------------------
## Single-stage screening pipeline
## -----------------------------------------------------------------------------

#' Lasso path, thresholding, OLS refit, BIC selection
#'
#' Stages, matching paper Section 5.3:
#'   1. lasso on the centered and equal-norm-scaled design, no intercept
#'      (the response is centered), over an explicit log-spaced lambda grid;
#'   2. restrict to the lambda range between `lambda.min` and `lambda.1se` from
#'      cross-validation, which trims the ends of the path where the model is
#'      either saturated or empty;
#'   3. at each retained lambda, zero out coefficients below `thresh`, and under
#'      `known_positive` also zero out negative ones, since all active effects
#'      are generated positive;
#'   4. refit by OLS on the surviving set and score by BIC;
#'   5. return the BIC-minimising model.
#'
#' The refit is what makes the reported coefficients unshrunk, so MSE_mu
#' measures recovery of the mean function rather than lasso bias.
#'
#' @param Xraw untransformed 0/1 design, used for the OLS refit.
#' @param Xcs centered and scaled design, used for the lasso path.
#' @param mu_vec true conditional mean; supplying it enables the MSE columns.
#' @return named numeric: Prec_main, Rec_main, F1_main, size_main, and
#'   MSE_mu / MSE_pred depending on `mse_mode`.
fit_lasso_bic_refit <- function(Xraw, Xcs, y, S_true,
                                sigma = 1, nfolds = 5L, foldid,
                                thresh = sigma / 8,
                                known_positive = TRUE,
                                nlambda = 80L, lambda_log_span = 8,
                                cv_filter = TRUE,
                                mse_mode = c("both", "mu", "pred"),
                                mu_vec = NULL) {

  mse_mode <- match.arg(mse_mode)
  n <- nrow(Xraw); p <- ncol(Xraw)
  yc <- y - mean(y)

  na_out <- function() {
    out <- c(Prec_main = NA_real_, Rec_main = NA_real_,
             F1_main = NA_real_, size_main = NA_real_)
    if (mse_mode %in% c("mu", "both"))   out <- c(out, MSE_mu = NA_real_)
    if (mse_mode %in% c("pred", "both")) out <- c(out, MSE_pred = NA_real_)
    out
  }

  ## Constant columns carry no information and break the standardised path.
  v <- apply(Xcs, 2L, stats::var)
  keep <- which(!is.na(v) & v > 1e-12)
  if (!length(keep)) return(na_out())

  Xsub <- Xcs[, keep, drop = FALSE]
  best_S <- integer(0); best_b0 <- mean(y); best_beta <- rep(0, p)

  lam_max <- max(abs(crossprod(Xsub, yc))) / n

  if (is.finite(lam_max) && lam_max > 1e-12) {
    lambda_seq <- exp(seq(log(lam_max), log(lam_max) - lambda_log_span,
                          length.out = nlambda))

    cvfit <- tryCatch(
      glmnet::cv.glmnet(Xsub, yc, family = "gaussian", alpha = 1,
                        intercept = FALSE, standardize = FALSE,
                        lambda = lambda_seq, nfolds = nfolds, foldid = foldid),
      error = function(e) NULL)

    if (!is.null(cvfit)) {
      coefs <- as.matrix(stats::coef(cvfit$glmnet.fit))[-1L, , drop = FALSE]

      cand <- seq_along(lambda_seq)
      if (cv_filter) {
        inrange <- which(lambda_seq <= cvfit$lambda.1se & lambda_seq >= cvfit$lambda.min)
        if (length(inrange)) cand <- inrange
      }

      best_bic <- Inf
      for (j in cand) {
        b <- coefs[, j]
        b[abs(b) < thresh] <- 0
        if (known_positive) b[b < 0] <- 0
        S1 <- keep[which(b != 0)]

        if (!length(S1)) {
          b0 <- mean(y); rss <- sum((y - b0)^2); df <- 1L
          beta_hat <- rep(0, p)
        } else {
          if (length(S1) >= n) S1 <- S1[seq_len(n - 1L)]   # keep the refit identified
          fit <- stats::lm.fit(cbind(1, Xraw[, S1, drop = FALSE]), y)
          cf <- fit$coefficients
          b0 <- cf[1L]
          beta_hat <- rep(0, p); beta_hat[S1] <- cf[-1L]
          rss <- sum(fit$residuals^2); df <- fit$rank
        }

        bic <- bic_from_rss(rss, n, df)
        if (is.finite(bic) && bic < best_bic) {
          best_bic <- bic; best_S <- S1; best_b0 <- b0; best_beta <- beta_hat
        }
      }
    }
  }

  met <- f1_from_sets(best_S, S_true)
  out <- c(Prec_main = unname(met[["Prec"]]),
           Rec_main  = unname(met[["Rec"]]),
           F1_main   = unname(met[["F1"]]),
           size_main = unname(met[["size"]]))

  if (!is.null(mu_vec)) {
    mu_hat <- rep(best_b0, n)
    if (length(best_S)) {
      mu_hat <- mu_hat + as.numeric(Xraw[, best_S, drop = FALSE] %*% best_beta[best_S])
    }
    if (mse_mode %in% c("mu", "both")) {
      out <- c(out, MSE_mu = mean((mu_hat - mu_vec)^2))
    }
    if (mse_mode %in% c("pred", "both")) {
      out <- c(out, MSE_pred = mean((mu_vec + stats::rnorm(n, 0, sigma) - mu_hat)^2))
    }
  }

  out
}


## -----------------------------------------------------------------------------
## Apply the plan to one design
## -----------------------------------------------------------------------------

#' Run every plan setting on one design and return a one-row wide summary
#'
#' Column names are `<metric>_<stat>_q<q>_D<signal>`, e.g. `F1_main_mean_q3_D1p5`,
#' with stat in {mean, sd, q0p1, SNR}. The tag encoding is `fmt_num_tag`. The
#' wide shape gives one row per (design, replication), which is what the tuning
#' step and the summarising layer both consume.
#'
#' SNR is mean / sd across Monte Carlo draws: a stability-aware version of the
#' metric that prefers designs whose screening performance does not swing across
#' noise realisations.
#'
#' @return one-row data.frame.
evaluate_screening_wide <- function(X, plan,
                                    known_positive = TRUE,
                                    nlambda = 80L, lambda_log_span = 8,
                                    cv_filter = TRUE,
                                    mse_mode = c("both", "mu", "pred")) {

  mse_mode <- match.arg(mse_mode)
  X <- as.matrix(X)
  stopifnot(nrow(X) == plan$n, ncol(X) == plan$p)
  if (!all(X %in% c(0, 1))) stop("screening expects a 0/1 design", call. = FALSE)

  Xcs <- center_scale_equalL2(X)$Xcs
  out <- list()

  for (q in plan$q_levels) {
    for (nu in plan$signal_levels) {
      draws <- plan$scen[[as.character(q)]][[as.character(nu)]]
      met_mat <- NULL

      for (b in seq_len(plan$B)) {
        sc <- draws[[b]]
        mu_vec <- as.numeric(sc$beta0 + X %*% sc$beta)

        met <- fit_lasso_bic_refit(
          Xraw = X, Xcs = Xcs, y = mu_vec + sc$eps, S_true = sc$S,
          sigma = plan$sigma, nfolds = plan$nfolds, foldid = sc$foldid,
          thresh = plan$sigma / 8, known_positive = known_positive,
          nlambda = nlambda, lambda_log_span = lambda_log_span,
          cv_filter = cv_filter, mse_mode = mse_mode, mu_vec = mu_vec)

        if (is.null(met_mat)) {
          met_mat <- matrix(NA_real_, length(met), plan$B,
                            dimnames = list(names(met), NULL))
        }
        met_mat[, b] <- met
      }

      suf <- paste0("_q", q, "_D", fmt_num_tag(nu))
      for (nm in rownames(met_mat)) {
        v <- met_mat[nm, ]
        m <- safe_mean(v); s <- safe_sd(v)
        out[[paste0(nm, "_mean", suf)]] <- m
        out[[paste0(nm, "_sd",   suf)]] <- s
        out[[paste0(nm, "_q0p1", suf)]] <- safe_quantile(v, 0.10)
        out[[paste0(nm, "_SNR",  suf)]] <-
          if (is.na(m) || is.na(s)) NA_real_ else m / max(s, 1e-12)
      }
    }
  }

  if (!length(out)) {
    warning("evaluate_screening_wide: nothing evaluated; check the plan.", call. = FALSE)
    return(data.frame())
  }
  as.data.frame(out, check.names = FALSE)
}
