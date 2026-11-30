## =============================================================================
##  config/exp2_weight_tuning.R -- paper Section 5.4.2 (Algorithm 2)
##
##  Oracle q-aware tuning of w1, evaluated against downstream screening. This is
##  the expensive experiment: each replication builds one CE design per w1 grid
##  point and runs the full screening plan on each, so the cost per replication
##  is roughly length(w1_grid) x |q| x |signal| x B lasso fits.
##
##  Reported quantities: F1_main_mean_q{q}_D{nu} relative to greedy_rep_pair,
##  and the tuned w1 itself.
## =============================================================================

CONFIG <- list(

  label = "exp2_weight_tuning",

  grid = list(
    p_set            = c(20, 40, 60, 80),
    n_over_p         = c(1.5, 3),
    k_over_p         = c(0.1, 0.25, 0.5),
    k_half_minus_one = TRUE
  ),

  R = 30L,

  ## Fixed-weight reference methods are still evaluated at w1 = w2 = 1 so the
  ## tuned designs have a like-for-like comparison in the same output file.
  w1 = 1,
  w2 = 1,
  phi_scaling = "legacy",

  methods = quote(list(
    method_spec("random",          "construct", source = "random"),
    method_spec("greedy_rep",      "construct", source = "greedy_rep"),
    method_spec("greedy_rep_pair", "construct", source = "greedy_rep_pair"),

    method_spec("CE_phi",     "ce", criterion = "phi"),
    method_spec("CE_V1",      "ce", criterion = "V1"),
    method_spec("CE_V2",      "ce", criterion = "V2"),
    method_spec("CE_phip",    "ce", criterion = "phip"),
    method_spec("CE_maximin", "ce", criterion = "maximin"),
    method_spec("CE_minimax", "ce", criterion = "minimax"),
    method_spec("CE_Essq",    "ce", criterion = "Essq",
                max_eval_per_row = 100L, max_pass = 10L)
  )),

  ce_ctrl = quote(ce_control(
    nstart           = 1L,
    init             = "rep_pair",
    alpha            = 1.0,
    max_pass         = 20L,
    max_eval_per_row = NULL,
    improve_tol      = 1e-8
  )),

  diag_ctrl = quote(diag_control(
    proj_q      = c(3, 4, 5),
    proj_n_draw = 200L,
    robust      = FALSE
  )),

  ## ---- screening plan ------------------------------------------------------
  ## q_levels: the archived runs used c(2, 3, 4, 5) while Section 5.3 states
  ## q in {3, 4, 5}. Kept at the run value; the reported figures filter to
  ## {3, 4, 5}. Reconcile the text with whichever set you keep.
  ##
  ## signal_levels is nu in Eq. (28), the common active coefficient. Under 0/1
  ## coding nu is the mean shift from inactive to active, so it is directly
  ## interpretable as a signal-to-noise ratio when sigma = 1.
  screening = list(
    B             = 50L,
    q_levels      = c(2, 3, 4, 5),
    signal_levels = c(0.5, 1, 1.5, 2, 2.5, 3),
    sigma         = 1,
    mu            = 0,
    nfolds        = 5L
  ),

  ## ---- tuning --------------------------------------------------------------
  ## The grid spans five orders of magnitude at 0.2 dex, i.e. 26 points. Note
  ## that with phi_scaling = "legacy" a tuned value w1* is on the raw-sum scale;
  ## multiply by 2 / (p - 1) before quoting it against Eq. (14).
  tuning = list(
    w1_grid     = quote(10^seq(-3, 2, by = 0.2)),
    w2_fixed    = 1,
    metric      = "F1_main",
    stat        = "mean",
    agg_signal  = "mean",
    standardize = "zscore",
    mse_mode    = "both"
  ),

  seed_base = 321L
)
