## =============================================================================
##  config/exp1_main_comparison.R -- paper Section 5.4.1
##
##  Structural and projection comparison of model-free criteria at the
##  parameter-free default w1 = w2 = 1. No downstream screening: Section 5.3
##  states that screening performance is assessed only in the weight-tuning
##  study, and dropping it here cuts the cost of this experiment by well over an
##  order of magnitude.
##
##  Reported quantities: B1_eff, B2_eff, trC2, lam_min, proj_q{3,4,5}_logdet_mean,
##  time_total_sec.
## =============================================================================

CONFIG <- list(

  label = "exp1_main_comparison",

  ## ---- scenario grid ------------------------------------------------------
  ## Exactly the cells drawn by draw_0201_lineplot.R:
  ##   P_KEEP  = c(20, 40, 60, 80)
  ##   KP_KEEP = c(0.1, 0.25, 0.5)
  ##   both n/p budgets (Figure 3 shows two blocks per panel)
  ## 24 jobs.
  ##
  ## The k/p = 0.2 level present in the 2026-02-01 cluster archive is dropped:
  ## the plotting script filters it out, so it never reaches the paper.
  ##
  ## k_half_minus_one = TRUE keeps the archive's convention, k = p/2 - 1 at the
  ## top level (9 at p = 20, 19 at p = 40). The nominal ratio 0.5 is still what
  ## is recorded in k_over_p, so the k_ratio %in% c(0.1, 0.25, 0.5) filter in
  ## the plotting script matches. Section 5.1 says k = floor(0.5 p); set FALSE
  ## to follow the text instead.
  grid = list(
    p_set            = c(20, 40, 60, 80),
    n_over_p         = c(1.5, 3),
    k_over_p         = c(0.1, 0.25, 0.5),
    k_half_minus_one = TRUE
  ),

  R = 30L,

  ## ---- Phi_BCD weights ----------------------------------------------------
  ## phi_scaling = "legacy" applies (w1, w2) to the raw sums V1, V2, which is
  ## what the archived runs did and is required to reproduce the published
  ## figures. "paper" applies the per-count scaling of Eq. (14), under which
  ## w1 = w2 = 1 is genuinely one fixed default across all p.
  ##
  ## Conversion at w2 = 1:  w1_legacy = w1_paper * (p - 1) / 2.
  w1 = 1,
  w2 = 1,
  phi_scaling = "legacy",

  ## ---- methods ------------------------------------------------------------
  ## greedy_rep is retained in the output although the paper omits it from the
  ## main-body figures: it compresses the y-axis. Filter it in the plotting
  ## layer rather than dropping it here, so the claim that it is worse stays
  ## checkable.
  ##
  ## Essq is the only criterion with a per-swap cost high enough to need
  ## subsampling; its overrides match the archived runs.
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

  ## ---- controls -----------------------------------------------------------
  ce_ctrl = quote(ce_control(
    nstart           = 1L,
    init             = "rep_pair",
    alpha            = 1.0,
    max_pass         = 20L,
    max_eval_per_row = NULL,
    improve_tol      = 1e-8
  )),

  ## Figures 2 and 3 draw B1_eff, B2_eff and proj_q{3,4,5}_logdet_mean, but the
  ## full obj_* profile is retained so every criterion the paper discusses can
  ## be quoted from the same output, matching the legacy OC_set.
  ## obj_minimax is the expensive column (5000 sampled candidate runs per
  ## design); drop it from `criteria` only if you are certain no table needs it.
  ## Note the distinction: that would remove the post-hoc obj_minimax column,
  ## not the CE_minimax method, which is a separate row above.
  diag_ctrl = quote(diag_control(
    proj_q      = c(3, 4, 5),
    proj_n_draw = 200L,
    robust      = FALSE,
    criteria    = c("phi", "V1", "V2", "Essq", "phip", "maximin", "minimax",
                    "D", "A", "E")
  )),

  ## ---- no downstream screening in this experiment -------------------------
  screening = NULL,
  tuning    = NULL,

  seed_base = 321L
)
