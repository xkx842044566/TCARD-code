## =============================================================================
##  config/smoke_test.R -- tiny end-to-end run, for checking the plumbing
##
##  Not a scientific configuration. It exercises every code path the real
##  experiment uses -- all ten methods, both CE paths (fast and generic),
##  diagnostics, output files, the manifest -- at a size that finishes in about
##  a minute on one core.
##
##  Three jobs: p = 20, n/p = 1.5, k/p in {0.1, 0.25, 0.5}, so n = 30 and
##  k in {2, 5, 9}. R = 2 replications, 20 projection draws instead of 200.
##
##  Numbers from this run mean nothing. What it tells you is whether the code
##  runs to completion and writes what it should.
## =============================================================================

CONFIG <- list(

  label = "smoke_test",

  grid = list(
    p_set            = 20,
    n_over_p         = 1.5,
    k_over_p         = c(0.1, 0.25, 0.5),
    k_half_minus_one = TRUE
  ),

  R = 2L,

  w1 = 1,
  w2 = 1,
  phi_scaling = "legacy",

  ## Same method set as exp1, so a failure here is a failure there.
  methods = quote(list(
    method_spec("random",          "construct", source = "random"),
    method_spec("greedy_rep",      "construct", source = "greedy_rep"),
    method_spec("greedy_rep_pair", "construct", source = "greedy_rep_pair"),

    method_spec("CE_phi",     "ce", criterion = "phi"),
    method_spec("CE_V1",      "ce", criterion = "V1"),
    method_spec("CE_V2",      "ce", criterion = "V2"),
    method_spec("CE_phip",    "ce", criterion = "phip"),
    method_spec("CE_maximin", "ce", criterion = "maximin"),
    ## minimax is by far the most expensive criterion to evaluate: it scores a
    ## design against 5000 sampled candidate runs, so a full within-row sweep
    ## costs about 400 times a Phi_BCD sweep. Capped here to keep the smoke test
    ## to a minute. exp1 leaves it uncapped, matching the archived runs.
    method_spec("CE_minimax", "ce", criterion = "minimax",
                max_eval_per_row = 20L, max_pass = 2L),
    method_spec("CE_Essq",    "ce", criterion = "Essq",
                max_eval_per_row = 100L, max_pass = 10L)
  )),

  ce_ctrl = quote(ce_control(
    nstart           = 1L,
    init             = "rep_pair",
    alpha            = 1.0,
    max_pass         = 5L,          # cut down from 20
    max_eval_per_row = NULL,
    improve_tol      = 1e-8
  )),

  diag_ctrl = quote(diag_control(
    proj_q      = c(3, 4, 5),
    proj_n_draw = 20L,              # cut down from 200
    robust      = FALSE
  )),

  screening = NULL,
  tuning    = NULL,

  seed_base = 321L
)
