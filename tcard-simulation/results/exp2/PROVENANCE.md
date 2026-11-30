# Provenance of the files in this directory

Imported 2026-08-17 14:54:26 by scripts/import_legacy_results.R.

Source directory : /stat-nx1/stat/home/grad/kexinx/TCARD/Simulation_0320/result
Files read       : 24
Weight arm       : not encoded in these file names; no filter applied
Config grid      : config/exp2_weight_tuning.R
Scenarios written: 24
job_id source    : make_scenario_grid() for that config

## These are NOT output of the code in this repository

They were produced by the earlier pipeline (simulation_functions_0123.R and
its driver) and converted here to the current file layout and column names.
No value was recomputed; only names, identifiers and file organisation changed.

Re-running this package will not reproduce them exactly. Known differences:

1. Phi_BCD scaling. The legacy coordinate exchange descended w1*V1 + w2*V2 on
   the raw sums, whereas Eq. (14) defines (w1/p)V1 + (w2/C(p,2))V2. With
   w2 = 1 the two agree only after w1_legacy = w1_paper * (p-1)/2. Set
   phi_scaling = 'legacy' in the config to match these files.

2. CE_minimax. The legacy code redrew its 5000-point candidate set at every
   objective evaluation, so swaps were accepted on resampling noise. This
   package holds the candidate set fixed within a search, under which no swap
   improves the criterion and CE_minimax returns its starting design. In
   these archived files CE_minimax already sits within about 1e-7 of
   greedy_rep_pair, so the practical difference is small.

3. Replication seeding. Seeds are now addressed by
   (seed_base, job_id, rep, stream) rather than seed_base + job_id, so
   individual replications differ even where the distributions agree.

## Column name changes applied

  rep_imbalance -> V1
  conc_disp -> V2
  obj_phiold -> obj_phi
  ga_totaltime_sec -> time_total_sec
  ga_avgtime_sec -> time_avg_sec
  ga_iters -> n_starts
  ga_best_score -> best_obj
  obj_phi (hinged legacy variant) -> obj_phi_hinged

The legacy obj_phiold is the criterion of Eq. (14) and now occupies obj_phi.
