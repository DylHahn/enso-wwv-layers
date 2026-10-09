#!/usr/bin/env bash
# Re-run the revision analyses (A-H) from the cached band quantities.  Needs: conda env (environment.yml),
# data/indices (included), data/cache/godas_band_cache.npz (included; rebuild with build_cache.py, which needs GODAS_DIR).
set -euo pipefail
cd "$(dirname "$0")/analysis/task7_revision"
# python build_cache.py            # only if data/cache is missing; reads GODAS_DIR (pottmp.<year>.nc), slow
python reproduce_existing.py       # reproduces the numbers already in the paper first
for s in analysis_A_decomposition analysis_A2_symmetric_decomposition analysis_B_fixed_depth_bands analysis_CD_ari_bootstrap analysis_C2_own_region_gain analysis_E_wwv_box_threshold \
         analysis_F_svm_stability analysis_G_robustness analysis_H_vertical_resolution analysis_I_period_seasons analysis_J_surface_fraction_by_longitude analysis_K_nino34_by_phase_and_crossings extra_flag_checks make_summary; do
  echo "== $s"; python $s.py
done

# supplement: figures are made by figures/make_ws_figures.py, make_fig_svm.py (S1-S2), make_figS_k345.py (S6-S8), make_figS_raw_series.py (S9);
# S3-S5 come from analysis/task4_leadlag/phase_diagram.py and task5_robustness/western_boundary_sweep.py, threshold_sweep.py (the sweeps need GODAS_DIR)
cd ../../supplement && python make_appendix.py && python make_supplement.py && latexmk -pdf si_wwv_adsaa.tex && python check_shared_values.py
