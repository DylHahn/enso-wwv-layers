#!/usr/bin/env bash
# Regenerate every result and figure of the paper.
#
#   ./run_all.sh                 full pipeline, starting from GODAS (set GODAS_DIR first)
#   ./run_all.sh --no-godas      skip the steps that read GODAS and use the derived data that ship in results/ and data/cache/
#
# Outputs go to results/ (override with RESULTS_DIR), figures to figures/.
# Total run time is roughly 20-40 minutes on a laptop; the GODAS steps add a few minutes of I/O.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}
NOGODAS=0; [[ "${1:-}" == "--no-godas" ]] && NOGODAS=1
if [[ $NOGODAS -eq 0 && -z "${GODAS_DIR:-}" && ! -d data/GODAS_data ]]; then
  echo "GODAS_DIR is not set (folder with pottmp.<year>.nc from NOAA PSL). Set it, or run with --no-godas."; exit 1
fi
run()   { echo "== $1"; $PY "analysis/$1.py"; }                       # needs no GODAS
rung()  { if [[ $NOGODAS -eq 1 ]]; then echo "-- skipped (GODAS): $1"; else run "$1"; fi; }   # reads GODAS

# 03 event labels -> 01 volumes and composites
run  03_event_labels/build_oni_labels
rung 01_volumes_composites/compute_timeseries
rung 01_volumes_composites/spatial_bands
run  01_volumes_composites/composites
rung 01_volumes_composites/lon_depth_composite
# 02 ARI against ONI labels
run  02_ari_vs_oni/run_circularity_check
run  02_ari_vs_oni/bootstrap_ci
# 04 lead-lag
rung 04_lead_lag/compute_conventional_wwv
rung 04_lead_lag/compute_box120_extras
run  04_lead_lag/lead_lag_analysis
rung 04_lead_lag/interpolated_z20_wwv
run  04_lead_lag/followups
run  04_lead_lag/phase_diagram
# 05 robustness
run  05_robustness/seed_stability
run  05_robustness/anomaly_reclustering
rung 05_robustness/threshold_sweep
rung 05_robustness/western_boundary_sweep
# 06 outcrop split and sign tests
rung 06_outcrop_and_signs/bootstrap_and_thresholds
rung 06_outcrop_and_signs/outcrop_split
run  06_outcrop_and_signs/sign_tests_robustness
run  06_outcrop_and_signs/within_month_correlations
# 07 additional analyses (decomposition, period split, ARI baselines, lead-lag box/threshold, ...)
rung 07_additional_analyses/build_cache
run  07_additional_analyses/reproduce_existing
for s in analysis_A_decomposition analysis_A2_symmetric_decomposition analysis_B_fixed_depth_bands analysis_CD_ari_bootstrap analysis_C2_own_region_gain \
         analysis_E_wwv_box_threshold analysis_F_svm_stability analysis_G_robustness analysis_H_vertical_resolution analysis_I_period_seasons; do
  run 07_additional_analyses/$s
done
rung 07_additional_analyses/analysis_J_surface_fraction_by_longitude
rung 07_additional_analyses/analysis_Q_v2_by_longitude
rung 07_additional_analyses/analysis_S_western_edge
run  07_additional_analyses/analysis_K_nino34_by_phase_and_crossings
run  07_additional_analyses/extra_flag_checks
for s in analysis_L_complete_vs_all_seasons analysis_M_ari_seed_sensitivity analysis_O_lag_reselection_bootstrap analysis_P_lagged_v1_ari analysis_R_ari_ceiling analysis_T_split_adds; do
  run 07_additional_analyses/$s
done
$PY analysis/07_additional_analyses/analysis_P_lagged_v1_ari.py V2   # the same lead analysis for the second layer
# 09 linear inverse model (Sections 2.5 and 3.5; results/09_lim/LIM_SUMMARY.md). Stage 2 reuses the EN4 and 25/27 C layer series cached in
# results/09_lim/layer_series_*.csv; delete them to rebuild from GODAS (GODAS_DIR) and EN4 (data/EN4_data, from 08_en4_check).
run  09_lim/wwv_lim

# figures (outputs are written next to the scripts)
echo "== figures"
$PY figures/make_ws_figures.py all            # Figures 3, 4, 5 and 6 of the paper; the mechanism figure needs the GODAS composite on first use
$PY figures/make_fig_layers.py                   # Figure 2
$PY figures/make_fig_leadlag.py                  # Figure 7
$PY figures/make_fig_split.py                    # Figure 8
$PY figures/make_fig_ari.py                      # ARI against ONI with SST (not in the paper; Section 3.5 text)
for r in Nino1+2 Nino4; do $PY figures/make_fig_svm.py $r; done
$PY figures/make_fig_kmeans_k345.py
$PY figures/make_fig_raw_series.py
[[ $NOGODAS -eq 0 ]] && $PY figures/make_fig1_3d_temperature.py     # Figure 1
[[ $NOGODAS -eq 0 ]] && $PY figures/make_fig_sections.py            # optional flat-section alternative to Figure 1 (not in the paper)

run  07_additional_analyses/analysis_N_layer_gradient     # reads figures/mechanism_composite.npz, built by the figure scripts above

# check that numbers quoted in the text agree with the results
echo "== checks"
(cd checks && $PY check_shared_values.py)
