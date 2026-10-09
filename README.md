# Code and derived data: "Two Layers of Equatorial Pacific Warm Water Volume Respond Oppositely to ENSO"

GODAS 1980-2023; layers V1 (T >= 26 C) and V2 (24 <= T < 26 C), 5S-5N, 150E-80W.

## Layout
- `repo_paths.py`  central paths. `GODAS_DIR` (env var) = folder with NOAA PSL GODAS `pottmp.<year>.nc` (not redistributed; <https://psl.noaa.gov/data/gridded/data.godas.html>). `RESULTS_DIR` (env var, optional) overrides `results/`.
- `data/indices/`  pinned local copies of the Nino SST index files and CPC ONI used for every result (`RETRIEVED.txt` has retrieval dates). `data/cache/godas_band_cache.npz` = derived band quantities.
- `analysis/taskN_*/`  scripts; `results/taskN_*/`  their outputs (CSV/PNG/TXT). `analysis/task7_revision/` -> `results/revision_analyses/`.
- `figures/`  scripts for the manuscript figures (outputs are written next to the scripts).
- `environment.yml`, `run_revision_analyses.sh`.

## Paper item -> script
| Item | Script(s) | Output |
|---|---|---|
| Fig 1 (3-D temperature) | `figures/make_fig1_3d_temperature.py` (needs GODAS) | `figures/fig1_*.png` |
| Fig 5c data (surface < 26 C by longitude), Nino 3.4 SST by phase | `analysis/task7_revision/analysis_J_surface_fraction_by_longitude.py` (GODAS), `analysis_K_nino34_by_phase_and_crossings.py` | `results/revision_analyses/J_*.csv`, `K_*.csv` |
| Fig 2, 3, 4, 5 and SI K-means/SVM figures | `figures/make_ws_figures.py` (+ `make_fig_svm.py`, `make_fig_mechanism.py`, `make_fig_motivation.py`) | `figures/fig_*_ws.png` |
| Monthly V1, V2, V20 series | `analysis/task1_relabeling/compute_timeseries.py` (GODAS) | `results/task1_relabeling/monthly_timeseries.csv` |
| ONI DJF labels (45 seasons) | `analysis/task3_labels/build_oni_labels.py` | `results/task3_labels/oni_djf_labels.csv` |
| Table 1 / Table S1 (SVM normal vectors, seed stability) | `analysis/task5_robustness/seed_stability.py`; revision version `task7_revision/analysis_F_svm_stability.py` | `seed_stability_w_ranges.csv`; `F_svm_stability_normalised.csv`, `F_proposed_Table1.tex` |
| Table 3 (fixed-depth) | `analysis/task1_relabeling/fixed_depth_clustering.py` | `fixed_depth_svm_geometry.csv` |
| Table 4 (longitude bands), Fig 5 mechanism | `analysis/task1_relabeling/spatial_bands.py`, `lon_depth_composite.py`; bootstrap `task6_submission_checks/bootstrap_and_thresholds.py` | `composites_by_band.csv`, `lon_depth_isotherms.csv`, `bootstrap_mechanism.csv` |
| Table 5 (outcrop split) | `analysis/task6_submission_checks/outcrop_split.py` | `v2_outcrop_split_*.csv` |
| Table 6 (ARI vs ONI) | `analysis/task2_circularity/run_circularity_check.py`, `bootstrap_ci.py` | `circularity_results.csv`, `bootstrap_ci_results.csv` |
| Lead-lag (SI Text S1) | `analysis/task4_leadlag/*.py` | `lagcorr_*.csv`, `block_bootstrap_difference_test.csv` |
| Appendices of the paper (ADSAA takes no supplementary files): `supplement/make_appendix.py` writes `adsaa/appendix_wwv.tex` from the result CSVs |  | `adsaa/appendix_wwv.tex` |
| Full supplement (Tables S1-S14, Figures S1-S9; kept here only) | `supplement/make_supplement.py` (tables from the result CSVs), figure scripts above; `supplement/check_shared_values.py` compares main-text numbers with the CSVs (211 checks) | `supplement/si_wwv_adsaa.pdf` |
| Revision analyses A-H (+ A2 symmetric decomposition, C2 own-region ARI gain, I season lists) | `analysis/task7_revision/*.py` (`run_revision_analyses.sh`) | `results/revision_analyses/RESULTS_SUMMARY.md` |

Check the table numbering against the current manuscript before submission.

## Reproducibility notes
- All scripts read the pinned index files in `data/indices/` (the original task scripts downloaded them from NOAA at run time). With the pinned files, the 24 outputs of the non-GODAS original scripts (tasks 2-6) and the two GODAS sweeps (threshold, western boundary) were regenerated and match the stored results to 1e-9.
- Composites in the paper average all DJF months of the 45 ONI-labelled seasons (16 El Nino, 16 La Nina, 13 Neutral), including the incomplete 1979/80 (Jan-Feb only) and 2023/24 (Dec only) seasons; the Table S3 bootstrap uses the 43 complete seasons. See `results/revision_analyses/I_period_seasons.csv`.
- Every `task7_revision` output in `results/revision_analyses/` was regenerated from this folder and is byte-identical to the original run (A, CD and F checked after the move).
- `results/task6_submission_checks/review_ari_gain_bootstrap.csv` is kept as originally produced. Re-running `review_checks.py` gives identical point estimates but different bootstrap CIs (e.g. Nino 3.4: [-0.24, 0.16] original, [-0.29, 0.18] rerun) although the seed is fixed. This file is superseded by `CD_ari_paired_bootstrap.csv` and is not used for a number in the paper.
- Scripts that read GODAS need `GODAS_DIR`; scripts that read only the CSVs/cache run without it.
