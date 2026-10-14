# Layer-resolved warm water volume reveals a central-Pacific outcropping signal in ENSO — code and derived data

Code, derived data and figure scripts for

> Hahn, D. S., Bucich, M., Lafarga, D., and Shen, S. S. P. *Layer-Resolved Warm Water Volume Reveals a Central-Pacific Outcropping Signal in ENSO.* (submitted to *Advances in Data Science and Adaptive Analysis*).

The paper splits equatorial Pacific warm water volume (WWV) from GODAS (1980–2023, 5°S–5°N, 150°E–80°W, upper 250 m) into a first layer
(V1: T ≥ 26 °C) and a second layer (V2: 24 °C ≤ T < 26 °C), and analyses how they respond to ENSO with K-means clustering, linear SVMs,
within-month correlations, composites, an outcrop split, an area–thickness decomposition, bootstrap tests and lead-lag correlations.
Every number, table, figure and appendix table of the paper can be regenerated from this repository.

## Quick start

```bash
conda env create -f environment.yml && conda activate wwv-layers      # or: pip install -r requirements.txt
./run_all.sh --no-godas      # everything that does not need GODAS (uses the derived data that ship in results/ and data/cache/)
# full pipeline from the raw reanalysis:
export GODAS_DIR=/path/to/GODAS_data     # folder with pottmp.<year>.nc, see data/README.md
./run_all.sh
```

The index files (Niño SST, ONI) are included as pinned copies in `data/indices/`; GODAS is not (about 8 GB, NOAA PSL).
Outputs go to `results/` (set `RESULTS_DIR` to write elsewhere). A full run takes roughly 20–40 minutes on a laptop.

## Layout

```
repo_paths.py            central paths (GODAS_DIR, RESULTS_DIR); every script finds it by walking up from its own folder
run_all.sh               regenerates results, figures and appendix tables, in dependency order
data/                    pinned NOAA index files, a derived GODAS cache, data/README.md
analysis/                scripts, one folder per stage (below)
results/                 outputs of each stage (CSV, a few PNG/TXT), same folder names as analysis/
figures/                 figure scripts and their PNG outputs; figures/paper/ holds the final Figures 1-5 as submitted
supplement/              builds the paper's appendix tables and checks that numbers in the text match the results
```

### Analysis stages

| Stage | Question / content | Scripts (`analysis/<stage>/`) | Main outputs (`results/<stage>/`) |
|---|---|---|---|
| `03_event_labels` | ONI-based DJF event labels (El Niño ≥ +0.5, La Niña ≤ −0.5) | `build_oni_labels.py` | `oni_djf_labels.csv` |
| `01_volumes_composites` | Monthly V1, V2, V_total, V20 and isotherm depths; volumes by longitude band; DJF composites; longitude–depth composite | `compute_timeseries.py` (GODAS), `spatial_bands.py` (GODAS), `composites.py`, `lon_depth_composite.py` (GODAS) | `monthly_timeseries.csv`, `monthly_timeseries_by_band.csv`, `lon_depth_isotherms.csv` |
| `02_ari_vs_oni` | Do K-means clusters of (SST, volume) recover ONI states? ARI and silhouette by feature set | `run_circularity_check.py`, `bootstrap_ci.py` | `circularity_results.csv`, `bootstrap_ci_results.csv` |
| `04_lead_lag` | Lead–lag correlation of the volumes with Niño 3.4; conventional WWV (20 °C, 120°E–80°W); phase diagrams | `compute_conventional_wwv.py` (GODAS), `compute_box120_extras.py` (GODAS), `lead_lag_analysis.py`, `followups.py`, `phase_diagram.py`, `interpolated_z20_wwv.py` (GODAS) | `lagcorr_*.csv`, `beat_persistence.csv`, `phase_diagram.png` |
| `05_robustness` | Seed stability of the SVM, anomalies versus raw values, threshold and western-boundary sweeps | `seed_stability.py`, `anomaly_reclustering.py`, `threshold_sweep.py` (GODAS), `western_boundary_sweep.py` (GODAS) | `seed_stability_w_ranges.csv`, `threshold_sweep.csv/.png`, `western_boundary_sweep.csv/.png` |
| `06_outcrop_and_signs` | Bootstrap of the central-Pacific diagnostics; layer-threshold sign test; V2 outcrop split; sign tests without strong events and detrended; within-month correlations | `bootstrap_and_thresholds.py` (GODAS), `outcrop_split.py` (GODAS), `sign_tests_robustness.py`, `within_month_correlations.py` | `bootstrap_mechanism.csv`, `threshold_sign_test.csv`, `v2_outcrop_split_*.csv`, `review_sign_tests.csv`, `within_month_correlations.csv` |
| `07_additional_analyses` | Area–thickness decomposition (A, A2), fixed-depth control by band (B), paired-bootstrap ARI gains (C2, CD), box versus threshold in lead–lag (E), SVM stability in standardised space (F), period split and sensitivity (G), vertical resolution (H), season lists (I), surface fraction by longitude (J), Niño 3.4 by phase (K), complete versus all seasons (L), ARI seed sensitivity (M), layer gradient (N), lag re-selection bootstrap (O) | `analysis_A…K_*.py`, `build_cache.py` (GODAS), `reproduce_existing.py`, `extra_flag_checks.py`, `common.py` | `A_decomposition.csv`, `B_fixed_depth_by_band_full_grid.csv`, `CD_ari_paired_bootstrap.csv`, `E_*.csv`, `F_svm_stability_normalised.csv`, `G*_*.csv`, … |

Steps marked (GODAS) read the raw reanalysis; all others run from the derived data in `results/`.

## Where each item of the paper comes from

| Paper item | Script | Output |
|---|---|---|
| Figure 1 (GODAS temperature, 3-D) | `figures/make_fig1_3d_temperature.py` (GODAS) | `fig1_3d_temperature_clean.png` (submitted version: `figures/paper/Figure_1.png`) |
| Figures 2, 3 (composites, anomalies) | `figures/make_ws_figures.py 2`, `3` | `fig_composites_ws.png`, `fig_anomalies_ws.png` |
| Figure 4 (K-means and SVM, Niño 3.4) | `figures/make_ws_figures.py 4` | `fig_svm34_ws.png` |
| Figure 5 (mechanism; panel c from stage 07 J) | `figures/make_ws_figures.py 5` | `fig_mechanism_ws.png` |
| Table 1 (SVM direction, Niño 3.4) and Table 2 (sign of w_vol by region) | `07/analysis_F_svm_stability.py` | `F_svm_stability_normalised.csv` |
| Table 3 (fixed-depth control) | `07/analysis_B_fixed_depth_bands.py` | `B_fixed_depth_by_band_full_grid.csv` |
| Table 4 (swings by longitude band) | `01/lon_depth_composite.py`, `07/analysis_G_robustness.py` | `lon_depth_isotherms.csv`, `G2_composites_by_period.csv` |
| Table 5 (outcrop split) | `06/outcrop_split.py`, `07/analysis_A_decomposition.py` | `v2_outcrop_split_*.csv`, `A_table5_reproduction_check.csv` |
| Table 6 (area–thickness decomposition) | `07/analysis_A_decomposition.py` (`A2` is the symmetric variant, not in the paper) | `A_decomposition.csv` |
| Table 7 (ARI against ONI) | `02/run_circularity_check.py` | `circularity_results.csv` |
| Section 3.3 surface fractions (Fig 5c) | `07/analysis_J_surface_fraction_by_longitude.py` | `J_surface_below26_by_longitude.csv` |
| Section 3.4 ARI gains and baseline test | `07/analysis_C2_own_region_gain.py`, `analysis_CD_ari_bootstrap.py` | `C2_own_region_ari_gain.csv`, `CD_ari_paired_bootstrap.csv` |
| Section 3.5 lead–lag, box versus threshold, interpolated 20 °C WWV | `04/lead_lag_analysis.py`, `04/interpolated_z20_wwv.py`, `07/analysis_E_wwv_box_threshold.py`, `07/analysis_O_lag_reselection_bootstrap.py` | `lagcorr_*.csv`, `E_lag_correlations.csv`, `E_block_bootstrap_differences.csv` |
| Appendix A (lead–lag tables, phase diagram, sweeps) | `07/analysis_E…`, `04/phase_diagram.py`, `05/*sweep.py` | as above |
| Appendix B (season lists, complete versus all seasons) | `07/analysis_I_period_seasons.py`, `07/analysis_L_complete_vs_all_seasons.py` | `I_period_seasons.csv`, `I_period_counts.csv` |
| Appendix C (robustness tables, K = 3, 4, 5 figure) | `07/analysis_F…`, `06/bootstrap_and_thresholds.py`, `06/sign_tests_robustness.py`, `07/analysis_G…`, `06/within_month_correlations.py`, `07/analysis_B…`, `figures/make_fig_kmeans_k345.py` | `F_*`, `threshold_sign_test.csv`, `review_sign_tests.csv`, `G*_*.csv`, `within_month_correlations.csv`, `B_*` |
| Appendix D (mechanism intervals, decomposition, vertical resolution) | `06/bootstrap_and_thresholds.py`, `07/analysis_A…`, `07/analysis_H_vertical_resolution.py`, `07/analysis_N_layer_gradient.py` | `bootstrap_mechanism.csv`, `A_decomposition.csv`, `H_isotherm_depth_vertical_sensitivity.csv` |
| Appendix E (ARI comparisons, seed sensitivity) | `07/analysis_CD…`, `07/analysis_C2…`, `07/analysis_M_ari_seed_sensitivity.py` | `CD_ari_paired_bootstrap.csv`, `C2_own_region_ari_gain.csv` |
| Appendix tables (LaTeX) | `supplement/make_appendix.py` | `supplement/appendix_wwv.tex` (generated) |
| Numbers quoted in the text agree with the results | `supplement/check_shared_values.py` | `supplement/shared_value_check.csv` (generated) |

Figures that are not in the paper (Niño 1+2 and Niño 4 SVM and K = 3–5 figures, the raw-series figure) are also in `figures/`.

## Conventions

- **Layers.** V1: T ≥ 26 °C; V2: 24 °C ≤ T < 26 °C; V_total = V1 + V2 (T ≥ 24 °C); V20 (T ≥ 20 °C) is the conventional WWV. Each grid cell is classified by the temperature at its level centre.
  Volumes are in m³ (tables and figures use 10¹⁴ m³), over 5°S–5°N, 150°E–80°W, 0–250 m (the conventional WWV uses 120°E–80°W).
- **Seasons.** A DJF season is labelled by the year of its January in the code (`jf_year`: 1983 = Dec 1982 + Jan + Feb 1983). The record runs January 1980–December 2023,
  so 1979/80 (`jf_year` 1980) has only January and February and 2023/24 (`jf_year` 2024) only December; 43 of the 45 labelled seasons are complete.
  Composites average all DJF months available for the 45 labelled seasons (16 El Niño, 16 La Niña, 13 Neutral); `06/bootstrap_and_thresholds.py` uses only the 43 complete seasons.
- **Random numbers.** All bootstraps and K-means runs are seeded. The number of K-means initialisations differs by analysis (50 for the SVM-direction tables and the period split,
  10 for the threshold sweep and the sign tests of stage 06, one fixed seed for the ARI scores); see Section 2.5 of the paper.
- **Regions.** Niño 1+2, 3, 3.4 and 4 SST from the NOAA PSL files; volumes are the same basin-wide quantity for every region.

## Reproducibility notes

- With the pinned index files, every script reproduces the stored results to 1e-9 (checked by running `run_all.sh` on a clean copy of the repository).
- The first run of `figures/make_ws_figures.py 5` and of `06/bootstrap_and_thresholds.py` reads GODAS once and writes a small cache next to its outputs.
- `supplement/check_shared_values.py` compares more than 200 numbers quoted in `adsaa/wwv_adsaa.tex` with the result files; run it after any change.
- Python scripts are formatted with `black` (line length 120).

## License and citation

Code and derived data: MIT license (`LICENSE`); the NOAA input files remain under NOAA's terms. Please cite the paper and, once archived, the Zenodo record (`CITATION.cff`).
Contact: Samuel S. P. Shen, sshen@sdsu.edu (corresponding author); Dylan S. Hahn, dhahn4065@sdsu.edu.
