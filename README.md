# Tropical Pacific warm water volume in temperature intervals — code and derived data

Code, derived data and figure scripts for

> Hahn, D. S., Bucich, M., Lafarga, D., and Shen, S. S. P. *Tropical Pacific Warm Water Volume in Temperature Intervals: A Machine Learning and Composite Analysis of El Niño–Southern Oscillation.* (submitted to *Advances in Data Science and Adaptive Analysis*).

The paper splits equatorial Pacific warm water volume (WWV) from GODAS (1980–2023, 5°S–5°N, 150°E–80°W, upper 250 m) into a warm layer
(V1: T ≥ 26 °C) and a cooler layer (V2: 24 °C ≤ T < 26 °C), and analyses how they respond to ENSO with K-means clustering, linear SVMs,
within-month correlations, composites, an outcrop split, an area–thickness decomposition, bootstrap tests and lead-lag correlations.
Archived version (v1.0.0): Zenodo, https://doi.org/10.5281/zenodo.25077382

Every number, table and figure of the paper can be regenerated from this repository; the tables behind the robustness and sensitivity tests that the paper only summarizes are in `results/`.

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
run_all.sh               regenerates results and figures, in dependency order
data/                    pinned NOAA index files, a derived GODAS cache, data/README.md
analysis/                scripts, one folder per stage (below)
results/                 outputs of each stage (CSV, a few PNG/TXT), same folder names as analysis/
figures/                 figure scripts and their PNG outputs; figures/paper/ holds the final Figures 1-8 as submitted
checks/                  checks that the numbers quoted in the paper match the results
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
| `07_additional_analyses` | Area–thickness decomposition (A, A2), fixed-depth control by band (B), paired-bootstrap ARI gains (C2, CD), box versus threshold in lead–lag (E), SVM stability in standardised space (F), period split and sensitivity (G), vertical resolution (H), season lists (I), surface fraction by longitude (J), Niño 3.4 by phase (K), complete versus all seasons (L), ARI seed sensitivity (M), layer gradient (N), lag re-selection bootstrap (O), ARI with V1 or V2 taken 0–6 months before the SST month (P), V2 by longitude split by surface temperature (Q), ceiling of the ARI and misclassified seasons (R), western edge of the box (S), what the split adds over one volume (T), why V2 behaves as it does (U), the surface fraction below 26 °C and the EN4 cold-tongue regression (V) | `analysis_A…K_*.py`, `build_cache.py` (GODAS), `reproduce_existing.py`, `extra_flag_checks.py`, `common.py` | `A_decomposition.csv`, `B_fixed_depth_by_band_full_grid.csv`, `CD_ari_paired_bootstrap.csv`, `E_*.csv`, `F_svm_stability_normalised.csv`, `G*_*.csv`, … |
| `08_en4_check` | Second product: EN4 (EN.4.2.2) versus GODAS for the band swings, outcrop split and central-band bootstrap, through identical code (Section 3.3) | `download_en4_subset.py` (network, about 14 GB streamed, 49 MB kept), `en4_mechanism_check.py` (GODAS + EN4) | `en4_vs_godas.csv`, `en4_vs_godas_table.txt` |
| `09_lim` | Linear inverse model (LIM; Penland and Sardeshmukh 1995) of (Niño 3.4, V1, V2) and (Niño 3.4, V1+V2): ENSO mode, layer loadings and phases, same-time cancellation in the sum; stage 1 (GODAS): tau test, consistency checks, year-block bootstrap, cross-validated forecasts; stage 2 at τ0 = 3: fixed-depth control (0–50 / 50–150 m mean temperature), EN4 and the 25/27 °C boundaries (Sections 2.5 and 3.5). `LIM_SUMMARY.md` gives the results and caveats (τ0 from the declared fallback, fit-validity and Q shares per run, cancellation measure defined after stage 1) | `wwv_lim.py [all\|stage1\|stage2]` (stage 2 reads GODAS and EN4 once to build the 25/27 °C and EN4 series) | `LIM_SUMMARY.md`, `lim_eigen_summary.csv`, `lim_tau_test.csv`, `lim_stage2_comparison.csv`, `lim_stage2_eigen_summary.csv`, `lim_stage2_tau_test.csv`, `layer_series_*.csv`, `fig_lim_*.png` |

Steps marked (GODAS) read the raw reanalysis; all others run from the derived data in `results/`.

## Where each item of the paper comes from

| Paper item | Script | Output |
|---|---|---|
| Figure 1 (three Decembers, the motivating figure in the Introduction: 3-D cutaway and equatorial sections; GODAS temperature, not EOFs) | `figures/make_fig1_3d_temperature.py` (GODAS) | `fig1_3d_temperature_ws.png` (a flat-section alternative, `make_fig_sections.py`, is not used in the paper) |
| Figure 2 (layer definitions on the composite sections) | `figures/make_fig_layers.py` (needs `figures/mechanism_composite.npz`, built by `make_ws_figures.py 5`) | `fig_layers_ws.png` |
| Figure 3 (composites) | `figures/make_ws_figures.py 2` | `fig_composites_ws.png` |
| Figure 4 (monthly V1, V2 and Niño 3.4 anomalies with strong-event bands) | `figures/make_ws_figures.py 3` | `fig_anomalies_ws.png` |
| Figure 5 (K-means and SVM, Niño 3.4) | `figures/make_ws_figures.py 4` | `fig_svm34_ws.png` |
| Figure 6 (maps of the 24–26 °C layer thickness and of where the surface is cooler than 26 °C, La Niña, El Niño and their difference, with the west/central/east band borders; from stage 07 Q) | `figures/make_ws_figures.py 5` (also builds `mechanism_composite.npz` for Figure 1) | `fig_mechanism_ws.png` |
| Figure 7 (what the split keeps: lead–lag correlation for the 24 and 20 °C thresholds and the 150°E and 120°E boxes, and skill added to a persistence hindcast; color, grayscale and vector versions) | `figures/make_fig_leadlag.py` | `fig_leadlag_ws.png/.pdf/.eps`, `fig_leadlag_ws_gray.png/.pdf` |
| Figure 8 (what the split adds: K-means on each volume alone by lead, lead correlation of V1, V2, the sum and WWV with Niño 3.4, cold-tongue and warm-pool regression skill; from stage 07 T) | `figures/make_fig_split.py` | `fig_split_ws.png` |
| Table 1 (DJF volume of each 2 °C temperature class by ONI category) | `01/class_volumes.py` (GODAS) | `class_volumes_djf.csv`, `class_volumes_monthly.csv` |
| Table 2 (fixed-depth control: SVM normal vector with the mean temperature of a fixed-depth band) | `07/analysis_B_fixed_depth_bands.py` | `B_fixed_depth_by_band_full_grid.csv` |
| Table 3 (swings by longitude band) | `01/lon_depth_composite.py`, `07/analysis_G_robustness.py` | `lon_depth_isotherms.csv`, `G2_composites_by_period.csv` |
| Table 4 (outcrop split) | `06/outcrop_split.py`, `07/analysis_A_decomposition.py` | `v2_outcrop_split_*.csv`, `A_table5_reproduction_check.csv` |
| Area–thickness decomposition (Section 3.3 text; `A2` is the symmetric variant, not in the paper) | `07/analysis_A_decomposition.py` | `A_decomposition.csv` |
| ARI against ONI, including Niño 3.4 SST alone (Section 3.5 text) | `02/run_circularity_check.py` | `circularity_results.csv` |
| Section 3.3 surface fractions by longitude | `07/analysis_J_surface_fraction_by_longitude.py` | `J_surface_below26_by_longitude.csv` |
| Section 3.5 ARI gains from adding a layer to SST, and baseline test | `07/analysis_C2_own_region_gain.py`, `analysis_CD_ari_bootstrap.py` | `C2_own_region_ari_gain.csv`, `CD_ari_paired_bootstrap.csv` |
| Section 3.5 ARI with V1 or V2 taken 0–6 months before the SST month (method in Section 2.5; skewness, warm-cluster size) | `07/analysis_P_lagged_v1_ari.py [V1\|V2]` | `P_lagged_v1_*.csv`, `P_lagged_v2_*.csv` |
| Section 2.1 why the box starts at 150°E, and the results against the western edge | `07/analysis_S_western_edge.py` (GODAS) | `S_far_west_properties.csv`, `S_western_edge_sweep.csv` |
| Section 3.4 hindcast and Section 3.5 / Figure 8 what the split adds (K-means by lead with paired bootstrap and the best two-threshold ceiling, lead–lag with block bootstrap, cold-tongue and warm-pool regressions) | `07/analysis_T_split_adds.py` | `T_kmeans_by_lead.csv`, `T_kmeans_paired.csv`, `T_kmeans_ceiling_by_lead.csv`, `T_leadlag.csv`, `T_leadlag_bootstrap.csv`, `T_enso_type_skill.csv`, `T_hindcast.csv` |
| Why the K = 3 clusters agree only partly with ONI (best two-threshold cut, detrending, misclassified seasons; not quoted in the current text, where the ceiling by lead in Section 3.5 comes from `T_kmeans_ceiling_by_lead.csv`) | `07/analysis_R_ari_ceiling.py` | `R_ari_ceiling.csv`, `R_ari_ceiling_by_month.csv`, `R_misclassified_seasons.csv` |
| Section 3.3 central-band V2 reaching the surface, Figure 6 | `07/analysis_Q_v2_by_longitude.py` | `Q_v2_by_longitude.csv`, `Q_v2_band_split.csv` |
| Section 3.4 lead–lag, box versus threshold, interpolated 20 °C WWV | `04/lead_lag_analysis.py`, `04/interpolated_z20_wwv.py`, `07/analysis_E_wwv_box_threshold.py`, `07/analysis_O_lag_reselection_bootstrap.py` | `lagcorr_*.csv`, `E_lag_correlations.csv`, `E_block_bootstrap_differences.csv` |
| Section 3.5 why V2 carries little lead information (V2 = (V1+V2) − V1) and why it follows the cold-tongue index | `07/analysis_U_v2_mechanism.py` (GODAS) | `U_identity.csv`, `U_enso_type.csv`, `U_monthly.csv`, `U_leadlag.csv` |
| Section 3.5 outcrop area (share of the box with surface temperature below 26 °C) against V2 and the cold-tongue index, and the EN4 cold-tongue regression | `07/analysis_V_surface_fraction.py` (GODAS + EN4) | `V_relations.csv`, `V_enso_type.csv` |
| Section 2.5 LIM method and Section 3.5 LIM results (one ENSO mode, V1 leading, V2 nearly anti-phase, same-time cancellation; EN4, 25/27 °C and fixed-depth runs) | `09_lim/wwv_lim.py` | `lim_eigen_summary.csv`, `lim_stage2_comparison.csv`, `LIM_SUMMARY.md` |
| Numbers quoted in the text agree with the results | `checks/check_shared_values.py` | `checks/shared_value_check.csv` (generated) |

Figures that are not in the paper (the ARI comparison with SST by region and lead, `make_fig_ari.py`, summarised in Section 3.5; Niño 1+2 and Niño 4 SVM and K = 3–5 figures, the raw-series figure) are also in `figures/`.

## Conventions

- **Layers.** V1: T ≥ 26 °C; V2: 24 °C ≤ T < 26 °C; V_total = V1 + V2 (T ≥ 24 °C); V20 (T ≥ 20 °C) is the conventional WWV. Each grid cell is classified by the temperature at its level centre.
  Volumes in the result files are in m³ or 10¹⁴ m³, as stated in each script; the paper's tables and figures use 10⁶ km³ (= 10¹⁵ m³), over 5°S–5°N, 150°E–80°W, 0–250 m (the conventional WWV uses 120°E–80°W).
- **Seasons.** A DJF season is labelled by the year of its January in the code (`jf_year`: 1983 = Dec 1982 + Jan + Feb 1983). The record runs January 1980–December 2023,
  so 1979/80 (`jf_year` 1980) has only January and February and 2023/24 (`jf_year` 2024) only December; 43 of the 45 labelled seasons are complete.
  Composites average all DJF months available for the 45 labelled seasons (16 El Niño, 16 La Niña, 13 Neutral); `06/bootstrap_and_thresholds.py` uses only the 43 complete seasons.
- **Random numbers.** All bootstraps and K-means runs are seeded. The number of K-means initialisations differs by analysis (50 for the SVM-direction tables and the period split,
  10 for the threshold sweep and the sign tests of stage 06, one fixed seed for the ARI scores); see Section 2.5 of the paper.
- **Regions.** Niño 1+2, 3, 3.4 and 4 SST from the NOAA PSL files; volumes are the same basin-wide quantity for every region.

## Reproducibility notes

- With the pinned index files, every script reproduces the stored results to 1e-9 (checked by running `run_all.sh` on a clean copy of the repository).
- The first run of `figures/make_ws_figures.py 5` and of `06/bootstrap_and_thresholds.py` reads GODAS once and writes a small cache next to its outputs.
- `checks/check_shared_values.py` compares the 389 numbers quoted in the paper with the result files; pass the path of the paper's LaTeX source (`python checks/check_shared_values.py path/to/wwv_adsaa.tex`) and run it after any change.
- Python scripts are formatted with `black` (line length 120).

## License and citation

Code and derived data: MIT license (`LICENSE`); the NOAA input files remain under NOAA's terms. Please cite the paper and the Zenodo record, https://doi.org/10.5281/zenodo.25077382 (`CITATION.cff`).
Contact: Samuel S. P. Shen, sshen@sdsu.edu (corresponding author); Dylan S. Hahn, dhahn4065@sdsu.edu.
