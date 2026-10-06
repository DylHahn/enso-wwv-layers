# Revision analyses A-H: plain results (no paper text)

Environment: conda env `enso` (Python 3.12, numpy 2.5.3, scipy 1.18.1, scikit-learn 1.9.1, pandas 3.0.5, xarray 2026.7.0). Data: GODAS monthly potential temperature 1980-2023 (pottmp.<year>.nc, NOAA PSL); NOAA PSL Nino files (header: ERSST V6) and CPC ONI file pinned locally in `data/indices/` (retrieval date in RETRIEVED.txt). Volumes/labels: results/task1_relabeling/monthly_timeseries*.csv and results/task3_labels/oni_djf_labels.csv (unchanged). All numbers below are reruns.

## 0. Reproduction of existing numbers with the pinned files
- SVM normal-vector ranges over 50 seeds (Table S1 source) and the 60-case ARI table reproduce to machine precision (max abs difference 1e-16).
- Monthly band volumes rebuilt from GODAS match results/task1_relabeling/monthly_timeseries_by_band.csv to a relative difference of 1.8e-7.
- DJF ONI in the stored label table equals today's CPC file exactly for all 45 seasons (0.0 difference; no category changes).
- Table 4 and Table 5 composites reproduce (see A check and G2 'all' column).

## A. Area vs thickness decomposition of the El Nino - La Nina change in V2 (1e14 m^3; 95% bootstrap intervals, 2000 resamples of seasons)

dV = dA*h_La + A_La*dh + dA*dh (area, thickness, cross). 'outcropping' = columns with top-level T < 26 C; 'below warm surface' = top-level T >= 26 C. Where a phase has zero area its thickness is set to the other phase's.

| band | part | dV | area term | thickness term | cross term |
|---|---|---|---|---|---|
| basin | outcropping (surface < 26 C) | -2.33 [-2.73, -1.95] | -2.37 [-2.77, -1.97] (101%) | +0.10 [-0.17, +0.43] (-4%) | -0.07 [-0.30, +0.11] (3%) |
| basin | below a warm surface (>= 26 C) | +0.37 [+0.23, +0.52] | +1.30 [+1.07, +1.55] (347%) | -0.53 [-0.63, -0.43] (-141%) | -0.40 [-0.54, -0.28] (-106%) |
| basin | total V2 (sum of both parts) | -1.96 [-2.30, -1.61] | -1.07 [-1.27, -0.88] (55%) | -0.42 [-0.71, -0.10] (22%) | -0.47 [-0.77, -0.22] (24%) |
| west | outcropping (surface < 26 C) | -0.60 [-0.86, -0.36] | -0.60 [-0.86, -0.36] (100%) | +0.00 [+0.00, +0.00] (-0%) | -0.00 [-0.00, +0.00] (0%) |
| west | below a warm surface (>= 26 C) | -0.28 [-0.36, -0.20] | +0.10 [+0.06, +0.15] (-36%) | -0.35 [-0.45, -0.25] (125%) | -0.03 [-0.05, -0.01] (10%) |
| west | total V2 (sum of both parts) | -0.88 [-1.19, -0.59] | -0.50 [-0.71, -0.30] (57%) | -0.35 [-0.45, -0.25] (40%) | -0.03 [-0.05, -0.01] (3%) |
| central | outcropping (surface < 26 C) | -2.05 [-2.29, -1.80] | -2.10 [-2.32, -1.89] (103%) | +0.44 [+0.04, +0.81] (-21%) | -0.39 [-0.74, -0.04] (19%) |
| central | below a warm surface (>= 26 C) | +0.38 [+0.26, +0.50] | +1.45 [+1.27, +1.66] (381%) | -0.24 [-0.29, -0.18] (-63%) | -0.83 [-1.03, -0.65] (-219%) |
| central | total V2 (sum of both parts) | -1.67 [-1.97, -1.38] | -0.65 [-0.84, -0.45] (39%) | +0.20 [-0.23, +0.61] (-12%) | -1.22 [-1.68, -0.83] (73%) |
| east | outcropping (surface < 26 C) | +0.32 [+0.09, +0.52] | -0.24 [-0.33, -0.16] (-75%) | +0.96 [+0.77, +1.18] (301%) | -0.40 [-0.62, -0.23] (-125%) |
| east | below a warm surface (>= 26 C) | +0.27 [+0.17, +0.39] | +0.22 [+0.15, +0.31] (82%) | +0.02 [-0.00, +0.03] (6%) | +0.03 [-0.00, +0.08] (12%) |
| east | total V2 (sum of both parts) | +0.59 [+0.42, +0.75] | -0.02 [-0.04, +0.00] (-3%) | +0.97 [+0.78, +1.20] (164%) | -0.36 [-0.57, -0.22] (-62%) |

Whole-box total V2: the area term (SST-defined change in the outcropping vs warm-surface columns) is about 55% of the change; thickness and cross terms are about 46%.

## B. Fixed-depth control by band (December, Nino 3.4)

w = standardised SVM normal (seed 0); a = w/sigma (physical units, the quantity listed in the paper's Table 3); seeds = share of 50 K-means seeds with w_feature > 0; r = within-month correlation of the layer-mean temperature with SST.

| area | layer | w_SST | w_feat | a_SST | a_feat | seeds w_feat>0 | r(SST, feature) |
|---|---|---|---|---|---|---|---|
| box | 0-50 m | 0.752 | +0.753 | 0.734 | +0.654 | 1.00 | +0.99 |
| box | 50-150 m | 0.816 | +0.684 | 0.797 | +0.703 | 1.00 | +0.91 |
| west | 0-50 m | 0.662 | +0.794 | 0.646 | +1.211 | 1.00 | +0.88 |
| west | 50-150 m | 0.802 | -0.402 | 0.783 | -0.446 | 0.00 | -0.26 |
| central | 0-50 m | 0.784 | +0.800 | 0.766 | +0.599 | 1.00 | +0.98 |
| central | 50-150 m | 0.849 | +0.680 | 0.829 | +0.397 | 1.00 | +0.90 |
| east | 0-50 m | 0.669 | +0.851 | 0.653 | +0.488 | 1.00 | +0.96 |
| east | 50-150 m | 0.532 | +0.496 | 0.519 | +0.257 | 1.00 | +0.85 |

All 12 region-month cases, number with a positive feature coefficient: box 0-50 m: 12/12; box 50-150 m: 12/12; central 0-50 m: 12/12; central 50-150 m: 12/12; east 0-50 m: 12/12; east 50-150 m: 12/12; west 0-50 m: 11/12; west 50-150 m: 1/12.

## C. ARI gain from adding V1 to an SST baseline (paired bootstrap, 500 resamples; DJF mean; K-means seed 0)

| comparison | DJF-mean difference (n_init=10) | 95% interval, per-month resampling | 95% interval, shared seasons |
|---|---|---|---|
| (1+2, 3.4, V1) minus (1+2, 3.4) | +0.041 | [-0.054, +0.272] | [-0.061, +0.311] |
| (3, 3.4, V1) minus (3, 3.4) | -0.000 | [-0.111, +0.237] | [-0.124, +0.281] |
| (4, 3.4, V1) minus (4, 3.4) | -0.078 | [-0.187, +0.113] | [-0.201, +0.116] |
| (3.4, V1) minus (3.4)  [existing check] | -0.096 | [-0.251, +0.152] | [-0.282, +0.168] |
| (1+2, V1) minus (1+2)  [existing check] | +0.219 | [+0.089, +0.398] | [+0.078, +0.464] |

## D. Volume-only (V1, V2) minus SST-only, same bootstrap

| comparison | DJF mean | per-month interval | shared-season interval | Dec | Jan | Feb |
|---|---|---|---|---|---|---|
| (V1,V2) minus (Nino 1+2 SST only) | +0.224 | [+0.147, +0.493] | [+0.118, +0.494] | +0.03 [-0.13, +0.44] | +0.20 [-0.00, +0.68] | +0.44 [+0.21, +0.79] |
| (V1,V2) minus (Nino 3 SST only) | +0.079 | [-0.066, +0.296] | [-0.092, +0.326] | -0.04 [-0.32, +0.26] | +0.08 [-0.19, +0.43] | +0.19 [-0.06, +0.64] |
| (V1,V2) minus (Nino 3.4 SST only) | -0.189 | [-0.347, +0.096] | [-0.342, +0.082] | -0.64 [-0.71, +0.04] | +0.09 [-0.38, +0.41] | -0.02 [-0.37, +0.42] |
| (V1,V2) minus (Nino 4 SST only) | -0.155 | [-0.278, +0.091] | [-0.311, +0.138] | -0.29 [-0.57, +0.12] | +0.00 [-0.31, +0.37] | -0.18 [-0.35, +0.28] |

## E. Like-for-like WWV: box vs threshold (lag correlation with the Nino 3.4 anomaly; volume leads)

| series | best leading lag | r at best lag | r at lag 3 | r at lag 5 |
|---|---|---|---|---|
| V24_box150 | 3 | 0.709 | 0.709 | 0.649 |
| V20_box150 | 3 | 0.663 | 0.663 | 0.643 |
| V24_box120 | 4 | 0.540 | 0.527 | 0.534 |
| V20_box120 | 5 | 0.524 | 0.474 | 0.524 |

Differences in r (own best leading lags), 95% moving-block bootstrap intervals, 2000 resamples. 'existing' = lag applied after resampling (scheme of results/task4_leadlag/followups.py, which IS a moving-block bootstrap with the three series resampled together; lagged pairs straddling a block seam mix two blocks); 'pair-intact' = each lagged pair kept intact.

| comparison | observed | existing, 12-mo | existing, 24-mo | pair-intact, 12-mo | pair-intact, 24-mo |
|---|---|---|---|---|---|
| V24_box150 - V20_box120 (headline: this paper's volume minus conventional WWV) | +0.185 | [+0.148, +0.310] | [+0.136, +0.290] | [+0.119, +0.274] | [+0.122, +0.267] |
| V20_box150 - V20_box120 (BOX effect at 20 C (150E vs 120E)) | +0.139 | [+0.125, +0.269] | [+0.102, +0.262] | [+0.085, +0.234] | [+0.077, +0.239] |
| V24_box120 - V20_box120 (THRESHOLD effect in the 120E box (24 vs 20 C)) | +0.016 | [+0.002, +0.096] | [-0.015, +0.081] | [-0.033, +0.055] | [-0.028, +0.059] |
| V24_box150 - V24_box120 (BOX effect at 24 C (150E vs 120E)) | +0.169 | [+0.119, +0.238] | [+0.112, +0.248] | [+0.115, +0.249] | [+0.108, +0.257] |
| V24_box150 - V20_box150 (THRESHOLD effect in the 150E box (24 vs 20 C)) | +0.046 | [-0.006, +0.065] | [+0.002, +0.064] | [+0.012, +0.070] | [+0.009, +0.066] |

## F. SVM stability (50 seeds; first-10-seed ranges are in the CSV)

- Sign of the volume component of the unit normal is the expected one in every seed in all 24 cases: True.
- Angle theta = atan2(n_vol, n_SST): range of case means -66 to 57 deg; widest within-case range over seeds 38 deg (median 3 deg); widest range of n_vol 0.51 (raw w_vol: 0.75).
- Cosine between the SVM normal and the El Nino-like minus La Nina-like centroid-difference vector: minimum over cases 0.90, median 0.99.
- Proposed replacement for Table 1 (unit normal, Nino 3.4): `F_proposed_Table1.tex`.

## G. Robustness

**G1 sign test by period** (seasons labelled by the year of their January; 50 seeds): cases (of 24) with the expected sign in every seed: 1980-1999: 24/24; 2000-2024: 24/24. Events: 1980-1999 has 7 El Nino and 5 La Nina seasons, 2000-2024 has 9 and 11.

**G2 composites by period** (95% bootstrap intervals):

| quantity (central band unless stated) | 1980-1999 | 2000-2024 | all |
|---|---|---|---|
| thickness change (m) | -38.09 [-52.32, -22.80] | -44.58 [-49.76, -33.59] | -44.46 [-48.72, -36.17] |
| D26 swing (m) | +83.82 [+72.46, +92.71] | +80.46 [+65.19, +89.59] | +82.91 [+73.17, +88.85] |
| D24 swing (m) | +45.73 [+28.22, +61.61] | +35.87 [+27.55, +43.97] | +38.44 [+30.89, +46.42] |
| V2 swing (1e14 m3) | -1.79 [-2.37, -1.23] | -1.56 [-1.94, -1.22] | -1.67 [-1.96, -1.38] |
| V1 swing (1e14 m3) | +4.08 [+3.50, +4.66] | +3.43 [+2.99, +3.93] | +3.67 [+3.30, +4.06] |
| V2 outcropping swing | -2.19 [-2.73, -1.66] | -1.95 [-2.22, -1.66] | -2.05 [-2.29, -1.81] |
| V2 below warm surface swing | +0.40 [+0.20, +0.60] | +0.38 [+0.23, +0.53] | +0.38 [+0.25, +0.50] |
| east: thickness change (m) | +25.92 [+16.10, +39.58] | +32.10 [+23.14, +34.99] | +31.71 [+20.32, +36.85] |
| east: D26 swing (m) | +21.99 [+0.46, +44.55] | +2.12 [+0.09, +17.61] | +8.19 [+0.17, +25.83] |
| west: thickness change (m) | -14.13 [-26.64, -5.38] | -6.41 [-13.54, -2.75] | -9.12 [-15.80, -4.23] |

Central-band fraction with surface < 26 C: La Nina 0.85 (1980-1999), 0.78 (2000-2024); El Nino 0.07, 0.12.

**G3 strongest-El-Nino-removed sign test**, cases (of 24) with the expected sign in every seed:

| variant | 10 seeds | 50 seeds |
|---|---|---|
| (i) all years | 24 | 24 |
| (ii) without strongest El Nino (1982,1997,2015) | 23 | 23 |
| (iii) also without 2023/24 | 23 | 23 |

Exception(s): Nino1+2 February V2: expected sign in 20% of 10 seeds, 32% of 50 seeds (median w_vol +0.92).

**2023/24:** DJF ONI = +1.84 (stored label: El Nino, strong). The December 1980-2023 table contains December 2023 (jf_year 2024); the January/February tables end with 2023 and contain no 2024 row. Excluding it leaves the result unchanged (23/24 with and without).

## H. Vertical resolution
- GODAS levels in the upper 250 m (24): 5, 15, ..., 225 m (10 m spacing) and 238 m. dz in the code = np.gradient(level depths) = 10 m everywhere except 11.5 m (225 m) and 13 m (238 m); the 24 levels sum to 244.5 m.
- Volumes classify each cell by its level-centre temperature (no vertical interpolation). **Isotherm depths D24, D26 are linearly interpolated** between the bracketing level centres (so Table 4 already uses interpolation); where the top level is already colder than the isotherm the depth is set to 5 m.
- Sensitivity: placing the isotherm at the upper or lower bracketing level centre instead (central band): D26 swing 78.2 to 88.0 m (interpolated 82.9), thickness change -39.8 to -49.5 m (interpolated -44.5).
