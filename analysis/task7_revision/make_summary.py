"""Generate supplement/revision_analyses/RESULTS_SUMMARY.md (plain numbers for analyses A-H) from the CSV outputs."""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys; sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from common import *
def ci(r, nd=2): return f"{r.estimate:+.{nd}f} [{r.ci_lo:+.{nd}f}, {r.ci_hi:+.{nd}f}]"
L = []; P = L.append
P("# Revision analyses A-H: plain results (no paper text)\n")
P("Environment: conda env `enso` (Python 3.12, numpy 2.5.3, scipy 1.18.1, scikit-learn 1.9.1, pandas 3.0.5, xarray 2026.7.0). Data: GODAS monthly potential temperature 1980-2023 "
  "(pottmp.<year>.nc, NOAA PSL); NOAA PSL Nino files (header: ERSST V6) and CPC ONI file pinned locally in `data/indices/` (retrieval date in RETRIEVED.txt). "
  "Volumes/labels: results/task1_relabeling/monthly_timeseries*.csv and results/task3_labels/oni_djf_labels.csv (unchanged). All numbers below are reruns.\n")
P("## 0. Reproduction of existing numbers with the pinned files\n- SVM normal-vector ranges over 50 seeds (Table S1 source) and the 60-case ARI table reproduce to machine precision (max abs difference 1e-16).\n"
  "- Monthly band volumes rebuilt from GODAS match results/task1_relabeling/monthly_timeseries_by_band.csv to a relative difference of 1.8e-7.\n"
  "- DJF ONI in the stored label table equals today's CPC file exactly for all 45 seasons (0.0 difference; no category changes).\n"
  "- Table 4 and Table 5 composites reproduce (see A check and G2 'all' column).\n")
A = pd.read_csv(f"{OUT}/A_decomposition.csv")
P("## A. Area vs thickness decomposition of the El Nino - La Nina change in V2 (1e14 m^3; 95% bootstrap intervals, 2000 resamples of seasons)\n")
P("dV = dA*h_La + A_La*dh + dA*dh (area, thickness, cross). 'outcropping' = columns with top-level T < 26 C; 'below warm surface' = top-level T >= 26 C. Where a phase has zero area its thickness is set to the other phase's.\n")
P("| band | part | dV | area term | thickness term | cross term |\n|---|---|---|---|---|---|")
for band in ("basin", "west", "central", "east"):
    for part in ("outcropping (surface < 26 C)", "below a warm surface (>= 26 C)", "total V2 (sum of both parts)"):
        g = A[(A.band == band) & (A.part == part)].set_index("quantity")
        P(f"| {band} | {part} | " + " | ".join(ci(g.loc[k]) + (f" ({g.loc[k].share_of_dV*100:.0f}%)" if k != 'dV' else '') for k in ("dV", "area_term", "thickness_term", "cross_term")) + " |")
P("\nWhole-box total V2: the area term (SST-defined change in the outcropping vs warm-surface columns) is about 55% of the change; thickness and cross terms are about 46%.\n")
B_ = pd.read_csv(f"{OUT}/B_fixed_depth_by_band_full_grid.csv")
P("## B. Fixed-depth control by band (December, Nino 3.4)\n")
P("w = standardised SVM normal (seed 0); a = w/sigma (physical units, the quantity listed in the paper's Table 3); seeds = share of 50 K-means seeds with w_feature > 0; r = within-month correlation of the layer-mean temperature with SST.\n")
P("| area | layer | w_SST | w_feat | a_SST | a_feat | seeds w_feat>0 | r(SST, feature) |\n|---|---|---|---|---|---|---|---|")
for _, r in B_[(B_.region == "Nino3.4") & (B_.month == "December")].iterrows():
    P(f"| {r.area} | {r.layer} | {r.w_SST:.3f} | {r.w_feat:+.3f} | {r.a_SST_physical:.3f} | {r.a_feat_physical:+.3f} | {r.frac_seeds_wfeat_positive:.2f} | {r.r_SST_feature:+.2f} |")
g = B_.assign(pos=B_.w_feat > 0).groupby(["area", "layer"]).pos.sum()
P("\nAll 12 region-month cases, number with a positive feature coefficient: " + "; ".join(f"{a} {l}: {int(v)}/12" for (a, l), v in g.items()) + ".\n")
CD = pd.read_csv(f"{OUT}/CD_ari_paired_bootstrap.csv")
P("## C. ARI gain from adding V1 to an SST baseline (paired bootstrap, 500 resamples; DJF mean; K-means seed 0)\n")
P("| comparison | DJF-mean difference (n_init=10) | 95% interval, per-month resampling | 95% interval, shared seasons |\n|---|---|---|---|")
for comp in CD[CD.analysis == "C"].comparison.unique():
    a = CD[(CD.comparison == comp) & (CD.month == "DJF mean")]; pm = a[a.scheme == "per-month"].iloc[0]; ss = a[a.scheme == "shared-season"].iloc[0]
    P(f"| {comp} | {pm['diff']:+.3f} | [{pm.ci_lo:+.3f}, {pm.ci_hi:+.3f}] | [{ss.ci_lo:+.3f}, {ss.ci_hi:+.3f}] |")
P("\n## D. Volume-only (V1, V2) minus SST-only, same bootstrap\n")
P("| comparison | DJF mean | per-month interval | shared-season interval | Dec | Jan | Feb |\n|---|---|---|---|---|---|---|")
for comp in CD[CD.analysis == "D"].comparison.unique():
    a = CD[(CD.comparison == comp)]; pm = a[(a.scheme == "per-month") & (a.month == "DJF mean")].iloc[0]; ss = a[(a.scheme == "shared-season") & (a.month == "DJF mean")].iloc[0]
    mo = {m: a[(a.scheme == "per-month") & (a.month == m)].iloc[0] for m in ("December", "January", "February")}
    P(f"| {comp} | {pm['diff']:+.3f} | [{pm.ci_lo:+.3f}, {pm.ci_hi:+.3f}] | [{ss.ci_lo:+.3f}, {ss.ci_hi:+.3f}] | " + " | ".join(f"{mo[m]['diff']:+.2f} [{mo[m].ci_lo:+.2f}, {mo[m].ci_hi:+.2f}]" for m in mo) + " |")
Eb = pd.read_csv(f"{OUT}/E_block_bootstrap_differences.csv"); El = pd.read_csv(f"{OUT}/E_lag_correlations.csv")
P("\n## E. Like-for-like WWV: box vs threshold (lag correlation with the Nino 3.4 anomaly; volume leads)\n")
P("| series | best leading lag | r at best lag | r at lag 3 | r at lag 5 |\n|---|---|---|---|---|")
for _, r in El.iterrows(): P(f"| {r.series} | {int(r.best_leading_lag)} | {r.r_best:.3f} | {r.r_lag3:.3f} | {r.r_lag5:.3f} |")
P("\nDifferences in r (own best leading lags), 95% moving-block bootstrap intervals, 2000 resamples. 'existing' = lag applied after resampling (scheme of results/task4_leadlag/followups.py, which IS a moving-block bootstrap with the three series resampled together; lagged pairs straddling a block seam mix two blocks); 'pair-intact' = each lagged pair kept intact.\n")
P("| comparison | observed | existing, 12-mo | existing, 24-mo | pair-intact, 12-mo | pair-intact, 24-mo |\n|---|---|---|---|---|---|")
for comp in Eb.comparison.unique():
    a = Eb[(Eb.comparison == comp) & (Eb.lags == "own best lag")]; f = lambda v, b: (lambda r: f"[{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]")(a[(a.bootstrap == v) & (a.block_months == b)].iloc[0])
    P(f"| {comp} ({a.description.iloc[0]}) | {a.observed_diff.iloc[0]:+.3f} | {f('existing', 12)} | {f('existing', 24)} | {f('pair-intact', 12)} | {f('pair-intact', 24)} |")
F = pd.read_csv(f"{OUT}/F_svm_stability_normalised.csv")
P("\n## F. SVM stability (50 seeds; first-10-seed ranges are in the CSV)\n")
P(f"- Sign of the volume component of the unit normal is the expected one in every seed in all 24 cases: {bool(F.sign_nV_ok.all())}.\n- Angle theta = atan2(n_vol, n_SST): range of case means {F.theta_mean.min():.0f} to {F.theta_mean.max():.0f} deg; widest within-case range over seeds {float((F.theta_max-F.theta_min).max()):.0f} deg (median {float((F.theta_max-F.theta_min).median()):.0f} deg); widest range of n_vol {float((F.nV_max-F.nV_min).max()):.2f} (raw w_vol: {float((F.wV_max-F.wV_min).max()):.2f}).\n- Cosine between the SVM normal and the El Nino-like minus La Nina-like centroid-difference vector: minimum over cases {F.cos_nd_min.min():.2f}, median {F.cos_nd_mean.median():.2f}.\n- Proposed replacement for Table 1 (unit normal, Nino 3.4): `F_proposed_Table1.tex`.\n")
G1 = pd.read_csv(f"{OUT}/G1_sign_test_by_period.csv"); G2 = pd.read_csv(f"{OUT}/G2_composites_by_period.csv"); G3 = pd.read_csv(f"{OUT}/G3_strongest_elnino_removed.csv")
P("## G. Robustness\n")
P("**G1 sign test by period** (seasons labelled by the year of their January; 50 seeds): cases (of 24) with the expected sign in every seed: " + "; ".join(f"{k}: {int((v.frac_expected_sign_50seeds==1).sum())}/{len(v)}" for k, v in G1.groupby('subset')) + ". Events: 1980-1999 has 7 El Nino and 5 La Nina seasons, 2000-2024 has 9 and 11.\n")
P("**G2 composites by period** (95% bootstrap intervals):\n\n| quantity (central band unless stated) | 1980-1999 | 2000-2024 | all |\n|---|---|---|---|")
def g2(q):
    s = G2[G2.quantity == q].set_index("period"); return [f"{s.loc[p].estimate:+.2f} [{s.loc[p].ci_lo:+.2f}, {s.loc[p].ci_hi:+.2f}]" for p in ("1980-1999", "2000-2024", "all (1980-2024 seasons)")]
for lab, q in (("thickness change (m)", "central_thick_change"), ("D26 swing (m)", "central_D26_swing"), ("D24 swing (m)", "central_D24_swing"), ("V2 swing (1e14 m3)", "central_V2_swing"), ("V1 swing (1e14 m3)", "central_V1_swing"),
               ("V2 outcropping swing", "central_V2out_swing"), ("V2 below warm surface swing", "central_V2sub_swing"), ("east: thickness change (m)", "east_thick_change"), ("east: D26 swing (m)", "east_D26_swing"), ("west: thickness change (m)", "west_thick_change")):
    P(f"| {lab} | " + " | ".join(g2(q)) + " |")
s = G2[G2.quantity.isin(["central_surfcool_frac_La", "central_surfcool_frac_El"])].pivot(index="period", columns="quantity", values="estimate")
P(f"\nCentral-band fraction with surface < 26 C: La Nina {s.loc['1980-1999','central_surfcool_frac_La']:.2f} (1980-1999), {s.loc['2000-2024','central_surfcool_frac_La']:.2f} (2000-2024); El Nino {s.loc['1980-1999','central_surfcool_frac_El']:.2f}, {s.loc['2000-2024','central_surfcool_frac_El']:.2f}.\n")
P("**G3 strongest-El-Nino-removed sign test**, cases (of 24) with the expected sign in every seed:\n\n| variant | 10 seeds | 50 seeds |\n|---|---|---|")
for v, g in G3.groupby("variant"): P(f"| {v} | {int((g.frac_expected_10seeds==1).sum())} | {int((g.frac_expected_50seeds==1).sum())} |")
ex = G3[(G3.frac_expected_50seeds < 1) & (G3.variant.str.startswith('(ii)'))]
P("\nException(s): " + "; ".join(f"{r.region} {r.month} {r.layer}: expected sign in {r.frac_expected_10seeds*100:.0f}% of 10 seeds, {r.frac_expected_50seeds*100:.0f}% of 50 seeds (median w_vol {r.median_w_vol:+.2f})" for _, r in ex.iterrows()) + ".\n")
P("**2023/24:** DJF ONI = +1.84 (stored label: El Nino, strong). The December 1980-2023 table contains December 2023 (jf_year 2024); the January/February tables end with 2023 and contain no 2024 row. Excluding it leaves the result unchanged (23/24 with and without).\n")
H = pd.read_csv(f"{OUT}/H_isotherm_depth_vertical_sensitivity.csv")
P("## H. Vertical resolution\n- GODAS levels in the upper 250 m (24): 5, 15, ..., 225 m (10 m spacing) and 238 m. dz in the code = np.gradient(level depths) = 10 m everywhere except 11.5 m (225 m) and 13 m (238 m); the 24 levels sum to 244.5 m.\n"
  "- Volumes classify each cell by its level-centre temperature (no vertical interpolation). **Isotherm depths D24, D26 are linearly interpolated** between the bracketing level centres (so Table 4 already uses interpolation); where the top level is already colder than the isotherm the depth is set to 5 m.\n"
  "- Sensitivity: placing the isotherm at the upper or lower bracketing level centre instead (central band): D26 swing 78.2 to 88.0 m (interpolated 82.9), thickness change -39.8 to -49.5 m (interpolated -44.5).\n")
open(f"{OUT}/RESULTS_SUMMARY.md", "w").write("\n".join(L)); print("written", len("\n".join(L)), "chars")
