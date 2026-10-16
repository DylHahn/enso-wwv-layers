"""Check that numbers quoted in the main text (adsaa/wwv_adsaa.tex) agree with the values in the result CSVs.
Each check = (what, snippet that must occur in the tex, value recomputed from the CSVs, tolerance).  Prints OK / MISMATCH and writes shared_value_check.csv.
Usage: python check_shared_values.py [path/to/wwv_adsaa.tex]"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS
import os, sys, re
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TEX_PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "adsaa", "wwv_adsaa.tex")
if not os.path.exists(TEX_PATH):
    print(
        f"{TEX_PATH} not found: pass the path of the paper source to check it (python check_shared_values.py path/to/wwv_adsaa.tex)"
    )
    sys.exit(0)
TEX = open(TEX_PATH).read()


def rd(p):
    return pd.read_csv(f"{RESULTS}/{p}")


checks = []


def chk(what, snippet, value, text_value, tol):
    present = snippet in TEX
    ok = present and abs(value - text_value) <= tol + 1e-12
    checks.append(
        dict(
            check=what,
            snippet_in_tex=present,
            text_value=text_value,
            supplement_value=round(float(value), 4),
            tol=tol,
            status="OK" if ok else ("SNIPPET NOT FOUND" if not present else "MISMATCH"),
        )
    )


G2 = rd("07_additional_analyses/G2_composites_by_period.csv")
allp = G2[G2.period.str.startswith("all")].set_index("quantity")
H = rd("07_additional_analyses/H_isotherm_depth_vertical_sensitivity.csv")
Hi = H[H.isotherm_depth == "interpolated"].set_index("band")
M = rd("06_outcrop_and_signs/bootstrap_mechanism.csv").set_index(["band", "stat"])
A = rd("07_additional_analyses/A_decomposition.csv")
Ak = lambda b, p, q: A[(A.band == b) & (A.part == p) & (A.quantity == q)].iloc[0]
chk("east V2 net gain (gross-exchange sentence)", "in the east band, $+0.59", allp.loc["east_V2_swing"].estimate, 0.59, 0.005)
# ---- Table 4 (main) vs G2 'all' (same frame) and vs Table S3 (complete seasons; stated tolerance)
T4 = {
    "west": (-0.62, -0.88, -22.9, -13.8, 26.6, 17.5),
    "central": (3.67, -1.67, 38.4, 82.9, 65.9, 21.4),
    "east": (1.07, 0.59, 39.9, 8.2, 2.9, 34.6),
}
for b, (v1, v2, d24, d26, tl, te) in T4.items():
    for nm, key, tv, tol in (
        ("V1 swing", "V1_swing", v1, 0.005),
        ("V2 swing", "V2_swing", v2, 0.005),
        ("D24 swing", "D24_swing", d24, 0.05),
        ("D26 swing", "D26_swing", d26, 0.05),
        ("thickness La Nina", "thick_La", tl, 0.05),
        ("thickness El Nino", "thick_El", te, 0.05),
    ):
        chk(
            f"Table 4 {b} {nm} vs G2(all)",
            f"{b.capitalize()}" if False else "tab:bands",
            allp.loc[f"{b}_{key}"].estimate,
            tv,
            tol,
        )
    s3 = {
        "V1 swing": (M.loc[(b.capitalize(), "V1_swing_m3")].estimate / 1e14, v1, 0.035),
        "V2 swing": (M.loc[(b.capitalize(), "V2_swing_m3")].estimate / 1e14, v2, 0.035),
        "D24 swing": (M.loc[(b.capitalize(), "D24_swing")].estimate, d24, 0.55),
        "D26 swing": (M.loc[(b.capitalize(), "D26_swing")].estimate, d26, 0.55),
    }
    for nm, (sv, tv, tol) in s3.items():
        chk(f"Table 4 {b} {nm} vs Table S3 (complete seasons; stated tolerance)", "at most about 0.6~m", sv, tv, tol)
# ---- isotherm interpolation numbers in 3.3
chk(
    "central D26 swing interpolated (H) = 82.9",
    "82.9~m to between 78.2 and 88.0",
    Hi.loc["central"].D26_swing,
    82.9,
    0.05,
)
Hall = H[H.band == "central"]
chk("central D26 swing lowest placement = 78.2", "78.2 and 88.0", Hall.D26_swing.min(), 78.2, 0.05)
chk("central D26 swing highest placement = 88.0", "78.2 and 88.0", Hall.D26_swing.max(), 88.0, 0.05)
chk("central thickness change lowest = -49.5", "$-39.8$ and $-49.5$", Hall.thick_change.min(), -49.5, 0.05)
chk("central thickness change highest = -39.8", "$-39.8$ and $-49.5$", Hall.thick_change.max(), -39.8, 0.05)
# ---- decomposition numbers (Table 6 main vs A)
for b, p, q, tv, snip in (
    ("basin", "outcropping (surface < 26 C)", "dV", -2.33, "($-2.37$ of $-2.33$)"),
    ("basin", "below a warm surface (>= 26 C)", "dV", 0.37, "($+0.37$; interval"),
    ("basin", "total V2 (sum of both parts)", "dV", -1.96, "of the total $-1.96$"),
    ("basin", "total V2 (sum of both parts)", "area_term", -1.07, "the area term is $-1.07\\times10^{14}$"),
    ("basin", "total V2 (sum of both parts)", "thickness_term", -0.42, "the thickness term $-0.42$"),
    ("basin", "total V2 (sum of both parts)", "cross_term", -0.47, "the cross term $-0.47$"),
    ("central", "total V2 (sum of both parts)", "cross_term", -1.22, "$-1.22$ (73\\%) cross term"),
    ("east", "total V2 (sum of both parts)", "thickness_term", 0.97, "through thickness ($+0.97$)"),
):
    chk(f"decomposition {b} {p} {q}", snip, Ak(b, p, q).estimate, tv, 0.005)
chk(
    "decomposition area share 55%",
    "that is 55\\%, 22\\% and 24\\%",
    100 * Ak("basin", "total V2 (sum of both parts)", "area_term").share_of_dV,
    55,
    0.5,
)
# ---- Table 5 outcrop (A check file)
O = rd("07_additional_analyses/A_table5_reproduction_check.csv").set_index("phase")
for nm, v, tv in (
    ("V2 outcropping La Nina", O.loc["La Nina"].V2_out, 3.57),
    ("V2 outcropping El Nino", O.loc["El Nino"].V2_out, 1.23),
    ("V2 below warm La Nina", O.loc["La Nina"].V2_sub, 1.72),
    ("V2 below warm El Nino", O.loc["El Nino"].V2_sub, 2.09),
    ("surface<26 central La Nina", O.loc["La Nina"].frac_central_count, 0.80),
    ("surface<26 central El Nino", O.loc["El Nino"].frac_central_count, 0.10),
    ("surface<26 east La Nina", O.loc["La Nina"].frac_east_count, 0.84),
    ("surface<26 east El Nino", O.loc["El Nino"].frac_east_count, 0.49),
):
    chk(f"Table 5 {nm}", "tab:outcrop", v, tv, 0.005)
chk("abstract V2 outcropping La Nina (3.6)", "falls from 3.6 to $1.2", O.loc["La Nina"].V2_out, 3.6, 0.05)
chk("abstract V2 outcropping El Nino (1.2)", "falls from 3.6 to $1.2", O.loc["El Nino"].V2_out, 1.2, 0.05)
# ---- Table 3 (fixed depth, December Nino 3.4) vs B
B = rd("07_additional_analyses/B_fixed_depth_by_band_full_grid.csv")
Bd = B[(B.region == "Nino3.4") & (B.month == "December")].set_index(["area", "layer"])
for (a, l), (ws, wf, sd, r) in {
    ("box", "0-50 m"): (0.752, 0.753, 1.0, 0.99),
    ("box", "50-150 m"): (0.816, 0.684, 1.0, 0.91),
    ("west", "0-50 m"): (0.662, 0.794, 1.0, 0.88),
    ("west", "50-150 m"): (0.802, -0.402, 0.0, -0.26),
    ("central", "0-50 m"): (0.784, 0.800, 1.0, 0.98),
    ("central", "50-150 m"): (0.849, 0.680, 1.0, 0.90),
    ("east", "0-50 m"): (0.669, 0.851, 1.0, 0.96),
    ("east", "50-150 m"): (0.532, 0.496, 1.0, 0.85),
}.items():
    x = Bd.loc[(a, l)]
    chk(f"Table 3 {a} {l} w_SST", "tab:fixeddepth", x.w_SST, ws, 0.0006)
    chk(f"Table 3 {a} {l} w_feature", "tab:fixeddepth", x.w_feat, wf, 0.0006)
    chk(f"Table 3 {a} {l} seeds", "tab:fixeddepth", x.frac_seeds_wfeat_positive, sd, 0.005)
    chk(f"Table 3 {a} {l} r", "tab:fixeddepth", x.r_SST_feature, r, 0.006)
for a, l, tv in (
    ("west", "0-50 m", 11),
    ("west", "50-150 m", 1),
    ("box", "0-50 m", 12),
    ("central", "50-150 m", 12),
    ("east", "50-150 m", 12),
):
    s = B[(B.area == a) & (B.layer == l)]
    chk(f"fixed-depth positive cases {a} {l}", "tab:fixeddepth", int((s.w_feat > 0).sum()), tv, 0)
# ---- Table 1 (unit normal, Nino 3.4) vs F
F = rd("07_additional_analyses/F_svm_stability_normalised.csv")
Fn = F[F.region == "Nino3.4"].set_index(["month", "layer"])


def sgn(x, n):
    return ("$+$" if x >= 0 else "$-$") + f"{abs(x):.{n}f}"


chk(
    "widest theta range over all 24 cases = 38 deg",
    "widest range of the angle is $38^\\circ$",
    (F.theta_max - F.theta_min).max(),
    38,
    0.5,
)
chk("median theta range = 3 deg", "(median $3^\\circ$)", (F.theta_max - F.theta_min).median(), 3, 0.5)
chk("min cosine normal vs centroid direction >= 0.90", "at least 0.90 in all 24 cases", F.cos_nd_min.min(), 0.90, 0.005)
chk("median cosine = 0.99", "median 0.99", F.cos_nd_mean.median(), 0.99, 0.005)
# ---- Section 3.1 correlations / thresholds / sign tests
Cc = rd("06_outcrop_and_signs/within_month_correlations.csv")
chk("r(SST,V2) minimum (most negative) -0.93", "$r=-0.49$ to $-0.93$", Cc["r(SST,V2)"].min(), -0.93, 0.005)
chk("r(SST,V2) maximum -0.49", "$r=-0.49$ to $-0.93$", Cc["r(SST,V2)"].max(), -0.49, 0.005)
chk("r(V1,V2) mean about -0.8", "($r\\approx-0.8$)", Cc["r(V1,V2)"].mean(), -0.8, 0.02)
T = rd("06_outcrop_and_signs/threshold_sign_test.csv")
Tg = T.groupby(["region", "upper_threshold", "layer"]).frac_seeds_wvol_positive.mean()
chk(
    "threshold 26/27: V1 all 1.0",
    "every region, month and initialization",
    float(T[T.upper_threshold.isin([26, 27]) & (T.layer == "V1")].frac_seeds_wvol_positive.min()),
    1.0,
    0,
)
chk(
    "threshold 26/27: V2 all 0.0",
    "every region, month and initialization",
    float(T[T.upper_threshold.isin([26, 27]) & (T.layer == "V2")].frac_seeds_wvol_positive.max()),
    0.0,
    0,
)
chk(
    "threshold 25: only Nino3 Feb V1 below 1",
    "first layer in Ni\\~no 3 in February",
    float(
        T[
            (T.upper_threshold == 25) & (T.layer == "V1") & ((T.region != "Nino3") | (T.month != "February"))
        ].frac_seeds_wvol_positive.min()
    ),
    1.0,
    0,
)
R6 = rd("06_outcrop_and_signs/review_sign_tests.csv")
r6 = R6[(R6.test == "without strong El Nino") & (R6.layer == "V2")]
chk(
    "strongest removed, V2: exceptions count = 1 (10 seeds)",
    "except $V_2$ for Ni\\~no 1+2 in February",
    int(((r6.frac_wvol_positive != 0)).sum()),
    1,
    0,
)
G3 = rd("07_additional_analyses/G3_strongest_elnino_removed.csv")
g3 = G3[
    (G3.variant.str.startswith("(ii)")) & (G3.region == "Nino1+2") & (G3.month == "February") & (G3.layer == "V2")
].iloc[0]
chk(
    "Nino1+2 Feb V2 expected sign in 32% of 50 seeds",
    "32\\% of 50 initializations",
    g3.frac_expected_50seeds * 100,
    32,
    0.5,
)
chk(
    "G3 (ii) cases holding in all 50 seeds = 23",
    "23 of 24 cases hold in every initialization",
    int(((G3.variant.str.startswith("(ii)")) & (G3.frac_expected_50seeds == 1)).sum()),
    23,
    0,
)
G1 = rd("07_additional_analyses/G1_sign_test_by_period.csv")
for per in ("1980-1999", "2000-2023"):
    chk(
        f"period split {per}: 24 of 24",
        "all 24 cases have the expected sign in every one of 50 initializations",
        int((G1[G1.subset == per].frac_expected_sign_50seeds == 1).sum()),
        24,
        0,
    )
# ---- season counts
PC = rd("07_additional_analyses/I_period_counts.csv").set_index(["half", "category"])
chk(
    "1980-1999 El Nino seasons = 7",
    "7 El Ni\\~no and 5 La Ni\\~na seasons",
    PC.loc[("1980-1999", "El Nino")].labelled,
    7,
    0,
)
chk("1980-1999 La Nina = 5", "7 El Ni\\~no and 5 La Ni\\~na seasons", PC.loc[("1980-1999", "La Nina")].labelled, 5, 0)
h2 = [i for i in PC.index.get_level_values(0).unique() if i.startswith("2000")][0]
chk("2000-2023 El Nino seasons = 9", "9 El Ni\\~no and 11 La Ni\\~na seasons", PC.loc[(h2, "El Nino")].labelled, 9, 0)
chk("2000-2023 La Nina = 11", "9 El Ni\\~no and 11 La Ni\\~na seasons", PC.loc[(h2, "La Nina")].labelled, 11, 0)
chk(
    "complete El Nino seasons = 14",
    "the 43 complete seasons (14 El Ni\\~no, 16 La Ni\\~na)",
    PC.loc[("all", "El Nino")].complete_DJF,
    14,
    0,
)
# ---- Section 3.3 period results vs G2
for per, key, tv, tol in (
    ("1980-1999", "central_thick_change", -38, 0.5),
    ("2000-2023", "central_thick_change", -45, 0.5),
    ("1980-1999", "central_D26_swing", 84, 0.5),
    ("2000-2023", "central_D26_swing", 80, 0.5),
    ("1980-1999", "central_D24_swing", 46, 0.5),
    ("2000-2023", "central_D24_swing", 36, 0.5),
    ("1980-1999", "central_V2_swing", -1.79, 0.005),
    ("2000-2023", "central_V2_swing", -1.56, 0.005),
    ("1980-1999", "central_V2out_swing", -2.19, 0.005),
    ("2000-2023", "central_V2out_swing", -1.95, 0.005),
    ("1980-1999", "central_V2sub_swing", 0.40, 0.005),
    ("2000-2023", "central_V2sub_swing", 0.38, 0.005),
    ("1980-1999", "central_surfcool_frac_La", 0.85, 0.005),
    ("2000-2023", "central_surfcool_frac_La", 0.78, 0.005),
    ("1980-1999", "central_surfcool_frac_El", 0.07, 0.005),
    ("2000-2023", "central_surfcool_frac_El", 0.12, 0.005),
):
    chk(
        f"period {per} {key}",
        "The result is not specific to one part of the record",
        G2[(G2.period == per) & (G2.quantity == key)].estimate.iloc[0],
        tv,
        tol,
    )
# ---- Section 3.4 ARI
S = rd("02_ari_vs_oni/circularity_results.csv")
print("circularity_results columns:", S.columns.tolist()) if False else None
CD = rd("07_additional_analyses/CD_ari_paired_bootstrap.csv")
C2 = rd("07_additional_analyses/C2_own_region_ari_gain.csv")
c2 = lambda reg, s="per-month": C2[
    (C2.comparison == f"(Nino {reg} SST, V1) minus (Nino {reg} SST)") & (C2.month == "DJF mean") & (C2.scheme == s)
].iloc[0]
for reg, tv, lo, hi in (
    ("1+2", 0.22, 0.08, 0.42),
    ("3", 0.17, -0.05, 0.27),
    ("3.4", -0.10, -0.27, 0.13),
    ("4", -0.06, -0.19, 0.08),
):
    r = c2(reg)
    chk(f"ARI gain Nino {reg}", "A paired bootstrap of the gain", r["diff"], tv, 0.005)
    chk(f"ARI gain Nino {reg} lower", "A paired bootstrap of the gain", r.ci_lo, lo, 0.005)
    chk(f"ARI gain Nino {reg} upper", "A paired bootstrap of the gain", r.ci_hi, hi, 0.005)
d = lambda k: CD[
    (CD.comparison == f"(V1,V2) minus (Nino {k} SST only)") & (CD.month == "DJF mean") & (CD.scheme == "per-month")
].iloc[0]
for k, tv, lo, hi in (
    ("1+2", 0.22, 0.15, 0.49),
    ("3", 0.08, -0.07, 0.30),
    ("3.4", -0.19, -0.35, 0.10),
    ("4", -0.15, -0.28, 0.09),
):
    r = d(k)
    chk(f"volume-only minus SST-only Nino {k}", "Its difference from SST-only clustering", r["diff"], tv, 0.005)
    chk(f"  lower", "Its difference from SST-only clustering", r.ci_lo, lo, 0.005)
    chk(f"  upper", "Its difference from SST-only clustering", r.ci_hi, hi, 0.005)
sh = CD[
    (CD.comparison == "(V1,V2) minus (Nino 1+2 SST only)") & (CD.month == "DJF mean") & (CD.scheme == "shared-season")
].iloc[0]
chk("shared-season Nino 1+2 lower +0.12", "(for Ni\\~no 1+2, $+0.12$ to $+0.49$", sh.ci_lo, 0.12, 0.005)
chk("shared-season Nino 1+2 upper +0.49", "(for Ni\\~no 1+2, $+0.12$ to $+0.49$", sh.ci_hi, 0.49, 0.005)
b2 = rd("02_ari_vs_oni/bootstrap_ci_results.csv")
x = b2[(b2.region == "Nino3.4") & (b2.month == "December") & (b2.feature_set == "SST only")].iloc[0]
chk("Nino3.4 Dec SST-only ARI = 1.0", "its single perfect value (December, ARI = 1.0)", x.point_ARI, 1.0, 0.005)
chk("... lower bound 0.45", "lower bound of only 0.45", x.ci_lo, 0.45, 0.005)
vo = b2[(b2.region.str.startswith("(all")) & (b2.feature_set.str.startswith("V1, V2"))].set_index("month")
for m, tv in (("December", 0.36), ("January", 0.50), ("February", 0.45)):
    chk(f"volume-only ARI {m}", "ARI 0.36, 0.50 and 0.45", vo.loc[m].point_ARI, tv, 0.005)
# ---- Section 3.5 lead-lag
EL = rd("07_additional_analyses/E_lag_correlations.csv").set_index("series")
EB = rd("07_additional_analyses/E_block_bootstrap_differences.csv")
E1 = EB[EB.lags == "own best lag"]
for s, tv in (("V24_box150", 0.71), ("V20_box150", 0.66), ("V24_box120", 0.54), ("V20_box120", 0.52)):
    chk(f"best lead r {s}", "best lead correlation: ", EL.loc[s].r_best, tv, 0.005)
hd = E1[E1.comparison == "V24_box150 - V20_box120"]
for boot, blk, lo, hi in (("pair-intact", 12, 0.119, 0.274),):
    r = hd[(hd.bootstrap == boot) & (hd.block_months == blk)].iloc[0]
    chk(
        f"headline difference {boot} {blk} lower",
        "$+0.119$ to $+0.274$",
        r.ci_lo,
        lo,
        0.0006,
    )
    chk(
        f"headline difference {boot} {blk} upper",
        "$+0.119$ to $+0.274$",
        r.ci_hi,
        hi,
        0.0006,
    )


def e1(c, boot="pair-intact", blk=12):
    return E1[(E1.comparison == c) & (E1.bootstrap == boot) & (E1.block_months == blk)].iloc[0]


for c, tv, lo, hi in (
    ("V24_box150 - V24_box120", 0.17, 0.12, 0.25),
    ("V20_box150 - V20_box120", 0.14, 0.09, 0.23),
    ("V24_box120 - V20_box120", 0.02, -0.03, 0.05),
    ("V24_box150 - V20_box150", 0.05, 0.01, 0.07),
):
    r = e1(c)
    snip = {
        "V24_box150 - V24_box120": "raises the correlation by $+0.17$ at 24$^\\circ$C",
        "V20_box150 - V20_box120": "$+0.14$ at 20$^\\circ$C",
        "V24_box120 - V20_box120": "by only $+0.02$ in the 120$^\\circ$E box",
        "V24_box150 - V20_box150": "$+0.05$ in the 150$^\\circ$E box",
    }[c]
    chk(f"box/threshold {c}", snip, r.observed_diff, tv, 0.005)
V1 = rd("04_lead_lag/lagcorr_V1.csv")
chk(
    "V1 best r 1-month lead (0.82, lag +1)",
    "$V_1$ correlates most strongly",
    V1.loc[V1.r.abs().idxmax()].r,
    0.82,
    0.005,
)

# ---- Table 6 (ARI by region and feature set) vs circularity_results.csv
S = rd("02_ari_vs_oni/circularity_results.csv")
S["fs"] = S.feature_set.str.replace(r"^\([a-e]\) ", "", regex=True)
T6 = {
    "SST only": (0.21, 0.36, 0.63, 0.59, 0.45),
    "SST, V1": (0.43, 0.53, 0.53, 0.54, 0.51),
    "SST, V2": (0.41, 0.36, 0.43, 0.49, 0.42),
    "V1, V2 (no SST)": (0.44, 0.44, 0.44, 0.44, 0.44),
    "SST, V1, V2": (0.45, 0.43, 0.67, 0.59, 0.54),
}
for fs, vals in T6.items():
    for reg, tv in zip(("Nino1+2", "Nino3", "Nino3.4", "Nino4", None), vals):
        s_ = S[S.fs == fs] if reg is None else S[(S.fs == fs) & (S.region == reg)]
        chk(
            f"ARI {fs} {reg or 'all'}",
            "We score $K=3$ clusterings from five feature sets",
            s_.ARI.mean(),
            tv,
            0.0051,
        )
sil = S.groupby("fs").silhouette.mean()
chk("silhouette SST only 0.59", "(0.59 for SST alone against 0.43--0.49)", sil["SST only"], 0.59, 0.005)
chk("silhouette min 0.43", "0.43--0.49", sil.min(), 0.43, 0.005)
chk("silhouette other max 0.49", "0.43--0.49", sil.drop("SST only").max(), 0.49, 0.005)

# ---- baseline test: Nino R SST + Nino 3.4 SST, with and without V1 (Sec 3.4, abstract, conclusions)
base = lambda comp, s="per-month": CD[(CD.comparison == comp) & (CD.month == "DJF mean") & (CD.scheme == s)].iloc[0]
b12 = base("(1+2, 3.4, V1) minus (1+2, 3.4)")
b12s = base("(1+2, 3.4, V1) minus (1+2, 3.4)", "shared-season")
b3 = base("(3, 3.4, V1) minus (3, 3.4)")
b4 = base("(4, 3.4, V1) minus (4, 3.4)")
for nm, v, tv in (
    ("baseline Nino1+2 gain", b12["diff"], 0.04),
    ("  lower", b12.ci_lo, -0.05),
    ("  upper", b12.ci_hi, 0.27),
    ("  shared lower", b12s.ci_lo, -0.06),
    ("  shared upper", b12s.ci_hi, 0.31),
    ("baseline Nino3 gain", b3["diff"], 0.00),
    ("  lower", b3.ci_lo, -0.11),
    ("  upper", b3.ci_hi, 0.24),
    ("baseline Nino4 gain", b4["diff"], -0.08),
    ("  lower", b4.ci_lo, -0.19),
    ("  upper", b4.ci_hi, 0.11),
):
    chk(f"Sec 3.4 {nm}", "Adding $V_1$ to Ni\\~no 1+2 SST and Ni\\~no 3.4 SST together", v, tv, 0.0051)

# ---- physics paragraph (Sec 3.3), Fig 5c and the 26 C rationale (Sec 2.1)
for b, tv in (("west", -9.1), ("central", -44.5), ("east", 31.7)):
    d24, d26 = allp.loc[f"{b}_D24_swing"].estimate, allp.loc[f"{b}_D26_swing"].estimate
    chk(f"thickness change = dD24 - dD26, {b}", "$\\Delta h=\\Delta D_{24}-\\Delta D_{26}$", d24 - d26, tv, 0.05)
    chk(
        f"thickness change from layer thickness {b}",
        "$\\Delta h=\\Delta D_{24}-\\Delta D_{26}$",
        allp.loc[f"{b}_thick_change"].estimate,
        tv,
        0.05,
    )
th_la, th_el = allp.loc["central_thick_La"].estimate, allp.loc["central_thick_El"].estimate
Ng = rd("07_additional_analyses/N_layer_gradient.csv").set_index(["phase", "band"])
chk(
    "effective gradient scale La Nina 0.03",
    "$0.03^\\circ$C~m$^{-1}$ in the La Ni\\~na central band",
    Ng.loc[("La Nina", "central"), "effective_scale_2C_over_thickness"],
    0.03,
    0.0015,
)
chk(
    "effective gradient scale El Nino 0.09",
    "$0.09^\\circ$C~m$^{-1}$ in El Ni\\~no ($h=21$",
    Ng.loc[("El Nino", "central"), "effective_scale_2C_over_thickness"],
    0.09,
    0.005,
)
chk(
    "actual mean gradient La Nina 0.019",
    "is $0.019^\\circ$C~m$^{-1}$ in La Ni\\~na",
    Ng.loc[("La Nina", "central"), "mean_dTdz_C_per_m"],
    0.019,
    0.0005,
)
chk(
    "actual mean gradient El Nino 0.098",
    "$0.098^\\circ$C~m$^{-1}$ in El Ni\\~no",
    Ng.loc[("El Nino", "central"), "mean_dTdz_C_per_m"],
    0.098,
    0.0005,
)
chk(
    "temperature drop across layer La Nina 1.2",
    "only 1.2$^\\circ$C",
    Ng.loc[("La Nina", "central"), "mean_temperature_drop_C"],
    1.2,
    0.05,
)
Z = rd("04_lead_lag/interpolated_z20_lagcorr.csv")
Z5 = Z[Z.lag == 5].set_index("method").r
chk("level-centre conventional WWV best r 0.524", "from 0.524 to 0.527", Z5["level-centre"], 0.524, 0.0005)
chk("interpolated conventional WWV best r 0.527", "from 0.524 to 0.527", Z5["interpolated Z20"], 0.527, 0.0005)
Ob = rd("07_additional_analyses/O_lag_reselection_bootstrap.csv")
Oh = Ob[Ob.comparison == "V24_box150 - V20_box120"].set_index("block_months")
chk("headline difference +0.18", "difference $+0.18$,", Oh.loc[12, "observed_diff"], 0.18, 0.005)
Ms = rd("07_additional_analyses/M_ari_seed_sensitivity.csv")
Ms["w"] = Ms.p95 - Ms.p05
chk(
    "ARI seed range at most 0.05",
    "by at most 0.05 and keeps",
    float(Ms[~Ms.features.str.startswith("gain")].w.max()),
    0.05,
    0.005,
)
g12 = Ms[(Ms.region == "Nino1+2") & Ms.features.str.startswith("gain")].iloc[0]
chk("Nino1+2 gain seed range low 0.20", "between 0.20 and 0.24", g12.p05, 0.20, 0.005)
chk("Nino1+2 gain seed range high 0.24", "between 0.20 and 0.24", g12.p95, 0.24, 0.005)
chk(
    "El Nino D26 depth about 88 m (5 + swing)", "about 88 to 109~m", 5 + allp.loc["central_D26_swing"].estimate, 88, 0.5
)
chk("El Nino D24 depth about 109 m", "about 88 to 109~m", 5 + th_la + allp.loc["central_D24_swing"].estimate, 109, 0.5)
Jf = rd("07_additional_analyses/J_surface_below26_by_longitude.csv")
Jb = rd("07_additional_analyses/J_band_check.csv").set_index("band")
chk("Fig 5c central La Nina 80%", "(Figure~\\ref{fig:mechanism}c)", 100 * Jb.loc["central"].frac_LaNina, 80, 0.5)
chk("Fig 5c central El Nino 10%", "(Figure~\\ref{fig:mechanism}c)", 100 * Jb.loc["central"].frac_ElNino, 10, 0.5)
chk("Fig 5c El Nino maximum 0.53", "never exceeds 0.53", Jf.frac_ElNino.max(), 0.53, 0.005)


def lc(col, lev=0.5):
    x = Jf[col].values
    return [float(Jf.lon[j] + (lev - x[j]) / (x[j + 1] - x[j])) for j in np.where((x[:-1] < lev) & (x[1:] >= lev))[0]]


chk("La Nina crosses 0.5 at about 158 W", "from about 158$^\\circ$W eastward", 360 - lc("frac_LaNina")[0], 158, 1.0)
ce = lc("frac_ElNino")
chk("El Nino above 0.5 from about 110 W", "between about 110$^\\circ$W and 86$^\\circ$W", 360 - ce[0], 110, 1.0)
chk("El Nino back below 0.5 at about 86 W", "between about 110$^\\circ$W and 86$^\\circ$W", 360 - ce[1], 86, 1.0)
K = rd("07_additional_analyses/K_nino34_by_phase.csv").set_index("category")
for nm, v, tv in (
    ("La Nina DJF mean 26.25", K.loc["La Nina", "mean"], 26.25),
    ("La Nina min 25.35", K.loc["La Nina", "min"], 25.35),
    ("La Nina max 26.78", K.loc["La Nina", "max"], 26.78),
    ("El Nino mean 28.28", K.loc["El Nino", "mean"], 28.28),
    ("Neutral mean 27.22", K.loc["Neutral", "mean"], 27.22),
):
    chk(f"Nino 3.4 SST {nm}", "close to the Ni\\~no 3.4 SST of La Ni\\~na winters", v, tv, 0.005)
# ---- pooled monthly anomaly correlations with Nino 3.4 (Figure 4 and Section 3.1), shown to two decimals
_ts = pd.read_csv(f"{RESULTS}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "analysis", "02_ari_vs_oni"))
from run_circularity_check import load_sst as _lsst, REGIONS as _REG

_d = _ts.merge(_lsst(_REG["Nino3.4"]), on="time")
for _c in ("V1", "V2", "SST"):
    _d[_c + "a"] = _d[_c] - _d.groupby(_d.time.dt.month)[_c].transform("mean")
chk("pooled anomaly correlation V1 with Nino 3.4 = +0.78", "($r=+0.78$)", np.corrcoef(_d.SSTa, _d.V1a)[0, 1], 0.78, 0.005)
chk("pooled anomaly correlation V2 with Nino 3.4 = -0.75", "$r=-0.75$)", np.corrcoef(_d.SSTa, _d.V2a)[0, 1], -0.75, 0.005)

# ---- EN4 central-band check (Section 3.3), results/08_en4_check/en4_vs_godas.csv
_e = rd("08_en4_check/en4_vs_godas.csv").set_index("quantity")
_snip = "The central-band result is consistent with EN4"
for _nm, _q, _p, _tv, _tol in (
    ("EN4 central V2 swing -1.68", "central_V2_swing", "EN4", -1.68, 0.005),
    ("GODAS central V2 swing -1.67 (same code)", "central_V2_swing", "GODAS", -1.67, 0.005),
    ("EN4 central thickness La Nina 66 m", "central_thick_La", "EN4", 66, 0.5),
    ("EN4 central thickness El Nino 20 m", "central_thick_El", "EN4", 20, 0.5),
    ("EN4 central surface<26 La Nina 70%", "central_surfcool_frac_La", "EN4", 0.70, 0.005),
    ("EN4 central surface<26 El Nino 7%", "central_surfcool_frac_El", "EN4", 0.07, 0.005),
    ("EN4 box V2 outcropping La Nina 3.0", "box_V2out_La", "EN4", 3.0, 0.05),
    ("EN4 box V2 outcropping El Nino 0.9", "box_V2out_El", "EN4", 0.9, 0.05),
):
    chk(_nm, _snip, _e.loc[_q, _p], _tv, _tol)

# ---- 2 C class volumes (Table 1 and Section 3.1), results/01_volumes_composites/class_volumes_djf.csv
_cv = rd("01_volumes_composites/class_volumes_djf.csv").set_index("class_C")
_tab = {
    "20-22": (1.98, 1.86, 1.77, -0.22),
    "22-24": (2.88, 2.51, 2.02, -0.86),
    "24-26": (5.29, 4.50, 3.32, -1.96),
    "26-28": (5.21, 5.77, 5.46, 0.26),
    ">=28": (3.53, 5.47, 7.37, 3.84),
    "sum (>=20)": (18.89, 20.10, 19.94, 1.04),
}
for _cl, _vals in _tab.items():
    for _col, _tv in zip(("La Nina", "Neutral", "El Nino", "El Nino minus La Nina"), _vals):
        chk(f"class table {_cl} {_col}", "tab:classes", _cv.loc[_cl, _col], _tv, 0.005)
chk("text: >=28 C share of V1 gain +3.84", "($+3.84$ of $+4.10", _cv.loc[">=28", "El Nino minus La Nina"], 3.84, 0.005)
chk("text: V1 gain +4.10 = 26-28 + >=28", "($+3.84$ of $+4.10", _cv.loc["26-28", "El Nino minus La Nina"] + _cv.loc[">=28", "El Nino minus La Nina"], 4.10, 0.005)
chk("text: volume above 20 C rises +1.04", "rises by only $+1.04", _cv.loc["sum (>=20)", "El Nino minus La Nina"], 1.04, 0.005)

R = pd.DataFrame(checks)
R.to_csv(f"{HERE}/shared_value_check.csv", index=False)
print(R.status.value_counts().to_string())
print(
    R[R.status != "OK"][["check", "snippet_in_tex", "text_value", "supplement_value", "tol", "status"]].to_string(
        index=False
    )
)
