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
U = 10.0  # volumes in the text are in 10^6 km^3 = 10 x (10^14 m^3), the unit of the result CSVs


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
chk("east V2 net gain (gross-exchange sentence)", "in the east band, $+0.059", allp.loc["east_V2_swing"].estimate / U, 0.059, 0.0005)
# ---- Table 4 (main) vs G2 'all' (same frame) and vs Table S3 (complete seasons; stated tolerance)
T4 = {
    "west": (-0.062, -0.088, -22.9, -13.8, 26.6, 17.5),
    "central": (0.367, -0.167, 38.4, 82.9, 65.9, 21.4),
    "east": (0.107, 0.059, 39.9, 8.2, 2.9, 34.6),
}
for b, (v1, v2, d24, d26, tl, te) in T4.items():
    for nm, key, tv, tol, sc in (
        ("V1 swing", "V1_swing", v1, 0.0005, U),
        ("V2 swing", "V2_swing", v2, 0.0005, U),
        ("D24 swing", "D24_swing", d24, 0.05, 1),
        ("D26 swing", "D26_swing", d26, 0.05, 1),
        ("thickness La Nina", "thick_La", tl, 0.05, 1),
        ("thickness El Nino", "thick_El", te, 0.05, 1),
    ):
        chk(
            f"Table 4 {b} {nm} vs G2(all)",
            f"{b.capitalize()}" if False else "tab:bands",
            allp.loc[f"{b}_{key}"].estimate / sc,
            tv,
            tol,
        )
    s3 = {
        "V1 swing": (M.loc[(b.capitalize(), "V1_swing_m3")].estimate / 1e15, v1, 0.0035),
        "V2 swing": (M.loc[(b.capitalize(), "V2_swing_m3")].estimate / 1e15, v2, 0.0035),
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
    ("basin", "outcropping (surface < 26 C)", "dV", -0.233, "($-0.237$ of $-0.233$)"),
    ("basin", "outcropping (surface < 26 C)", "area_term", -0.237, "($-0.237$ of $-0.233$)"),
    ("basin", "below a warm surface (>= 26 C)", "dV", 0.037, "($+0.037$; interval"),
    ("basin", "total V2 (sum of both parts)", "dV", -0.196, "of the total $-0.196$"),
    ("basin", "total V2 (sum of both parts)", "area_term", -0.107, "the area term is $-0.107\\times10^{6}$"),
    ("basin", "total V2 (sum of both parts)", "thickness_term", -0.042, "the thickness term $-0.042$"),
    ("basin", "total V2 (sum of both parts)", "cross_term", -0.047, "the cross term $-0.047$"),
    ("central", "total V2 (sum of both parts)", "cross_term", -0.122, "$-0.122$ (73\\%) cross term"),
    ("east", "total V2 (sum of both parts)", "thickness_term", 0.097, "through thickness ($+0.097$)"),
):
    chk(f"decomposition {b} {p} {q}", snip, Ak(b, p, q).estimate / U, tv, 0.0005)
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
    ("V2 outcropping La Nina", O.loc["La Nina"].V2_out / U, 0.357),
    ("V2 outcropping El Nino", O.loc["El Nino"].V2_out / U, 0.123),
    ("V2 below warm La Nina", O.loc["La Nina"].V2_sub / U, 0.172),
    ("V2 below warm El Nino", O.loc["El Nino"].V2_sub / U, 0.209),
    ("surface<26 central La Nina", O.loc["La Nina"].frac_central_count, 0.80),
    ("surface<26 central El Nino", O.loc["El Nino"].frac_central_count, 0.10),
    ("surface<26 east La Nina", O.loc["La Nina"].frac_east_count, 0.84),
    ("surface<26 east El Nino", O.loc["El Nino"].frac_east_count, 0.49),
):
    chk(f"Table 5 {nm}", "tab:outcrop", v, tv, 0.0005 if "V2" in nm else 0.005)
chk("abstract V2 outcropping La Nina (0.36)", "falls from 0.36 to $0.12", O.loc["La Nina"].V2_out / U, 0.36, 0.005)
chk("abstract V2 outcropping El Nino (0.12)", "falls from 0.36 to $0.12", O.loc["El Nino"].V2_out / U, 0.12, 0.005)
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
    "except for $V_1$ in Ni\\~no 3 in February",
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
        "All 24 cases have the expected sign in every one of 50 initializations",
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
    "the 43 complete seasons (14 El Ni\\~no, 13 Neutral, 16 La Ni\\~na)",
    PC.loc[("all", "El Nino")].complete_DJF,
    14,
    0,
)
_s43 = "the 43 complete seasons (14 El Ni\\~no, 13 Neutral, 16 La Ni\\~na)"
chk("complete Neutral seasons = 13", _s43, PC.loc[("all", "Neutral")].complete_DJF, 13, 0)
chk("complete La Nina seasons = 16", _s43, PC.loc[("all", "La Nina")].complete_DJF, 16, 0)
chk("complete seasons total = 43", _s43, sum(PC.loc[("all", k)].complete_DJF for k in ("El Nino", "Neutral", "La Nina")), 43, 0)
# ---- Section 3.3 period results vs G2
for per, key, tv, tol in (
    ("1980-1999", "central_thick_change", -38, 0.5),
    ("2000-2023", "central_thick_change", -45, 0.5),
    ("1980-1999", "central_D26_swing", 84, 0.5),
    ("2000-2023", "central_D26_swing", 80, 0.5),
    ("1980-1999", "central_D24_swing", 46, 0.5),
    ("2000-2023", "central_D24_swing", 36, 0.5),
    ("1980-1999", "central_V2_swing", -0.179, 0.0005),
    ("2000-2023", "central_V2_swing", -0.156, 0.0005),
    ("1980-1999", "central_V2out_swing", -0.219, 0.0005),
    ("2000-2023", "central_V2out_swing", -0.195, 0.0005),
    ("1980-1999", "central_V2sub_swing", 0.040, 0.0005),
    ("2000-2023", "central_V2sub_swing", 0.038, 0.0005),
    ("1980-1999", "central_surfcool_frac_La", 0.85, 0.005),
    ("2000-2023", "central_surfcool_frac_La", 0.78, 0.005),
    ("1980-1999", "central_surfcool_frac_El", 0.07, 0.005),
    ("2000-2023", "central_surfcool_frac_El", 0.12, 0.005),
):
    chk(
        f"period {per} {key}",
        "The result is not specific to one part of the record",
        G2[(G2.period == per) & (G2.quantity == key)].estimate.iloc[0] / (U if "V2" in key else 1),
        tv,
        tol,
    )
# ---- Section 3.5 lead-lag
EL = rd("07_additional_analyses/E_lag_correlations.csv").set_index("series")
EB = rd("07_additional_analyses/E_block_bootstrap_differences.csv")
E1 = EB[EB.lags == "own best lag"]
for s, tv in (("V24_box150", 0.71), ("V20_box150", 0.66), ("V24_box120", 0.54), ("V20_box120", 0.52)):
    _snip = {"V24_box150": "0.71 for $24^\\circ$C and 150$^\\circ$E", "V20_box150": "0.66 for $20^\\circ$C and 150$^\\circ$E",
             "V24_box120": "0.54 for $24^\\circ$C and 120$^\\circ$E", "V20_box120": "0.52 for $20^\\circ$C and 120$^\\circ$E"}[s]
    chk(f"best lead r {s}", _snip, EL.loc[s].r_best, tv, 0.005)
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
    "The warm layer correlates most strongly, peaking at a 1-month lead (0.82)",
    V1.loc[V1.r.abs().idxmax()].r,
    0.82,
    0.005,
)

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
    "In El Ni\\~no it is $0.098^\\circ$C~m$^{-1}$",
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
chk(
    "El Nino D26 depth about 88 m (5 + swing)", "about 88 to 109~m", 5 + allp.loc["central_D26_swing"].estimate, 88, 0.5
)
chk("El Nino D24 depth about 109 m", "about 88 to 109~m", 5 + th_la + allp.loc["central_D24_swing"].estimate, 109, 0.5)
Jf = rd("07_additional_analyses/J_surface_below26_by_longitude.csv")
Jb = rd("07_additional_analyses/J_band_check.csv").set_index("band")
_s = "falls from 80\\% in La Ni\\~na to 10\\% in El Ni\\~no. In La Ni\\~na more than half"
chk("central surface<26 La Nina 80% (by longitude)", _s, 100 * Jb.loc["central"].frac_LaNina, 80, 0.5)
chk("central surface<26 El Nino 10% (by longitude)", _s, 100 * Jb.loc["central"].frac_ElNino, 10, 0.5)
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
    ("EN4 central V2 swing -0.168", "central_V2_swing", "EN4", -0.168, 0.0005),
    ("GODAS central V2 swing -0.167 (same code)", "central_V2_swing", "GODAS", -0.167, 0.0005),
    ("EN4 central thickness La Nina 66 m", "central_thick_La", "EN4", 66, 0.5),
    ("EN4 central thickness El Nino 20 m", "central_thick_El", "EN4", 20, 0.5),
    ("EN4 central surface<26 La Nina 70%", "central_surfcool_frac_La", "EN4", 0.70, 0.005),
    ("EN4 central surface<26 El Nino 7%", "central_surfcool_frac_El", "EN4", 0.07, 0.005),
    ("EN4 box V2 outcropping La Nina 0.30", "box_V2out_La", "EN4", 0.30, 0.005),
    ("EN4 box V2 outcropping El Nino 0.09", "box_V2out_El", "EN4", 0.09, 0.005),
):
    chk(_nm, _snip, _e.loc[_q, _p] / (U if "V2" in _q else 1), _tv, _tol)

# ---- 2 C class volumes (Table 1 and Section 3.1), results/01_volumes_composites/class_volumes_djf.csv
_cv = rd("01_volumes_composites/class_volumes_djf.csv").set_index("class_C")
_tab = {
    "20-22": (0.198, 0.186, 0.177, -0.022),
    "22-24": (0.288, 0.251, 0.202, -0.086),
    "24-26": (0.529, 0.450, 0.332, -0.196),
    "26-28": (0.521, 0.577, 0.546, 0.026),
    ">=28": (0.353, 0.547, 0.737, 0.384),
    "sum (>=20)": (1.889, 2.010, 1.994, 0.104),
}
_cv = _cv / U
for _cl, _vals in _tab.items():
    for _col, _tv in zip(("La Nina", "Neutral", "El Nino", "El Nino minus La Nina"), _vals):
        chk(f"class table {_cl} {_col}", "tab:classes", _cv.loc[_cl, _col], _tv, 0.0005)
chk("text: >=28 C share of V1 gain +0.384", "($+0.384$ of $+0.409", _cv.loc[">=28", "El Nino minus La Nina"], 0.384, 0.0005)
chk("text: V1 gain +0.409 = 26-28 + >=28", "($+0.384$ of $+0.409", _cv.loc["26-28", "El Nino minus La Nina"] + _cv.loc[">=28", "El Nino minus La Nina"], 0.409, 0.0005)
chk("text: 26-28 C change +0.026", "26--28$^\\circ$C ($+0.026$)", _cv.loc["26-28", "El Nino minus La Nina"], 0.026, 0.0005)
chk("text: 22-24 C change -0.086", "$-0.086$ at 22--24", _cv.loc["22-24", "El Nino minus La Nina"], -0.086, 0.0005)
chk("text: 20-22 C change -0.022", "$-0.022$ at 20--22", _cv.loc["20-22", "El Nino minus La Nina"], -0.022, 0.0005)
chk("text: volume above 20 C rises +0.104", "rises by only $+0.104", _cv.loc["sum (>=20)", "El Nino minus La Nina"], 0.104, 0.0005)

# ---- headline volume swings (abstract, Section 3.1, conclusion), complete seasons as in Figure 3
for _nm, _cl, _tv, _snip in (
    ("V1 gain 0.41", ["26-28", ">=28"], 0.41, "gains $0.41\\times10^{6}$"),
    ("V2 loss 0.20", ["24-26"], -0.20, "loses $0.20\\times10^{6}$"),
    ("V_total change +0.21", ["24-26", "26-28", ">=28"], 0.21, "changes by only $+0.21\\times10^{6}$"),
):
    chk(f"headline {_nm}", _snip, sum(_cv.loc[c, "El Nino minus La Nina"] for c in _cl), _tv, 0.005)

# ---- Figure 6 and the central-band sentence of Section 3.3 (Q_v2_band_split.csv, 10^6 km^3)
_Q = rd("07_additional_analyses/Q_v2_band_split.csv").set_index("band")
_s = "In the central band 85\\% of the La Ni\\~na cooler-layer volume reaches the surface"
for _nm, _v, _tv, _tol in (
    ("central share at surface La Nina 85%", 100 * _Q.loc["central", "surface_share_LaNina"], 85, 0.5),
    ("central share at surface El Nino 30%", 100 * _Q.loc["central", "surface_share_ElNino"], 30, 0.5),
    ("central V2 surface La Nina 0.239", _Q.loc["central", "surface_LaNina"], 0.239, 0.0005),
    ("central V2 total La Nina 0.280", _Q.loc["central", "total_LaNina"], 0.280, 0.0005),
    ("central V2 surface El Nino 0.034", _Q.loc["central", "surface_ElNino"], 0.034, 0.0005),
    ("central V2 total El Nino 0.113", _Q.loc["central", "total_ElNino"], 0.113, 0.0005),
    ("central surface part change -0.205", _Q.loc["central", "surface_change"], -0.205, 0.0005),
    ("central below-warm change +0.038", _Q.loc["central", "below_warm_change"], 0.038, 0.0005),
    ("Q box surface La Nina = Table 4 0.357", _Q.loc["box", "surface_LaNina"], 0.357, 0.0005),
    ("Q box below-warm El Nino = Table 4 0.209", _Q.loc["box", "below_warm_ElNino"], 0.209, 0.0005),
    ("Q central total change = Table 3 -0.167", _Q.loc["central", "total_change"], -0.167, 0.0005),
):
    chk(_nm, _s, _v, _tv, _tol)

# ---- Section 2.1: why the box starts at 150E (analysis_S_western_edge.py)
_SF = rd("07_additional_analyses/S_far_west_properties.csv").set_index(rd("07_additional_analyses/S_far_west_properties.csv").columns[0]).value.astype(float)
_SW = rd("07_additional_analyses/S_western_edge_sweep.csv").set_index("western_edge_E")
_s = "The western edge is 150$^\\circ$E rather than the 120$^\\circ$E"
chk("land share of 120-150E section 15%", _s, 100 * _SF["land_share_120_150"], 15, 0.5)
chk("easternmost land column ~146E (cell centre 145.5)", _s, _SF["easternmost_land_column_west_of_180E"], 145.5, 0.6)
chk("no land in 150E-85W", _s, _SF["land_share_150E_80W_excluding_coast"], 0, 0.0005)
chk("surface<26 share far west 0.4%", _s, 100 * _SF["surface_below26_share_120_150"], 0.4, 0.05)
chk("surface<26 share central band 30%", _s, 100 * _SF["surface_below26_share_central"], 30, 0.5)
chk("far-west V1 r with Nino 3.4 -0.74", _s, _SF["r_farwest_V1_with_Nino34"], -0.74, 0.005)
chk("V2 change over edges: max -0.19", _s, _SW.V2_change.max(), -0.19, 0.005)
chk("V2 change over edges: min -0.21", _s, _SW.V2_change.min(), -0.21, 0.005)
chk("all edges: 12/12 V1 positive", _s, int(_SW.cases_r_SST_V1_positive.min()), 12, 0)
chk("all edges: 12/12 V2 negative", _s, int(_SW.cases_r_SST_V2_negative.min()), 12, 0)
chk("V1 gain at 120E 0.28", _s, _SW.loc[120, "V1_change"], 0.28, 0.005)
chk("V1 gain at 170E 0.52", _s, _SW.loc[170, "V1_change"], 0.52, 0.005)
chk("150E edge reproduces V1 gain 0.409", _s, _SW.loc[150, "V1_change"], 0.409, 0.0005)

# ---- Section 3.4 hindcast (T_hindcast.csv)
_H = rd("07_additional_analyses/T_hindcast.csv").set_index(["predictor_month", "added"])
_s = "so we also run a hindcast, a forecast of past winters that uses only what was known at the time of the forecast"
chk("persistence from September 0.82", _s, _H.loc[(9, "persistence"), "skill"], 0.82, 0.005)
chk("persistence from Sep-Nov >= 0.82", _s, float(min(_H.loc[(m, "persistence"), "skill"] for m in (9, 10, 11)) >= 0.815), 1, 0)
chk("no volume adds detectable skill from Sep-Nov", _s, int(max(_H.loc[(m, k), "gain_ci_lo"] for m in (9, 10, 11) for k in ("V1", "V2", "sum", "WWV", "split")) <= 0), 1, 0)
for _k, _v, _tv in (("persistence", "skill", 0.23), ("sum", "skill", 0.60), ("sum", "gain_over_persistence", 0.37), ("sum", "gain_ci_lo", 0.16),
                    ("sum", "gain_ci_hi", 0.62), ("WWV", "skill", 0.55), ("V1", "skill", 0.59), ("V2", "skill", 0.29),
                    ("V2", "gain_over_persistence", 0.06), ("V2", "gain_ci_lo", -0.08), ("V2", "gain_ci_hi", 0.20)):
    chk(f"hindcast from May {_k} {_v}", _s, _H.loc[(5, _k), _v], _tv, 0.005)

# ---- Section 3.5 and Figure 8: what the split adds (analysis_T_split_adds.py)
_K = rd("07_additional_analyses/T_kmeans_by_lead.csv").set_index(["feature", "lead_months"])
_KP = rd("07_additional_analyses/T_kmeans_paired.csv").set_index("comparison")
_s = "First, K-means on one volume alone, without SST"
for _nm, _v, _tv in (
    ("V1 lead 0 ARI 0.40", _K.loc[("V1", 0), "ARI"], 0.40),
    ("V2 lead 0 ARI 0.37", _K.loc[("V2", 0), "ARI"], 0.37),
    ("sum lead 0 ARI 0.16", _K.loc[("sum", 0), "ARI"], 0.16),
    ("WWV lead 0 ARI 0.11", _K.loc[("WWV", 0), "ARI"], 0.11),
    ("V1-sum lead 0 +0.25", _KP.loc["V1 (lead 0) minus sum (lead 0)", "difference"], 0.25),
    ("  lower +0.08", _KP.loc["V1 (lead 0) minus sum (lead 0)", "ci_lo"], 0.08),
    ("  upper +0.33", _KP.loc["V1 (lead 0) minus sum (lead 0)", "ci_hi"], 0.33),
    ("V2-sum lead 0 +0.21", _KP.loc["V2 (lead 0) minus sum (lead 0)", "difference"], 0.21),
    ("  lower +0.01", _KP.loc["V2 (lead 0) minus sum (lead 0)", "ci_lo"], 0.01),
    ("  upper +0.35", _KP.loc["V2 (lead 0) minus sum (lead 0)", "ci_hi"], 0.35),
    ("sum best ARI 0.34", _K.loc["sum"].ARI.max(), 0.34),
    ("WWV best ARI 0.29", _K.loc["WWV"].ARI.max(), 0.29),
    ("two layers together lead 0 ARI 0.44", _K.loc[("split", 0), "ARI"], 0.44),
    ("together-V1 +0.03", _KP.loc["split (lead 0) minus V1 (lead 0)", "difference"], 0.03),
    ("  lower -0.08", _KP.loc["split (lead 0) minus V1 (lead 0)", "ci_lo"], -0.08),
    ("  upper +0.25", _KP.loc["split (lead 0) minus V1 (lead 0)", "ci_hi"], 0.25),
    ("together-V2 +0.07", _KP.loc["split (lead 0) minus V2 (lead 0)", "difference"], 0.07),
    ("  lower -0.05", _KP.loc["split (lead 0) minus V2 (lead 0)", "ci_lo"], -0.05),
    ("  upper +0.26", _KP.loc["split (lead 0) minus V2 (lead 0)", "ci_hi"], 0.26),
):
    chk(_nm, _s, _v, _tv, 0.005)
chk("sum best lead 3", _s, int(_K.loc["sum"].ARI.idxmax()), 3, 0)
chk("WWV best lead 3", _s, int(_K.loc["WWV"].ARI.idxmax()), 3, 0)
chk("V2 ARI falls with lead", _s, int(_K.loc["V2"].ARI.is_monotonic_decreasing or (_K.loc["V2"].ARI.diff().iloc[1:5] < 0).all()), 1, 0)
chk("V1 ARI >= 0.37 at leads 0-2", "stays at 0.37 or more for two months", float(_K.loc["V1"].ARI.iloc[:3].min()), 0.375, 0.005)
chk("V1 and V2 lead-0 intervals vs sum exclude zero", _s,
    int(_KP.loc["V1 (lead 0) minus sum (lead 0)", "ci_lo"] > 0 and _KP.loc["V2 (lead 0) minus sum (lead 0)", "ci_lo"] > 0), 1, 0)
chk("together vs either layer: intervals include zero", _s,
    int(_KP.loc["split (lead 0) minus V1 (lead 0)", "ci_lo"] < 0 < _KP.loc["split (lead 0) minus V1 (lead 0)", "ci_hi"]
        and _KP.loc["split (lead 0) minus V2 (lead 0)", "ci_lo"] < 0 < _KP.loc["split (lead 0) minus V2 (lead 0)", "ci_hi"]), 1, 0)
_LB = rd("07_additional_analyses/T_leadlag_bootstrap.csv")
_LB = _LB.set_index(_LB.columns[0]).value.astype(float)
_LL = rd("07_additional_analyses/T_leadlag.csv").set_index(["series", "lag_months"]).r
_s = "Second, the layers and the sum differ in timing"
for _nm, _v, _tv, _tol in (
    ("V1 r lag 0 0.78", _LL[("V1", 0)], 0.78, 0.005),
    ("V2 r lag 0 -0.75", _LL[("V2", 0)], -0.75, 0.005),
    ("V1 peak 0.82 at 1 month", _LL["V1"].max(), 0.82, 0.005),
    ("V1 peak lag 1", int(_LL["V1"].idxmax()), 1, 0),
    ("V2 largest magnitude at lag 0", int(_LL["V2"].abs().idxmax()), 0, 0),
    ("contrast r lag 0 0.87", _LB["contrast_best_r"], 0.87, 0.005),
    ("contrast best lag 0", _LB["contrast_best_lag"], 0, 0),
    ("  lower 0.83", _LB["contrast_r0_lo"], 0.83, 0.005),
    ("  upper 0.90", _LB["contrast_r0_hi"], 0.90, 0.005),
    ("contrast best at lag 0 in 99.8%", 100 * _LB["share_contrast_best_lag_0"], 99.8, 0.05),
    ("sum best r 0.71", _LB["sum_best_r"], 0.71, 0.005),
    ("sum best lag 3", _LB["sum_best_lag"], 3, 0),
    ("sum best lag 2-4 in 99.8%", 100 * _LB["share_sum_best_lag_2_to_4"], 99.8, 0.05),
    ("contrast minus sum at lag 0 +0.30", _LB["contrast_minus_sum_r0"], 0.30, 0.005),
    ("  lower +0.20", _LB["contrast_minus_sum_r0_lo"], 0.20, 0.005),
    ("  upper +0.42", _LB["contrast_minus_sum_r0_hi"], 0.42, 0.005),
):
    chk(_nm, _s, _v, _tv, _tol)
chk("abstract V1 r 0.78", "(correlations 0.78 and $-0.75$)", _LL[("V1", 0)], 0.78, 0.005)
chk("abstract V2 r -0.75", "(correlations 0.78 and $-0.75$)", _LL[("V2", 0)], -0.75, 0.005)
chk("Figure 4 caption V1 r +0.78", "is $+0.78$ for $V_1$ and $-0.75$ for $V_2$", _LL[("V1", 0)], 0.78, 0.005)
chk("Figure 4 caption V2 r -0.75", "is $+0.78$ for $V_1$ and $-0.75$ for $V_2$", _LL[("V2", 0)], -0.75, 0.005)
_ET = rd("07_additional_analyses/T_enso_type_skill.csv").set_index(["target", "predictor"])
_s = "Third, the cooler layer tracks the eastern-Pacific part of ENSO that the sum misses"
for _nm, _v, _tv in (
    ("NCT V2 0.69", _ET.loc[("NCT", "V2"), "skill"], 0.69),
    ("  lower 0.43", _ET.loc[("NCT", "V2"), "ci_lo"], 0.43),
    ("  upper 0.79", _ET.loc[("NCT", "V2"), "ci_hi"], 0.79),
    ("NCT V1 0.39", _ET.loc[("NCT", "V1"), "skill"], 0.39),
    ("NCT sum 0.11", _ET.loc[("NCT", "sum"), "skill"], 0.11),
    ("NCT WWV -0.06", _ET.loc[("NCT", "WWV"), "skill"], -0.06),
    ("NCT V2-sum +0.58", _ET.loc[("NCT", "V2"), "skill_this_minus_sum"], 0.58),
    ("  lower +0.28", _ET.loc[("NCT", "V2"), "sum_diff_ci_lo"], 0.28),
    ("  upper +0.77", _ET.loc[("NCT", "V2"), "sum_diff_ci_hi"], 0.77),
    ("NWP V1 0.57", _ET.loc[("NWP", "V1"), "skill"], 0.57),
    ("  lower 0.23", _ET.loc[("NWP", "V1"), "ci_lo"], 0.23),
    ("  upper 0.76", _ET.loc[("NWP", "V1"), "ci_hi"], 0.76),
    ("NWP V2 0.28", _ET.loc[("NWP", "V2"), "skill"], 0.28),
    ("NWP sum 0.49", _ET.loc[("NWP", "sum"), "skill"], 0.49),
    ("NWP V1-sum +0.08", _ET.loc[("NWP", "V1"), "skill_this_minus_sum"], 0.08),
    ("  lower -0.12", _ET.loc[("NWP", "V1"), "sum_diff_ci_lo"], -0.12),
    ("  upper +0.27", _ET.loc[("NWP", "V1"), "sum_diff_ci_hi"], 0.27),
    ("NCT both layers 0.67", _ET.loc[("NCT", "split"), "skill"], 0.67),
    ("NWP both layers 0.53", _ET.loc[("NWP", "split"), "skill"], 0.53),
    ("n seasons 43", _ET.loc[("NCT", "V2"), "n_seasons"], 43),
):
    chk(_nm, _s, _v, _tv, 0.005)
chk("warm-pool: V1 minus sum interval includes zero (sum captures it about as well)", _s,
    int(_ET.loc[("NWP", "V1"), "sum_diff_ci_lo"] < 0 < _ET.loc[("NWP", "V1"), "sum_diff_ci_hi"]), 1, 0)
chk("both layers not above the better single layer (NCT vs V2, NWP vs V1)", _s,
    int(_ET.loc[("NCT", "V2"), "skill_split_minus_this"] <= 0.005 and _ET.loc[("NWP", "V1"), "skill_split_minus_this"] <= 0.005), 1, 0)

# ---- V1 carries the precursor (Sections 3.4 and 3.5)
_s = "peaking at a 1-month lead (0.82) and still at 0.78 three months ahead"
chk("Sec 3.4: V1 peak 0.82", _s, _LL["V1"].max(), 0.82, 0.005)
chk("Sec 3.4: V1 peak at 1 month", _s, int(_LL["V1"].idxmax()), 1, 0)
chk("Sec 3.4: V1 at 3 months 0.78", _s, _LL[("V1", 3)], 0.78, 0.005)
_s = "in the hindcast adds as much skill to persistence as the sum"
chk("May hindcast gain V1 vs sum within 0.02", _s, float(abs(_H.loc[(5, "V1"), "gain_over_persistence"] - _H.loc[(5, "sum"), "gain_over_persistence"]) <= 0.02), 1, 0)
chk("V1 at 3 months 0.78 (Sec 3.5)", _s, _LL[("V1", 3)], 0.78, 0.005)

# ---- Section 3.5 explanations (T_kmeans_ceiling_by_lead.csv; analysis_U_v2_mechanism.py)
_KC = rd("07_additional_analyses/T_kmeans_ceiling_by_lead.csv").set_index(["feature", "lead_months"])
_s = "The decline with lead reflects a loss of information rather than a limitation of the clustering"
chk("V2 best cut lead 0 0.57", _s, _KC.loc[("V2", 0), "ARI_best_cut"], 0.57, 0.005)
chk("V2 best cut lead 3 0.23", _s, _KC.loc[("V2", 3), "ARI_best_cut"], 0.23, 0.005)
chk("K-means below the best cut at every lead (all volumes)", _s, int((_KC.ARI_kmeans < _KC.ARI_best_cut).all()), 1, 0)
chk("best cut declines with lead for V1 and V2 (leads 0-5)", _s,
    int(all((_KC.loc[f].ARI_best_cut.iloc[:6].diff().iloc[1:] < 0.005).all() for f in ("V1", "V2"))), 1, 0)
_UI = rd("07_additional_analyses/U_identity.csv").set_index("lag_months")
_s = "It carries little lead information because it is the difference of two volumes"
chk("V1 r at 3 months 0.78", _s, _UI.loc[3, "r_V1"], 0.78, 0.005)
chk("sum r at 3 months 0.71", _s, _UI.loc[3, "r_sum"], 0.71, 0.005)
chk("identity reproduces V2 lag correlations within 0.01", _s, float((_UI.r_V2 - _UI.r_V2_from_identity).abs().max() < 0.01), 1, 0)
_UE = rd("07_additional_analyses/U_enso_type.csv").set_index(["target", "predictors"])
_s = "adding $V_1$ or $V_2$ to Ni\\~no 3.4 SST does not detectably improve"
chk("V1 or V2 added to Nino 3.4 SST: all four gain intervals include zero", _s,
    int(all(_UE.loc[(t, p), "gain_ci_lo"] <= 0 <= _UE.loc[(t, p), "gain_ci_hi"]
            for t in ("NCT", "NWP") for p in ("Nino3.4 SST + V1", "Nino3.4 SST + V2"))), 1, 0)

# ---- Section 3.5: the cold-tongue signal is the outcrop area; EN4 repeat (analysis_V_surface_fraction.py)
_VE = rd("07_additional_analyses/V_enso_type.csv")
_VR = rd("07_additional_analyses/V_relations.csv")
def _v(data, tgt, kind, what, col="value"):
    q = _VE[(_VE.data == data) & (_VE.target == tgt) & (_VE.kind == kind) & (_VE.what == what)]
    assert len(q) == 1, (data, tgt, kind, what)
    return q.iloc[0][col]
_s = "The cold-tongue signal of $V_2$ is essentially the area of outcropping water"
for _nm, _val, _tv in (
    ("DJF r(surface fraction, V2) 0.95", _VR[(_VR.scale == "DJF") & (_VR.x == "cool26_box") & (_VR.y == "V2a")].r.iloc[0], 0.95),
    ("surface fraction NCT skill 0.76", _v("GODAS", "NCT", "single", "cool26_box"), 0.76),
    ("  lower 0.57", _v("GODAS", "NCT", "single", "cool26_box", "ci_lo"), 0.57),
    ("  upper 0.81", _v("GODAS", "NCT", "single", "cool26_box", "ci_hi"), 0.81),
    ("fraction minus V2 +0.07", _v("GODAS", "NCT", "difference", "cool26_box minus V2"), 0.07),
    ("  lower -0.02", _v("GODAS", "NCT", "difference", "cool26_box minus V2", "ci_lo"), -0.02),
    ("  upper +0.21", _v("GODAS", "NCT", "difference", "cool26_box minus V2", "ci_hi"), 0.21),
    ("V2 added to fraction -0.02", _v("GODAS", "NCT", "added", "V2 added to cool26_box"), -0.02),
    ("V2 NCT skill in this run equals Figure 8c (0.69)", _v("GODAS", "NCT", "single", "V2"), 0.69),
):
    chk(_nm, _s, _val, _tv, 0.005)
chk("V2 added to fraction: interval does not exceed zero", _s, int(_v("GODAS", "NCT", "added", "V2 added to cool26_box", "ci_hi") <= 0.0049), 1, 0)
_s = "In EN4, $V_2$ again tracks the cold-tongue index far better than the sum"
for _nm, _val, _tv in (
    ("EN4 V2 NCT 0.59", _v("EN4", "NCT", "single", "V2"), 0.59),
    ("  lower 0.35", _v("EN4", "NCT", "single", "V2", "ci_lo"), 0.35),
    ("  upper 0.70", _v("EN4", "NCT", "single", "V2", "ci_hi"), 0.70),
    ("EN4 sum NCT 0.06", _v("EN4", "NCT", "single", "sum"), 0.06),
    ("EN4 V2 minus sum +0.53", _v("EN4", "NCT", "difference", "V2 minus sum"), 0.53),
    ("  lower +0.30", _v("EN4", "NCT", "difference", "V2 minus sum", "ci_lo"), 0.30),
    ("  upper +0.72", _v("EN4", "NCT", "difference", "V2 minus sum", "ci_hi"), 0.72),
):
    chk(_nm, _s, _val, _tv, 0.005)
chk("Methods: EN4 cold-tongue regression uses the same 43 seasons", "with the same 43 seasons, leave-one-season-out cross-validation and 4000 season resamples",
    int(_VE[_VE.data == "EN4"].n_seasons.unique().tolist() == [43]), 1, 0)

# ---- Section 3.5, comparison with SST (C2, CD, circularity, P_lagged_v2)
_s = "None of these volumes replaces SST, which defines the ONI"
_S0 = rd("02_ari_vs_oni/circularity_results.csv")
_C2 = rd("07_additional_analyses/C2_own_region_ari_gain.csv")
_c2 = _C2[(_C2.comparison == "(Nino 1+2 SST, V1) minus (Nino 1+2 SST)") & (_C2.month == "DJF mean") & (_C2.scheme == "per-month")].iloc[0]
_CD = rd("07_additional_analyses/CD_ari_paired_bootstrap.csv")
_cd = _CD[(_CD.comparison == "(1+2, 3.4, V1) minus (1+2, 3.4)") & (_CD.month == "DJF mean") & (_CD.scheme == "per-month")].iloc[0]
_P1 = rd("07_additional_analyses/P_lagged_v1_ari.csv")
_P2 = rd("07_additional_analyses/P_lagged_v2_ari.csv")
_p2 = _P2[(_P2.lead_months == 0) & (_P2.region == "Nino1+2")].iloc[0]
for _nm, _v, _tv in (
    ("Nino3.4 SST-only K-means ARI 0.63", _S0[(_S0.region == "Nino3.4") & _S0.feature_set.str.contains("SST only")].ARI.mean(), 0.63),
    ("Nino3.4 SST skill for NCT 0.66", _ET.loc[("NCT", "Nino3.4 SST"), "skill"], 0.66),
    ("V2 skill for NCT comparable 0.69", _ET.loc[("NCT", "V2"), "skill"], 0.69),
    ("V1 gain Nino1+2 +0.22", _c2["diff"], 0.22), ("  lower +0.08", _c2.ci_lo, 0.08), ("  upper +0.42", _c2.ci_hi, 0.42),
    ("V2 gain Nino1+2 +0.19", _p2["gain"], 0.19), ("  lower +0.06", _p2.ci_lo, 0.06), ("  upper +0.32", _p2.ci_hi, 0.32),
    ("V1 with Nino3.4 +0.04", _cd["diff"], 0.04), ("  lower -0.05", _cd.ci_lo, -0.05), ("  upper +0.27", _cd.ci_hi, 0.27),
    ("V2 with Nino3.4 -0.01", _p2.gain_with_N34, -0.01), ("  lower -0.08", _p2.ci_lo_with_N34, -0.08), ("  upper +0.15", _p2.ci_hi_with_N34, 0.15),
):
    chk(_nm, _s, _v, _tv, 0.005)
_g = pd.concat([_P1, _P2])
_g = _g[_g.region.isin(["Nino3.4", "Nino4"])]
chk("no detectable gain for Nino3.4/Nino4 at any lead 0-6 (either layer)", "gives no detectable gain for Ni\\~no 3.4 or Ni\\~no 4 either", int((_g.ci_lo < 0).all()), 1, 0)
_own = pd.concat([_C2[(_C2.month == "DJF mean") & (_C2.scheme == "per-month")].assign(lo=lambda x: x.ci_lo), _P2[_P2.lead_months == 0].assign(lo=lambda x: x.ci_lo)])
chk("only Nino1+2 gains exclude zero (same month, either layer)", _s, int(set(_C2[(_C2.month == "DJF mean") & (_C2.scheme == "per-month") & (_C2.ci_lo > 0)].comparison.str.contains("1\\+2")) == {True}
    and set(_P2[(_P2.lead_months == 0) & (_P2.ci_lo > 0)].region) == {"Nino1+2"}), 1, 0)

# ---- Section 2.5 (LIM methods) and the end of Section 3.5 (LIM results): analysis/09_lim/wwv_lim.py, results/09_lim
_LE = rd("09_lim/lim_eigen_summary.csv")
_lb = _LE[(_LE.variant == "detrended") & (_LE.model == "B") & (_LE.enso_mode.astype(str) == "True")].iloc[0]
_LC = rd("09_lim/lim_stage2_comparison.csv").set_index("run")
_s = "with $\\tau_0=3$ months, and obtain 95\\% intervals from a year-block bootstrap (2000 resamples; Section~\\ref{sec:adds})"
chk("LIM tau0 = 3 months", _s, _lb.tau0, 3, 0)
chk("LIM bootstrap 2000 resamples", _s, _lb.boot_n_used + _lb.boot_n_logm_complex, 2000, 0)
chk("LIM main run detrended", "to standardized, detrended monthly anomalies", int(_lb.variant == "detrended"), 1, 0)
_s = "In the LIM's ENSO mode, which has a period of about 3.4 years"
chk("LIM paragraph points to the method section", "A linear inverse model (Section~\\ref{sec:uncertainty})", int("\\label{sec:uncertainty}" in TEX), 1, 0)
chk("LIM ENSO period about 3.4 yr", _s, _lb.period_months / 12, 3.4, 0.05)
chk("LIM ENSO mode oscillatory in every resample", _s, _lb.boot_frac_oscillatory, 1, 0)
chk("LIM V1 leads N34 by about five months", "the warm layer leads Ni\\~no 3.4 by about five months", _lb.V1_lead_months, 5, 0.5)
chk("LIM V2 nearly anti-phase", "the cooler layer varies nearly in anti-phase", int(bool(_lb.V2_antiphase) and abs(abs(_lb.V2_phase_deg) - 180) < 20), 1, 0)
_s = "with opposite signs in every resample where the fit is valid (1891 of 2000)"
chk("LIM V1/V2 opposite in every valid resample", _s, _lb.boot_frac_V1_V2_opposite, 1, 0)
chk("LIM valid fits 1891", _s, _lb.boot_n_used, 1891, 0)
chk("LIM resamples 2000 (valid + logm not real)", _s, _lb.boot_n_used + _lb.boot_n_logm_complex, 2000, 0)
_s = "cancels 50\\% (41\\% to 68\\%) of the warm layer's same-month signal while keeping its lead"
chk("LIM cancellation 50%", _s, 100 * _lb.cancel_inphase, 50, 0.5)
chk("abstract: LIM cancels about half, lead kept", "adding the layers cancels about half of the warm layer's same-month signal while keeping its lead", int(0.45 <= _lb.cancel_inphase <= 0.55 and _lb.quad_ratio_lo > 0), 1, 0)
chk("LIM cancellation lower 41%", _s, 100 * _lb.cancel_inphase_lo, 41, 0.5)
chk("LIM cancellation upper 68%", _s, 100 * _lb.cancel_inphase_hi, 68, 0.5)
chk("LIM lead kept (quadrature not reduced, lower bound > 0)", _s, int(_lb.quad_ratio_lo > 0), 1, 0)
chk("LIM cancellation EN4 42%", "The cancellation holds in EN4 (42\\%)", 100 * _LC.loc["EN4 26 C", "cancel"], 42, 0.5)
_s = "boundaries of 25$^\\circ$C and 27$^\\circ$C (44\\% and 50\\%)"
chk("LIM cancellation 25 C 44%", _s, 100 * _LC.loc["GODAS 25 C", "cancel"], 44, 0.5)
chk("LIM cancellation 27 C 50%", _s, 100 * _LC.loc["GODAS 27 C", "cancel"], 50, 0.5)
_fd = _LC.loc["GODAS fixed depth 0-50 / 50-150 m"]
_s = "the mean temperatures of fixed-depth layers (0--50~m and 50--150~m) rise together with Ni\\~no 3.4 and do not cancel"
chk("LIM fixed depth: both layers load positively", _s, int(_fd.L1_inphase > 0 and _fd.L2_inphase > 0 and _fd.L1_lo > 0 and _fd.L2_lo > 0), 1, 0)
chk("LIM fixed depth: opposite signs in < 1% of resamples", _s, int(_fd.boot_frac_opposite < 0.01), 1, 0)
chk("LIM fixed depth: no cancellation (upper bound < 0)", _s, int(_fd.cancel_hi < 0), 1, 0)
chk("LIM fixed depth layers are 0-50 and 50-150 m", _s, int(_fd.layer1 == "T050" and _fd.layer2 == "T50150"), 1, 0)

R = pd.DataFrame(checks)
R.to_csv(f"{HERE}/shared_value_check.csv", index=False)
print(R.status.value_counts().to_string())
print(
    R[R.status != "OK"][["check", "snippet_in_tex", "text_value", "supplement_value", "tol", "status"]].to_string(
        index=False
    )
)
