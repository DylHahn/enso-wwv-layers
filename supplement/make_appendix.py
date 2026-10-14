"""Build the appendices of the paper (appendix_wwv.tex, ADSAA takes no supplementary files) from the current analysis outputs in results/.
Every table is generated from a CSV written by the analysis scripts; nothing is typed in by hand except captions and the two text sections,
whose numbers are also read from the CSVs.
Usage: python make_appendix.py   -> supplement/appendix_wwv.tex (also copied to ../../adsaa/ if that folder exists), \\input by wwv_adsaa.tex.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RA = f"{RESULTS}/07_additional_analyses"


def rd(p):
    return pd.read_csv(f"{RESULTS}/{p}")


def f(x, n=2, plus=False):
    s = f"{abs(x):.{n}f}"
    if round(x, n) == 0:
        return s if not plus else "0." + "0" * n
    return ("$-$" + s) if x < 0 else (("$+$" + s) if plus else s)


def iv(lo, hi, n=2, plus=False):
    return f"[{f(lo, n, plus)}, {f(hi, n, plus)}]"


def rngtxt(lo, hi, n=2):
    return f(lo, n) if abs(hi - lo) < 0.5 * 10 ** (-n) else f"[{f(lo, n)}, {f(hi, n)}]"


NI = {"Nino1+2": r"Ni\~no 1+2", "Nino3": r"Ni\~no 3", "Nino3.4": r"Ni\~no 3.4", "Nino4": r"Ni\~no 4"}
MON = {"December": "Dec", "January": "Jan", "February": "Feb"}
LAY = {"First": "First", "Second": "Second"}
blocks = {}
cur = []


def begin(key):
    global cur
    cur = blocks.setdefault(key, [])


def W(s):
    cur.append(s)


def table(caption, label, colspec, header, rows, small=True, long=False, resize=False):
    begin(label)
    W(r"\begin{table}[H]")
    W(r"\tbl{" + caption + r"\label{" + label + "}}{" + (r"\small " if small else ""))
    if resize:
        W(r"\resizebox{\linewidth}{!}{%")
    W(r"\begin{tabular}{" + colspec + "}\n\\toprule\n" + header + "\\\\\n\\colrule")
    for r in rows:
        W(r + "\\\\" if not r.startswith("\\midrule") else r.replace("\\midrule", "\\colrule"))
    W(r"\botrule" + "\n" + r"\end{tabular}" + ("}" if resize else "") + "}")
    W(r"\end{table}" + "\n")


def fig(path, caption, width=0.8, label=""):
    begin(label)
    W(
        r"\begin{figure}[H]"
        + "\n"
        + r"\centerline{\includegraphics[width="
        + f"{width}"
        + r"\linewidth]{"
        + path
        + "}}\n\\caption{"
        + caption
        + "}"
        + (r"\label{" + label + "}" if label else "")
        + "\n"
        + r"\end{figure}"
        + "\n"
    )


# ------------------------------------------------------------------ data used by text
F = rd("07_additional_analyses/F_svm_stability_normalised.csv")
LL = {s: rd(f"04_lead_lag/lagcorr_{s}.csv") for s in ("V1", "V2", "V_total24", "WWV_conventional")}
neff = np.concatenate([v.n_eff.values for v in LL.values()])
EL = rd("07_additional_analyses/E_lag_correlations.csv").set_index("series")
EB = rd("07_additional_analyses/E_block_bootstrap_differences.csv")
BP = rd("04_lead_lag/beat_persistence.csv")
WB = rd("05_robustness/western_boundary_sweep.csv")
WB = WB[WB.period == "full"]
head_row = EB[(EB.comparison == "V24_box150 - V20_box120") & (EB.lags == "own best lag")]


def ci(boot, blk, row=head_row):
    r = row[(row.bootstrap == boot) & (row.block_months == blk)].iloc[0]
    return r.ci_lo, r.ci_hi


v1best = LL["V1"].loc[LL["V1"].r.abs().idxmax()]
v2best = LL["V2"].loc[LL["V2"].r.abs().idxmax()]
w24 = WB[WB.series == "V24"].sort_values("west_boundary")
w20 = WB[WB.series == "V20"].sort_values("west_boundary")

begin("junk")
# ------------------------------------------------------------------ Text S1
_Ob = pd.read_csv(f"{RA}/O_lag_reselection_bootstrap.csv")
_Ob = _Ob[_Ob.comparison == "V24_box150 - V20_box120"]
_o12, _o24 = _Ob[_Ob.block_months == 12].iloc[0], _Ob[_Ob.block_months == 24].iloc[0]
_zi = pd.read_csv(f"{RESULTS}/04_lead_lag/interpolated_z20_lagcorr.csv")
_zi = _zi[_zi.lag == 5].set_index("method").r
_ci_old, _ci_new = _zi["level-centre"], _zi["interpolated Z20"]
begin("text_lead")
W(r"\section{Lead--lag comparison with conventional WWV}\label{app:lead}")
W(
    rf"""Volumes ($V_1$, $V_2$, $V_{{\text{{total}}}}=V_1+V_2$ for $T\geq24^\circ$C over 150$^\circ$E--80$^\circ$W, and a conventional WWV for $T\geq20^\circ$C over 120$^\circ$E--80$^\circ$W, computed with the same procedure) are converted to monthly anomalies from their 1980--2023 climatology and correlated with the Ni\~no 3.4 SST anomaly at lags of $-12$ to $+12$ months (positive lag: volume leads). Significance at 95\% uses an effective sample size that accounts for autocorrelation, which reduces the nominal $n\approx520$ to about {neff.min():.0f}--{neff.max():.0f}. Results: $V_{{\text{{total}}}}$ leads by {int(EL.loc['V24_box150','best_leading_lag'])} months ($r={EL.loc['V24_box150','r_best']:.3f}$); the conventional WWV (120$^\circ$E box, 20$^\circ$C) leads by {int(EL.loc['V20_box120','best_leading_lag'])} months ($r={EL.loc['V20_box120','r_best']:.3f}$); the difference is ${EB[(EB.comparison=='V24_box150 - V20_box120')&(EB.lags=='own best lag')].observed_diff.iloc[0]:+.3f}$. Its 95\% moving-block bootstrap interval (2000 resamples, the two series and Ni\~no 3.4 resampled together, each lagged pair kept intact) is ${ci('pair-intact',12)[0]:+.3f}$ to ${ci('pair-intact',12)[1]:+.3f}$ for 12-month blocks and ${ci('pair-intact',24)[0]:+.3f}$ to ${ci('pair-intact',24)[1]:+.3f}$ for 24-month blocks; if the lag is applied after resampling, so that pairs straddling a block seam mix two blocks, the intervals are ${ci('existing',12)[0]:+.3f}$ to ${ci('existing',12)[1]:+.3f}$ and ${ci('existing',24)[0]:+.3f}$ to ${ci('existing',24)[1]:+.3f}$ (Table~\ref{{tab:lead}}). Because the lag of each series was chosen from the same record, we also re-selected the best leading lag (1--12 months) inside every resample; the difference then has an interval of ${_o12.ci_lo:+.3f}$ to ${_o12.ci_hi:+.3f}$ (12-month blocks) and ${_o24.ci_lo:+.3f}$ to ${_o24.ci_hi:+.3f}$ (24-month blocks; Table~\ref{{tab:lead_reselect}}). Computing the conventional WWV from interpolated 20$^\circ$C isotherm depths instead of level-center classification changes its best lead correlation from {_ci_old:.3f} to {_ci_new:.3f} (best lag 5 months in both), so the lower value than in \citeA{{ClarkeZhang2019}} is not an artifact of the vertical classification. $V_1$ has the highest correlation ($r={v1best.r:.2f}$) at a lag of ${int(v1best.lag):+d}$ month and $V_2$ has its largest absolute correlation ($r={v2best.r:.2f}$) at a lag of ${int(v2best.lag):+d}$ months, that is, it lags Ni\~no 3.4. A regression of Ni\~no 3.4 at $t+\tau$ on Ni\~no 3.4 and volume at $t$ gives partial correlations of {BP.partial_corr_volume.min():.2f}--{BP.partial_corr_volume.max():.2f} for $\tau=3$, 6 and 9 months for the four box and threshold combinations. The raw lead correlation rises as the western edge of the box moves from 120$^\circ$E to 170$^\circ$E (from {w24.best_lead_r.iloc[0]:.2f} to {w24.best_lead_r.iloc[-1]:.2f} for $24^\circ$C and from {w20.best_lead_r.iloc[0]:.2f} to {w20.best_lead_r.iloc[-1]:.2f} for $20^\circ$C) and as the temperature threshold is raised, whereas the partial correlation peaks near 130--145$^\circ$E and falls with higher thresholds (Figure~\ref{{fig:A_sweeps}})."""
)
begin("junk")
W(
    r"""GODAS monthly potential temperature (NOAA PSL, 1980--2023) is read from the files \texttt{pottmp.<year>.nc}. The Ni\~no SST indices are the NOAA PSL files \texttt{nina1.data}, \texttt{nina3.data}, \texttt{nina34.data} and \texttt{nina4.data} (each carries the header ``ERSST V6'') and the ONI is the CPC file \texttt{oni.ascii.txt} (no version label in the file). Pinned copies of these files, with their retrieval date, are in \texttt{data/indices/}; every analysis reads these copies. Python 3.12 with numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, scikit-learn 1.9.1, xarray 2026.7.0 and matplotlib 3.11.1. Seasons are labeled by the year of their January. The record runs from January 1980 to December 2023, so the 1979/80 season has only January and February and the 2023/24 season only December (Table~\ref{tab:seasons})."""
)

# ------------------------------------------------------------------ Table S1
rows = []
for _, r in F.iterrows():
    rows.append(
        " & ".join(
            [
                NI[r.region],
                MON[r.month],
                r.layer,
                rngtxt(r.wS_min, r.wS_max, 3),
                rngtxt(r.wV_min, r.wV_max, 3),
                rngtxt(r.nV_min, r.nV_max),
                rngtxt(r.theta_min, r.theta_max, 0),
            ]
        )
    )
table(
    r"SVM boundary across 50 random K-means initializations for every region, month and layer, in standardized space: normal vector $(w_{\text{SST}},w_{\text{vol}})$, volume component of the unit normal $n_{\text{vol}}=w_{\text{vol}}/\|w\|$, and angle $\theta=\operatorname{atan2}(n_{\text{vol}},n_{\text{SST}})$ in degrees. A single value means no variation across initializations. The sign of $w_{\text{vol}}$ never changes.",
    "tab:svm_ranges",
    "llcccc c".replace(" ", ""),
    r"Region & Month & Layer & $w_{\text{SST}}$ & $w_{\text{vol}}$ & $n_{\text{vol}}$ & $\theta$ ($^\circ$)",
    rows,
)

# ------------------------------------------------------------------ Table S2
b = rd("02_ari_vs_oni/bootstrap_ci_results.csv")
rows = []
for _, r in b.iterrows():
    reg = NI.get(r.region, "All regions")
    rows.append(
        f"{reg} & {MON[r.month]} & {r.feature_set.replace('V1, V2 (no SST)', 'V1, V2 (no SST)')} & {f(r.point_ARI, 3)} & {iv(r.ci_lo, r.ci_hi, 3)}".replace(
            "V1", "$V_1$"
        ).replace(
            "V2", "$V_2$"
        )
    )
table(
    r"ARI of $K=3$ clustering against ONI labels with bootstrap 95\% intervals (1000 resamples of seasons), by region, month and feature set.",
    "tab:ari_ci",
    "lllcc",
    r"Region & Month & Features & ARI & 95\% interval",
    rows,
)

# ------------------------------------------------------------------ Table S3
M = rd("06_outcrop_and_signs/bootstrap_mechanism.csv")
names = {
    "D24_swing": r"24$^\circ$C depth swing (m)",
    "D26_swing": r"26$^\circ$C depth swing (m)",
    "thick_la": r"Thickness, La Ni\~na (m)",
    "thick_el": r"Thickness, El Ni\~no (m)",
    "thick_change": "Thickness change (m)",
}
rows = []
for _, r in M.iterrows():
    vol = r.stat.endswith("_m3")
    sc = 1e14 if vol else 1.0
    nm = names.get(r.stat) or (
        r.stat.replace("_swing_m3", "").replace("V1", "$V_1$").replace("V2", "$V_2$") + r" swing ($10^{14}$ m$^3$)"
    )
    n = 2 if vol else 1
    rows.append(f"{r.band} & {nm} & {f(r.estimate / sc, n)} {iv(r.ci_lo / sc, r.ci_hi / sc, n)}")
table(
    r"Mechanism diagnostics by longitude band with 95\% bootstrap intervals (2000 resamples of DJF seasons; 14 El Ni\~no and 16 La Ni\~na complete seasons). Swings are El Ni\~no minus La Ni\~na. Point estimates differ slightly from the main text (Tables 4 and 5), which averages all DJF months of the 45 labeled seasons (16 El Ni\~no seasons, two of them incomplete); the differences are at most about 0.5~m for depths and $0.03\times10^{14}$~m$^3$ for volumes.",
    "tab:mech_ci",
    "llc",
    r"Band & Quantity & Estimate [95\% interval]",
    rows,
)

# ------------------------------------------------------------------ Table S4
T = rd("06_outcrop_and_signs/threshold_sign_test.csv")
g = (
    T.groupby(["region", "upper_threshold", "layer"])
    .frac_seeds_wvol_positive.mean()
    .unstack(["upper_threshold", "layer"])
)
rows = []
for reg in NI:
    rows.append(
        NI[reg] + " & " + " & ".join(f(g.loc[reg, (th, L)], 2) for th in (24, 25, 26, 27, 28) for L in ("V1", "V2"))
    )
hdr = (
    r"& \multicolumn{2}{c}{$b=24$} & \multicolumn{2}{c}{$b=25$} & \multicolumn{2}{c}{$b=26$} & \multicolumn{2}{c}{$b=27$} & \multicolumn{2}{c}{$b=28$}\\"
    + "\nRegion & "
    + " & ".join(r"$V_1$ & $V_2$" for _ in range(5))
)
table(
    r"Fraction of K-means initializations (10) with $w_{\text{vol}}>0$, averaged over December--February, for layers redefined by upper boundary $b$: $V_1$ is $T\geq b$ and $V_2$ is $b-2\leq T<b$. The expected pattern is 1.00 for $V_1$ and 0.00 for $V_2$. The $b=26^\circ$C columns are the main-text layers.",
    "tab:thr",
    "lcccccccccc",
    hdr,
    rows,
)

# ------------------------------------------------------------------ Table S5
C = rd("06_outcrop_and_signs/within_month_correlations.csv")
rows = [
    f"{NI[r.region]} & {r.month} & {f(r['r(SST,V1)'])} & {f(r['r(SST,V2)'])} & {f(r['r(V1,V2)'])}"
    for _, r in C.iterrows()
]
table(
    r"Pearson correlations within each calendar month (44 years): Ni\~no SST with first-layer volume $V_1$, SST with second-layer volume $V_2$, and $V_1$ with $V_2$. Volumes are the same in every region.",
    "tab:corr",
    "llccc",
    r"Region & Month & $r$(SST, $V_1$) & $r$(SST, $V_2$) & $r$($V_1$, $V_2$)",
    rows,
)

# ------------------------------------------------------------------ Table S6
R6 = rd("06_outcrop_and_signs/review_sign_tests.csv")
G3 = rd("07_additional_analyses/G3_strongest_elnino_removed.csv")
rows = []
R6["ok"] = np.where(R6.layer == "V1", R6.frac_wvol_positive == 1, R6.frac_wvol_positive == 0)
for tname, g_ in R6.groupby("test", sort=False):
    for L, gl in g_.groupby("layer"):
        exc = (
            "; ".join(
                f"{NI[r.region]} {r.month} ({100 * (r.frac_wvol_positive if L == 'V1' else 1 - r.frac_wvol_positive):.0f}\\% expected sign)"
                for _, r in gl[~gl.ok].iterrows()
            )
            or "--"
        )
        rows.append(
            f"{tname.replace('El Nino', r'El Ni\~no') if False else tname.replace('without strong El Nino', r'Without strongest El Ni\~no years').replace('detrended', 'Linearly detrended')} (10 initializations) & {L.replace('V1', '$V_1$').replace('V2', '$V_2$')} & {int(gl.ok.sum())} of {len(gl)} & {exc}"
        )
rows.append(r"\midrule")
for vn, g_ in G3.groupby("variant", sort=False):
    for L, gl in g_.groupby("layer"):
        ok = gl.frac_expected_50seeds == 1
        exc = (
            "; ".join(
                f"{NI[r.region]} {r.month} ({100 * r.frac_expected_50seeds:.0f}\\%)" for _, r in gl[~ok].iterrows()
            )
            or "--"
        )
        rows.append(
            f"{vn.replace('El Nino', r'El Ni\~no')} (50 initializations) & {L.replace('V1', '$V_1$').replace('V2', '$V_2$')} & {int(ok.sum())} of {len(gl)} & {exc}"
        )
table(
    r"Sign test of $w_{\text{vol}}$ for the main-text layers (4 regions $\times$ 3 months = 12 cases per layer). A case counts as consistent when every initialization gives $w_{\text{vol}}>0$ for $V_1$ or $w_{\text{vol}}<0$ for $V_2$. Upper block: 10 initializations (strongest El Ni\~no years removed: 1982, 1997, 2015 and the following January and February). Lower block: 50 initializations, with (i) all years, (ii) without the strongest El Ni\~no seasons and (iii) additionally without the incomplete 2023/24 season.",
    "tab:sign",
    "llcl",
    r"Test & Layer & Consistent cases & Exceptions (share of initializations with expected sign)",
    rows,
    resize=True,
)

# ------------------------------------------------------------------ Table S7 seasons
PC = rd("07_additional_analyses/I_period_counts.csv")
PS = rd("07_additional_analyses/I_period_seasons.csv")
rows = []
cn = {"El Nino": r"El Ni\~no", "La Nina": r"La Ni\~na", "Neutral": "Neutral"}


def seas(lst):
    inc = set(PS[~PS.complete].jf_year)
    return " ".join(f"{int(y)}" + ("$^{*}$" if y in inc else "") for y in lst.split())


for _, r in PC.iterrows():
    rows.append(
        f"{r.half.replace('(+Dec 2023)', '(+Dec 2023)')} & {cn[r.category]} & {r.labelled} & {r.complete_DJF} & {r.December_table} / {r.January_table} & {seas(r.seasons)}"
    )
table(
    r"DJF seasons in each half of the period split (seasons labeled by the year of their January; the first half starts with the 1979/80 season, the second half ends with the December 2023 month of the 2023/24 season). Labelled: ONI-labeled seasons; complete: seasons with December, January and February all in the record; the next column gives the number of seasons available in the December table and in the January/February tables. $^{*}$ Incomplete season (1980: January and February only; 2024: December only), both El Ni\~no. All 45 seasons: 16 El Ni\~no, 16 La Ni\~na, 13 Neutral; 43 complete.",
    "tab:seasons",
    "llcccp{5.2cm}",
    r"Half & Phase & Labelled & Complete & Dec / Jan,Feb & Seasons",
    rows,
    resize=False,
)

# ------------------------------------------------------------------ Table S8 decomposition
A = rd("07_additional_analyses/A_decomposition.csv")
A2 = rd("07_additional_analyses/A2_symmetric_decomposition.csv")


def cell(df, band, part, q, n=2):
    r = df[(df.band == band) & (df.part == part) & (df.quantity == q)].iloc[0]
    return f"{f(r.estimate, n, True)} {iv(r.ci_lo, r.ci_hi, n, True)}"


PARTS = [
    ("outcropping (surface < 26 C)", "Outcropping"),
    ("below a warm surface (>= 26 C)", "Below warm surface"),
    ("total V2 (sum of both parts)", "Total"),
]
rows = []
for band in ("basin", "west", "central", "east"):
    for key, nm in PARTS:
        rows.append(
            f"{band.capitalize() if band != 'basin' else 'Box'} & {nm} & {cell(A, band, key, 'dV')} & {cell(A, band, key, 'area_term')} & {cell(A, band, key, 'thickness_term')} & {cell(A, band, key, 'cross_term')}"
        )
table(
    r"Area--thickness decomposition of the El Ni\~no minus La Ni\~na change in second-layer volume ($10^{14}$ m$^3$) with La Ni\~na as the reference state: $\Delta V=\Delta A\,h_{\text{La}}+A_{\text{La}}\,\Delta h+\Delta A\,\Delta h$ (area, thickness and cross terms), with 95\% bootstrap intervals (2000 resamples of seasons within phase; 16 El Ni\~no and 16 La Ni\~na labeled seasons).",
    "tab:decomp_full",
    "llcccc",
    r"Band & Part & $\Delta V$ & Area & Thickness & Cross",
    rows,
    resize=True,
)
if os.environ.get(
    "SI_SYMMETRIC"
):  # symmetric decomposition (analysis A2) is left out of the supplement unless the authors choose to include it
    rows = []
    for band in ("basin", "west", "central", "east"):
        for key, nm in PARTS:
            rows.append(
                f"{band.capitalize() if band != 'basin' else 'Box'} & {nm} & {cell(A2, band, key, 'dV')} & {cell(A2, band, key, 'sym_area')} & {cell(A2, band, key, 'sym_thickness')}"
            )
    table(
        r"Symmetric version of Table~\ref{tab:decomp_full}: the average of the decompositions with La Ni\~na and with El Ni\~no as the reference state, equivalently the cross term shared equally between the area and thickness terms ($\Delta A\,(h_{\text{La}}+h_{\text{El}})/2$ and $\Delta h\,(A_{\text{La}}+A_{\text{El}})/2$; no cross term). Same data and resamples as Table~\ref{tab:decomp_full}.",
        "tab:decomp_sym",
        "llccc",
        r"Band & Part & $\Delta V$ & Area & Thickness",
        rows,
        resize=True,
    )


# ------------------------------------------------------------------ Table S9 fixed depth
B = rd("07_additional_analyses/B_fixed_depth_by_band_full_grid.csv")
rows = []
for area in ("box", "west", "central", "east"):
    for lay in ("0-50 m", "50-150 m"):
        s = B[(B.area == area) & (B.layer == lay)]
        rows.append(
            f"{area.capitalize()} & {lay} & {int((s.w_feat > 0).sum())} of {len(s)} & {f(s.r_SST_feature.min())} to {f(s.r_SST_feature.max())}"
        )
table(
    r"Fixed-depth control in all 12 region--month cases: number of cases with a positive coefficient on the band-mean temperature in the SVM (seed 0), and range of the within-month correlation of the band-mean temperature with the Ni\~no SST of the same region. ``Box'' is 150$^\circ$E--80$^\circ$W; the bands are west 150$^\circ$E--160$^\circ$W, central 160$^\circ$W--120$^\circ$W, east 120$^\circ$W--80$^\circ$W.",
    "tab:fixed_all",
    "llcc",
    r"Area & Depth band & Positive coefficient & $r$(SST, band mean)",
    rows,
)

# ------------------------------------------------------------------ Table S10 ARI gains
CD = rd("07_additional_analyses/CD_ari_paired_bootstrap.csv")
C2 = rd("07_additional_analyses/C2_own_region_ari_gain.csv")
rows = []


def gains(df, tag, title):
    for comp in df.comparison.unique():
        a = df[(df.comparison == comp) & (df.month == "DJF mean") & (df.scheme == "per-month")].iloc[0]
        b_ = df[(df.comparison == comp) & (df.month == "DJF mean") & (df.scheme == "shared-season")].iloc[0]
        rows.append(
            f"{comp.replace('Nino', 'Ni\\~no').replace('V1,V2', '$V_1,V_2$').replace('V1', '$V_1$')} & {f(a.ARI_first, 3)} & {f(a.ARI_second, 3)} & {f(a['diff'], 3, True)} & {iv(a.ci_lo, a.ci_hi, 3, True)} & {iv(b_.ci_lo, b_.ci_hi, 3, True)}"
        )
    rows.append(r"\midrule")


rows.append(r"\multicolumn{6}{l}{\emph{Own-region gain from adding $V_1$ to SST (main text, Section 3.4)}}")
gains(C2, "C2", "")
rows.append(r"\multicolumn{6}{l}{\emph{Gain from adding $V_1$ to a baseline that already has Ni\~no 3.4 SST}}")
gains(CD[CD.analysis == "C"], "C", "")
rows.append(r"\multicolumn{6}{l}{\emph{Volume only ($V_1,V_2$) minus SST only}}")
gains(CD[CD.analysis == "D"], "D", "")
rows = rows[:-1]
table(
    r"Paired-bootstrap differences in ARI against ONI labels (DJF mean; 500 resamples; point estimates with 10 K-means restarts, resamples with 5; K-means seed 0). Columns: ARI of the first and second feature set named, their difference, and 95\% intervals when each calendar month resamples its own seasons (per-month) and when whole seasons are resampled jointly for the three months (shared-season).",
    "tab:ari_gain",
    "lccccc",
    r"Comparison & First & Second & Difference & Per-month interval & Shared-season interval",
    rows,
    resize=True,
)

# ------------------------------------------------------------------ Table S11 lead-lag
rows = [
    f"{s.replace('_', ' ')} & {int(r.best_leading_lag)} & {f(r.r_best, 3)} & {f(r.r_lag3, 3)} & {f(r.r_lag4, 3)} & {f(r.r_lag5, 3)}"
    for s, r in EL.iterrows()
]
table(
    r"Lead correlation with the Ni\~no 3.4 anomaly (volume leads) for the four like-for-like series: threshold ($T\geq24$ or $20^\circ$C) and western edge of the box (150 or 120$^\circ$E; east edge 80$^\circ$W).",
    "tab:lag",
    "lccccc",
    r"Series & Best lead (months) & $r$ at best lead & $r$ at 3 & $r$ at 4 & $r$ at 5",
    rows,
)
rows = []
E1 = EB[EB.lags == "own best lag"]
for comp, g_ in E1.groupby("comparison", sort=False):
    cs = {(r.bootstrap, r.block_months): (r.ci_lo, r.ci_hi) for _, r in g_.iterrows()}
    rows.append(
        f"{comp.replace('_', ' ')} & {f(g_.observed_diff.iloc[0], 3, True)} & {iv(*cs[('pair-intact', 12)], 3, True)} & {iv(*cs[('pair-intact', 24)], 3, True)} & {iv(*cs[('existing', 12)], 3, True)} & {iv(*cs[('existing', 24)], 3, True)}"
    )
table(
    r"Differences between lead correlations at each series' own best leading lag, with 95\% moving-block bootstrap intervals (2000 resamples). Pair-intact: each lagged pair is kept intact; seam-mixing: the lag is applied after resampling, so pairs straddling a block seam mix two blocks.",
    "tab:lead",
    "lccccc",
    r"Difference & Observed & Pair-intact, 12 mo & Pair-intact, 24 mo & Seam-mixing, 12 mo & Seam-mixing, 24 mo",
    rows,
    resize=True,
)

# ------------------------------------------------------------------ Table S12 period results
G2 = rd("07_additional_analyses/G2_composites_by_period.csv")
per = list(G2.period.unique())
G1 = rd("07_additional_analyses/G1_sign_test_by_period.csv")
nm = {
    "thick_change": "thickness change (m)",
    "D26_swing": "$D_{26}$ swing (m)",
    "D24_swing": "$D_{24}$ swing (m)",
    "V2_swing": "$V_2$ swing ($10^{14}$ m$^3$)",
    "V1_swing": "$V_1$ swing ($10^{14}$ m$^3$)",
    "V2out_swing": "$V_2$ outcropping swing",
    "V2sub_swing": "$V_2$ below warm surface swing",
}
rows = []
for band in ("central", "east", "west"):
    for q, lab in nm.items():
        key = f"{band}_{q}"
        s = G2[G2.quantity == key]
        if s.empty:
            continue
        rows.append(
            f"{band.capitalize()}: {lab} & "
            + " & ".join(
                f"{f(s[s.period == p].estimate.iloc[0], 1 if '(m)' in lab else 2, True)} {iv(s[s.period == p].ci_lo.iloc[0], s[s.period == p].ci_hi.iloc[0], 1 if '(m)' in lab else 2, True)}"
                for p in per
            )
        )
other = G2[~G2.quantity.str.match(r"^(west|central|east)_")]
for q in other.quantity.unique():
    s = other[other.quantity == q]
    rows.append(f"{q.replace('_', ' ')} & " + " & ".join(f(s[s.period == p].estimate.iloc[0], 2) for p in per))
ok = G1.assign(ok=G1.frac_expected_sign_50seeds == 1).groupby("subset").ok.sum()
hdr = "Quantity & " + " & ".join(
    p.replace("(1980-2024 seasons)", "(all seasons)")
    .replace("2000-2023", "2000--2023")
    .replace("1980-1999", "1980--1999")
    for p in per
)
table(
    rf"Composites by period (seasons labeled by the year of their January; second half includes the December 2023 month of 2023/24; Table~\ref{{tab:seasons}}), with 95\% bootstrap intervals (2000 resamples of seasons within phase and period). Sign test (50 initializations, 24 region--month--layer cases): all 24 cases have the expected sign in every initialization in {int(ok.get('1980-1999', 0))} of 24 cases for 1980--1999 and {int(ok.get('2000-2023', 0))} of 24 for 2000--2023.",
    "tab:period",
    "lccc",
    hdr,
    rows,
    resize=True,
)

# ------------------------------------------------------------------ Table S13 vertical
H = rd("07_additional_analyses/H_isotherm_depth_vertical_sensitivity.csv")
rows = []
for _, r in H.iterrows():
    rows.append(
        f"{r.isotherm_depth} & {r.band.capitalize()} & {f(r.D24_swing, 1, True)} & {f(r.D26_swing, 1, True)} & {f(r.thick_La, 1)} & {f(r.thick_El, 1)} & {f(r.thick_change, 1, True)}"
    )
table(
    r"Sensitivity of the isotherm-depth diagnostics to the vertical placement of the isotherm (levels are 10~m apart): linear interpolation between level centers (main text) against placing the isotherm at the upper or lower bracketing level center. Swings and thickness change are El Ni\~no minus La Ni\~na; thickness is the 24--26$^\circ$C layer in La Ni\~na and El Ni\~no (m).",
    "tab:vert",
    "llccccc",
    r"Isotherm placement & Band & $D_{24}$ swing & $D_{26}$ swing & Thickness La Ni\~na & Thickness El Ni\~no & Change",
    rows,
    resize=True,
)

# ------------------------------------------------------------------ complete-season sensitivity (analysis L)
Lc = pd.read_csv(f"{RA}/L_complete_vs_all_seasons.csv").set_index("quantity")
sel = [
    ("west V2 swing", r"West $V_2$ swing ($10^{14}$ m$^3$)", 2),
    ("central V1 swing", r"Central $V_1$ swing ($10^{14}$ m$^3$)", 2),
    ("central V2 swing", r"Central $V_2$ swing ($10^{14}$ m$^3$)", 2),
    ("east V2 swing", r"East $V_2$ swing ($10^{14}$ m$^3$)", 2),
    ("basin V2 swing", r"Box $V_2$ swing ($10^{14}$ m$^3$)", 2),
    ("basin V2 out swing", r"Box $V_2$ outcropping swing", 2),
    ("basin V2 sub swing", r"Box $V_2$ below-warm-surface swing", 2),
    ("basin decomposition area term", r"Box area term", 2),
    ("basin decomposition thickness term", r"Box thickness term", 2),
    ("basin decomposition cross term", r"Box cross term", 2),
    ("central decomposition area term", r"Central area term", 2),
    ("central decomposition thickness term", r"Central thickness term", 2),
    ("central decomposition cross term", r"Central cross term", 2),
    ("central surface<26C fraction, La Nina", r"Central surface $<26^\circ$C fraction, La Ni\~na", 3),
    ("central surface<26C fraction, El Nino", r"Central surface $<26^\circ$C fraction, El Ni\~no", 3),
    ("central D24 swing", r"Central $D_{24}$ swing (m)", 1),
    ("central D26 swing", r"Central $D_{26}$ swing (m)", 1),
    ("central thickness La Nina", r"Central mean-section thickness, La Ni\~na (m)", 1),
    ("central thickness El Nino", r"Central mean-section thickness, El Ni\~no (m)", 1),
    ("central thickness change", r"Central thickness change (m)", 1),
]
rows = [
    f"{lab} & {f(Lc.loc[k, 'all45'], n, True)} & {f(Lc.loc[k, 'complete43'], n, True)} & {f(Lc.loc[k, 'difference'], n + 1, True)}"
    for k, lab, n in sel
]
table(
    r"Sensitivity of the mechanism results to the season set. All 45: all DJF months of the 45 labeled seasons (16 El Ni\~no, 16 La Ni\~na), including the incomplete 1979/80 and 2023/24 El Ni\~no seasons (main text). Complete 43: seasons with all three months in the record (14 El Ni\~no, 16 La Ni\~na). Swings are El Ni\~no minus La Ni\~na.",
    "tab:seasons_sens",
    "lccc",
    r"Quantity & All 45 & Complete 43 & Difference",
    rows,
)

# ------------------------------------------------------------------ ARI seed sensitivity (analysis M)
Ms = pd.read_csv(f"{RA}/M_ari_seed_sensitivity.csv")
rows = [
    f"{NI[r.region]} & {r.features.replace('gain: SST,V1 minus SST', 'Gain: SST, $V_1$ minus SST only').replace('V1', '$V_1$').replace('V2', '$V_2$')} & {f(r.seed0, 3, r.features.startswith('gain'))} & {f(r['mean'], 3, r.features.startswith('gain'))} & {iv(r.p05, r.p95, 3, r.features.startswith('gain'))}"
    for _, r in Ms.iterrows()
]
table(
    r"Seed sensitivity of the ARI scores of Table~\ref{tab:ari} (mean over December--February): value at K-means seed 0 (the main-text point estimate), and the mean and 5th--95th percentile range over 100 seeds, each with 10 restarts.",
    "tab:ari_seed",
    "llccc",
    r"Region & Features & Seed 0 & Mean over seeds & 5th--95th percentile",
    rows,
)

# ------------------------------------------------------------------ lag re-selection bootstrap (analysis O)
Ob = pd.read_csv(f"{RA}/O_lag_reselection_bootstrap.csv")
rows = []
for comp, g_ in Ob.groupby("comparison", sort=False):
    c12, c24 = g_[g_.block_months == 12].iloc[0], g_[g_.block_months == 24].iloc[0]
    rows.append(
        f"{comp.replace('_', ' ')} & {f(c12.observed_diff, 3, True)} & {int(c12.lag_a)}, {int(c12.lag_b)} & {iv(c12.ci_lo, c12.ci_hi, 3, True)} & {iv(c24.ci_lo, c24.ci_hi, 3, True)}"
    )
table(
    r"Differences between lead correlations when the best leading lag (1--12 months) of each series is re-selected inside every bootstrap resample (pair-intact moving blocks, 2000 resamples), so that the intervals include the uncertainty of the lag choice. Observed: difference at each series' own best lag in the full record; lags: best lag of the first and second series. Z20 box120 is the conventional WWV computed from interpolated 20$^\circ$C isotherm depths (120$^\circ$E--80$^\circ$W).",
    "tab:lead_reselect",
    "lcccc",
    r"Difference & Observed & Lags (months) & Interval, 12-month blocks & Interval, 24-month blocks",
    rows,
    resize=True,
)

# ------------------------------------------------------------------ layer gradient (analysis N)
Ng = pd.read_csv(f"{RA}/N_layer_gradient.csv")
rows = [
    f"{r.phase.replace('Nina', r'Ni\~na').replace('Nino', r'Ni\~no')} & {r.band.capitalize()} & {f(r.thickness_m, 1)} & {f(r.mean_top_T_C, 2)} & {f(r.effective_scale_2C_over_thickness, 3)} & {f(r.mean_dTdz_C_per_m, 3)}"
    for _, r in Ng.iterrows()
]
table(
    r"Vertical temperature gradient across the 24--26$^\circ$C layer in the composite sections (5$^\circ$S--5$^\circ$N mean). Thickness: mean-section thickness (m). Top temperature: mean temperature at the upper edge of the layer, 26$^\circ$C or, where the surface is cooler, the 5~m temperature. Effective scale: $2^\circ$C divided by the thickness. Mean gradient: (top temperature $-24^\circ$C) divided by the thickness, averaged over longitudes. Both in $^\circ$C~m$^{-1}$; longitudes with a layer thinner than 0.5~m are excluded from the mean gradient.",
    "tab:gradient",
    "llcccc",
    r"Phase & Band & Thickness & Top temperature & Effective scale & Mean gradient",
    rows,
)

# ------------------------------------------------------------------ Table S14 reproducibility
W(r"\clearpage")
# ------------------------------------------------------------------ Figures
begin("fig:A_phase")
W(
    r"\begin{figure}[H]"
    + "\n"
    + r"\centerline{\includegraphics[width=0.75\linewidth]{figures_appendix/phase_diagram.png}}"
    + "\n"
    + r"\caption{Composite ENSO-cycle paths (months $-12$ to $+11$ relative to peak January) in (Ni\~no 3.4, $V_1$) and (Ni\~no 3.4, $V_2$) space for El Ni\~no and La Ni\~na.\label{fig:A_phase}}"
    + "\n"
    + r"\end{figure}"
    + "\n"
)
begin("fig:A_sweeps")
W(
    r"\begin{figure}[H]"
    + "\n"
    + r"\centerline{\includegraphics[width=0.8\linewidth]{figures_appendix/western_boundary_sweep.png}}"
    + "\n"
    + r"\centerline{\includegraphics[width=0.8\linewidth]{figures_appendix/threshold_sweep.png}}"
    + "\n"
    + r"\caption{(a) Lead correlation and partial correlation beyond persistence as the western edge of the volume box moves from 120$^\circ$E to 170$^\circ$E. (b) The same as the temperature threshold is varied from 20$^\circ$C to 28$^\circ$C.\label{fig:A_sweeps}}"
    + "\n"
    + r"\end{figure}"
    + "\n"
)
begin("fig:k345")
W(
    r"\begin{figure}[H]"
    + "\n"
    + r"\centerline{\includegraphics[width=0.95\linewidth]{figures_appendix/fig_kmeans_k345_Nino3.4.png}}"
    + "\n"
    + r"\caption{K-means with $K=3,4,5$ (left to right), December, Ni\~no 3.4, first layer (top) and second layer (bottom). Circles: strong El Ni\~no years; stars: strong La Ni\~na years. The same figure for Ni\~no 1+2 and Ni\~no 4 is in the code repository.\label{fig:k345}}"
    + "\n"
    + r"\end{figure}"
    + "\n"
)


def sec(title, lab, keys):
    return ["\\section{" + title + "}\\label{" + lab + "}"] + [x for k in keys for x in blocks[k]]


parts = (
    list(blocks["text_lead"])
    + blocks["tab:lag"]
    + blocks["tab:lead"]
    + blocks["tab:lead_reselect"]
    + blocks["fig:A_phase"]
    + blocks["fig:A_sweeps"]
)
parts += sec("Event seasons and sample sizes", "app:seasons", ["tab:seasons", "tab:seasons_sens"])
parts += sec(
    "Robustness of the layer signs",
    "app:robust",
    ["tab:svm_ranges", "tab:thr", "tab:sign", "tab:corr", "tab:fixed_all", "fig:k345"],
)
parts += sec("Mechanism diagnostics", "app:mech", ["tab:mech_ci", "tab:decomp_full", "tab:vert", "tab:gradient"])
parts += sec("ARI comparisons", "app:ari", ["tab:ari_gain", "tab:ari_seed"])
text = "\n".join(parts)
open(os.path.join(HERE, "appendix_wwv.tex"), "w").write(text)
print("wrote supplement/appendix_wwv.tex")
adsaa = os.path.join(HERE, "..", "..", "adsaa")  # the paper folder, when this repository sits inside it
if os.path.isdir(adsaa):
    open(os.path.join(adsaa, "appendix_wwv.tex"), "w").write(text)
    print("copied to ../../adsaa/appendix_wwv.tex")
