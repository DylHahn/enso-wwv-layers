"""Main-text Figures 2-5, sized for the journal column (about 5 in text width; canvas 6.5-7.5 in wide so the lettering is >= 6 pt after reduction).
Usage: python make_ws_figures.py [all|2|3|4|5]
Fig 2 composites (fig_composites_ws.png), Fig 3 anomalies (fig_anomalies_ws.png), Fig 4 K-means/SVM for Nino 3.4 (fig_svm34_ws.png; also _12 and _4),
Fig 5 mechanism (fig_mechanism_ws.png; panel c reads 07_additional_analyses/J_surface_below26_by_longitude.csv).  Figure 5 needs GODAS_DIR the first time.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd, xarray
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.dates as mdates, matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import BoundaryNorm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from paper_style import RED, BLUE, GRAY, DPI, CENTRAL, V1C, V2LINE, apply_style

R = RESULTS + ""
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
sys.path.insert(0, f"{ANALYSIS}/01_volumes_composites")
apply_style()
which = sys.argv[1] if len(sys.argv) > 1 else "all"


def want(k):
    return which in ("all", k)


# ===================== data shared by 2, 3 =====================
from run_circularity_check import load_sst, REGIONS

ts = pd.read_csv(f"{R}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])
lab = pd.read_csv(f"{R}/03_event_labels/oni_djf_labels.csv")
cat = dict(zip(lab.jf_year, lab.category))

# ===================== Figure 2: composites =====================
if want("2"):
    jf = np.where(ts.time.dt.month == 12, ts.time.dt.year + 1, ts.time.dt.year)
    djf = ts.time.dt.month.isin([12, 1, 2]).values
    ts["Vt"] = ts.V1 + ts.V2
    seas = {}
    for y in sorted(set(jf[djf])):
        idx = np.where(djf & (jf == y))[0]
        if len(idx) == 3 and y in cat:
            seas.setdefault(cat[y], []).append(ts.loc[idx, ["V1", "V2", "Vt"]].mean().values)
    order = [("La Nina", "La Niña", BLUE), ("Neutral", "Neutral", GRAY), ("El Nino", "El Niño", RED)]
    # one hue per ONI category (blue, brown, red), light in (a) V1, medium in (b) V2, darkest in (c) the sum
    SHADES = {
        "La Nina": ("#9ecae1", "#4292c6", "#08519c"),
        "Neutral": ("#dfc27d", "#a6761d", "#6b4423"),
        "El Nino": ("#fc9272", "#ef3b2c", "#a50f15"),
    }
    n = {k: len(v) for k, v in seas.items()}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw={"wspace": 0.42})
    titles = ["(a) First layer $V_1$", "(b) Second layer $V_2$", "(c) Sum $V_1+V_2$"]
    for j, ax in enumerate(axs):
        means, sems = [], []
        for key, _, _ in order:
            a = np.array(seas[key])[:, j] / 1e15
            means.append(a.mean())
            sems.append(a.std(ddof=1) / np.sqrt(len(a)))
        ax.bar(
            range(3),
            means,
            yerr=sems,
            color=[SHADES[k][j] for k, _, _ in order],
            capsize=3,
            edgecolor="k",
            lw=0.8,
            zorder=2,
            error_kw={"lw": 1.2},
        )
        for q, (key, _, _) in enumerate(order):
            a = np.array(seas[key])[:, j] / 1e15
            xs = q + np.random.default_rng(7 + q).uniform(-0.2, 0.2, len(a))
            ax.scatter(xs, a, s=9, color="white", edgecolor="k", lw=0.5, zorder=4)
        ax.set_xticks(range(3))
        ax.set_xticklabels([f"{l}\n(n={n[k]})" for k, l, _ in order], fontsize=7.5)
        ax.set_title(titles[j])
        ax.grid(axis="y", alpha=0.3)
        ax.set_axisbelow(True)
        ax.text(
            0.5,
            0.97,
            ("Δ = %+.2f" % (means[2] - means[0])).replace("-", "−"),
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=8.5,
            bbox=dict(boxstyle="round", fc="white", ec="k", lw=0.6),
        )
        ax.set_ylim(0, max(np.array(seas[k])[:, j].max() / 1e15 for k in seas) * 1.25)
    axs[0].set_ylabel(r"DJF volume ($10^{6}$ km$^3$)")
    fig.savefig(f"{HERE}/fig_composites_ws.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("fig 2 saved")

# ===================== Figure 3: anomalies =====================
if want("3"):
    d = ts.merge(load_sst(REGIONS["Nino3.4"]), on="time")
    for c in ("V1", "V2", "SST"):
        d[c + "a"] = d[c] - d.groupby(d.time.dt.month)[c].transform("mean")
    r1 = np.corrcoef(d.SSTa, d.V1a)[0, 1]
    r2 = np.corrcoef(d.SSTa, d.V2a)[0, 1]
    el, la = (1982, 1997, 2015), (1988, 1998, 1999, 2007, 2010)
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 5.6), sharex=True, gridspec_kw={"hspace": 0.28})
    print(f"fig anomalies: pooled correlations with Nino 3.4  V1 {r1:+.4f}  V2 {r2:+.4f}  (shown to two decimals)")
    assert round(r1, 2) == 0.78 and round(r2, 2) == -0.75
    for ax, col, ttl, lim, r, lc in (
        (axs[0], "V1a", "(a) First layer $V_1$ and Niño 3.4", 0.6, r1, V1C),
        (axs[1], "V2a", "(b) Second layer $V_2$ and Niño 3.4", 0.32, r2, V2LINE),
    ):
        for y in el:
            ax.axvspan(pd.Timestamp(y, 1, 1), pd.Timestamp(y, 12, 31), facecolor=RED, alpha=0.2, lw=0)
            ax.axvspan(pd.Timestamp(y, 1, 1), pd.Timestamp(y, 12, 31), facecolor="none", edgecolor=RED, hatch="///", alpha=0.35, lw=0)
        for y in la:
            ax.axvspan(pd.Timestamp(y, 1, 1), pd.Timestamp(y, 12, 31), color=BLUE, alpha=0.2, lw=0)
        ax.plot(d.time, d[col] / 1e15, color=lc, lw=1.4)
        ax.axhline(0, color="k", lw=0.5, alpha=0.6)
        ax.set_ylim(-lim, lim)
        ax.set_ylabel(r"Volume anomaly ($10^{6}$ km$^3$)", fontsize=8.5)
        ax.grid(color="#dcdcdc", lw=0.6)
        ax.set_title((ttl + f" (correlation {r:+.2f})").replace("-", "−"), fontsize=10)
        tw = ax.twinx()
        tw.plot(d.time, d.SSTa, "k", lw=1.2, ls=":")
        tw.set_ylim(-2.5, 2.5)
        tw.set_ylabel("Niño 3.4 SST anomaly (°C)", fontsize=8.5)
    ax = axs[1]
    ax.set_xlim(pd.Timestamp(1980, 1, 1), pd.Timestamp(2023, 12, 31))
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_minor_locator(mdates.YearLocator(1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right", fontsize=7.5)
    handles = [
        Line2D([], [], color=V1C, lw=1.4, label="$V_1$ anomaly (left axis, panel a)"),
        Line2D([], [], color=V2LINE, lw=1.4, label="$V_2$ anomaly (left axis, panel b)"),
        Line2D([], [], color="k", lw=1.3, ls=":", label="Niño 3.4 SST anomaly (right axis)"),
        Patch(facecolor="#f3c6c6", edgecolor=RED, hatch="///", lw=0, label="Strong El Niño year"),
        Patch(facecolor="#bcd5e8", lw=0, label="Strong La Niña year"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.075))
    fig.savefig(f"{HERE}/fig_anomalies_ws.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("fig 3 saved")

# ===================== Figure 4: K-means + SVM =====================
if want("4"):
    from scipy.spatial import ConvexHull
    from sklearn.preprocessing import StandardScaler
    from sklearn.cluster import KMeans
    from sklearn.svm import SVC
    from adjustText import adjust_text

    EL, LA = {12: [1982, 1997, 2015], 1: [1983, 1998, 2016], 2: [1983, 1998, 2016]}, {
        12: [1988, 1998, 1999, 2007, 2010],
        1: [1989, 1999, 2000, 2008, 2011],
        2: [1989, 1999, 2000, 2008, 2011],
    }
    CL = [BLUE, "#a6761d", RED]  # Neutral cluster brown, as the Neutral bars of the composite figure
    MON = {12: "December", 1: "January", 2: "February"}
    for region, nice, out in (
        ("Nino3.4", "Niño 3.4", "fig_svm34_ws.png"),
        ("Nino1+2", "Niño 1+2", "fig_svm12_ws.png"),
        ("Nino4", "Niño 4", "fig_svm4_ws.png"),
    ):
        df = ts[["time", "V1", "V2"]].merge(load_sst(REGIONS[region]), on="time")
        df["year"] = df.time.dt.year
        df["month"] = df.time.dt.month
        fig, axs = plt.subplots(3, 2, figsize=(7.4, 8.9), gridspec_kw={"hspace": 0.4, "wspace": 0.28})
        panel = iter("abcdef")
        for i, m in enumerate((12, 1, 2)):
            sub = df[df.month == m].reset_index(drop=True)
            for j, L in enumerate(("V1", "V2")):
                ax = axs[i, j]
                X = np.c_[sub.SST.values, sub[L].values / 1e15]
                sc = StandardScaler().fit(X)
                Z = sc.transform(X)
                cl = KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(Z)
                ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}
                om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
                co = np.array([om[c] for c in cl])
                mk = np.isin(co, [0, 2])
                svm = SVC(kernel="linear", C=1e6).fit(Z[mk], np.where(co[mk] == 0, -1, 1))
                w, b = svm.coef_[0], svm.intercept_[0]
                a1, a2 = w[0] / sc.scale_[0], w[1] / sc.scale_[1]
                c0 = b - w[0] * sc.mean_[0] / sc.scale_[0] - w[1] * sc.mean_[1] / sc.scale_[1]
                xr, yr = np.ptp(X[:, 0]), np.ptp(X[:, 1])
                xs = np.linspace(X[:, 0].min() - 0.3 * xr, X[:, 0].max() + 0.3 * xr, 50)
                for off, st, lw, colr in ((0, "-", 1.6, "k"), (1, "--", 1.0, "0.35"), (-1, "--", 1.0, "0.35")):
                    ax.plot(xs, (off - c0 - a1 * xs) / a2, st, color=colr, lw=lw, zorder=3)
                for k in range(3):
                    P = X[co == k]
                    if len(P) >= 3:
                        h = ConvexHull(P)
                        ax.fill(P[h.vertices, 0], P[h.vertices, 1], color=CL[k], alpha=0.16, lw=0, zorder=1)
                        ax.plot(
                            *np.append(P[h.vertices], P[h.vertices][:1], axis=0).T,
                            color=CL[k],
                            lw=0.7,
                            alpha=0.6,
                            zorder=1,
                        )
                    ax.scatter(P[:, 0], P[:, 1], s=7, color=CL[k], alpha=0.85, zorder=2, lw=0)
                sv = np.where(mk)[0][svm.support_]
                ax.scatter(X[sv, 0], X[sv, 1], s=60, facecolor="none", edgecolor="k", lw=0.9, zorder=4)
                texts = []
                for yrs, mkr, colr in ((EL[m], "o", RED), (LA[m], "*", BLUE)):
                    for y in yrs:
                        r = np.where(sub.year.values == y)[0]
                        if len(r):
                            r = r[0]
                            ax.scatter(
                                X[r, 0],
                                X[r, 1],
                                s=(38 if mkr == "o" else 85),
                                marker=mkr,
                                color=colr,
                                edgecolor="k",
                                lw=0.8,
                                zorder=5,
                            )
                            texts.append(
                                ax.text(
                                    X[r, 0],
                                    X[r, 1],
                                    str(y),
                                    fontsize=6.8,
                                    color=colr,
                                    weight="bold",
                                    zorder=6,
                                    path_effects=[pe.withStroke(linewidth=2, foreground="white")],
                                )
                            )
                ax.set_xlim(X[:, 0].min() - 0.2 * xr, X[:, 0].max() + 0.25 * xr)
                ax.set_ylim(X[:, 1].min() - 0.3 * yr, X[:, 1].max() + 0.3 * yr)
                adjust_text(
                    texts,
                    ax=ax,
                    expand=(1.9, 2.6),
                    force_text=(1.0, 1.4),
                    force_static=(0.5, 0.9),
                    iter_lim=400,
                    arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5),
                )
                ax.set_title(f"({next(panel)}) {MON[m]}, {'first' if L == 'V1' else 'second'} layer", fontsize=9.5)
                ax.grid(alpha=0.3)
                ax.set_xlabel(f"{nice} index (°C)", fontsize=8.5)
                ax.set_ylabel(r"Volume ($10^{6}$ km$^3$)", fontsize=8.5)
        handles = [
            Line2D([], [], marker="o", ls="", color=RED, mec="k", ms=6, label="Strong El Niño"),
            Line2D([], [], marker="*", ls="", color=BLUE, mec="k", ms=9, label="Strong La Niña"),
            Line2D([], [], marker="o", ls="", mfc="none", mec="k", ms=8, label="Support vector"),
            Line2D([], [], color="k", lw=1.6, label="SVM boundary"),
            Line2D([], [], color="0.35", ls="--", lw=1.0, label="Margin"),
        ]
        for c, nme in zip(CL, ("La Niña-like", "Neutral", "El Niño-like")):
            handles.append(Patch(facecolor=c, alpha=0.4, label=nme + " cluster"))
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=True, fontsize=7.5, bbox_to_anchor=(0.5, 0.0))
        fig.savefig(f"{HERE}/{out}", dpi=DPI, bbox_inches="tight")
        plt.close(fig)
        print(out, "saved")

# ===================== Figure 5: mechanism =====================
if want("5"):
    from lon_depth_composite import isotherm_depth_2d

    CACHE = f"{HERE}/mechanism_composite.npz"  # DJF composite temperature (lat-weighted 5S-5N mean) for El Nino and La Nina; built from GODAS on first use
    if not os.path.exists(CACHE):
        ds = xarray.open_mfdataset(
            sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
            combine="by_coords",
            parallel=False,
            preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
        )
        T = ds["pottmp"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280))
        lat_, lon_, depth_ = T["lat"].values, T["lon"].values, T["level"].values
        time_ = pd.to_datetime(T["time"].values)
        Tall = T.values
        w3 = np.cos(np.deg2rad(lat_)).reshape(1, 1, -1, 1)
        Tz = np.nansum(Tall * w3, axis=2) / np.sum(w3 * ~np.isnan(Tall), axis=2)
        lab_ = pd.read_csv(f"{RESULTS}/03_event_labels/oni_djf_labels.csv")
        cmap_ = dict(zip(lab_["jf_year"], lab_["category"]))
        cat_ = np.array([cmap_.get(y, "NA") for y in np.where(time_.month == 12, time_.year + 1, time_.year)])
        djf_ = np.isin(time_.month, [12, 1, 2])
        np.savez(
            CACHE,
            lon=lon_,
            depth=depth_,
            Tel=np.nanmean(Tz[djf_ & (cat_ == "El Nino")], axis=0),
            Tla=np.nanmean(Tz[djf_ & (cat_ == "La Nina")], axis=0),
        )
    d = np.load(CACHE)
    lon, depth, Tel, Tla = d["lon"], d["depth"], d["Tel"], d["Tla"]
    diff = Tel - Tla
    iso = {(t, s): isotherm_depth_2d(T2, depth, t) for t in (24, 26) for s, T2 in (("el", Tel), ("la", Tla))}
    thick = {s: iso[(24, s)] - iso[(26, s)] for s in ("el", "la")}
    fig = plt.figure(figsize=(7.2, 10.6))
    gs = fig.add_gridspec(3, 2, width_ratios=[1, 0.03], height_ratios=[1.45, 1, 0.95], hspace=0.62, wspace=0.04)
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[1, 0], sharex=a)
    c = fig.add_subplot(gs[2, 0], sharex=a)
    cax = fig.add_subplot(gs[0, 1])
    SF = pd.read_csv(
        f"{RESULTS}/07_additional_analyses/J_surface_below26_by_longitude.csv"
    )  # analysis_J_surface_fraction_by_longitude.py
    levels = np.arange(-6, 7, 1)
    norm = BoundaryNorm(levels, ncolors=plt.get_cmap("RdBu_r").N)
    pc = a.pcolormesh(lon, depth, diff, cmap="RdBu_r", norm=norm, shading="auto")
    cb = fig.colorbar(pc, cax=cax, ticks=levels[::2])
    cb.set_label("El Niño − La Niña temperature (°C)", fontsize=8.5)
    for t, s, ls in [(24, "el", "-"), (26, "el", "--"), (24, "la", "-"), (26, "la", "--")]:
        a.plot(lon, iso[(t, s)], color=RED if s == "el" else BLUE, ls=ls, lw=2.3 if s == "el" else 1.4)
    a.set_ylim(250, 0)
    a.set_ylabel("Depth (m)")
    a.set_title("(a) Temperature change and isotherms (DJF, 5°S–5°N)", pad=18, fontsize=9.5)
    for ax in (a, b, c):
        for x in (200, 240):
            ax.axvline(x, color="k", ls=":", lw=1.1)
    for lo, hi, name in [(150, 200, "West"), (200, 240, "Central"), (240, 280, "East")]:
        a.annotate(
            name,
            xy=((lo + hi) / 2, 1.0),
            xycoords=("data", "axes fraction"),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8.5,
            weight="bold",
            annotation_clip=False,
        )
    b.axvspan(200, 240, color=CENTRAL, alpha=0.35, lw=0)
    b.plot(lon, thick["la"], color=BLUE, lw=1.9, ls="--")
    b.plot(lon, thick["el"], color=RED, lw=1.9)
    b.set_ylabel("24–26°C layer thickness (m)", fontsize=8.5)
    cen = (lon >= 200) & (lon <= 240)
    tl, te = np.nanmean(thick["la"][cen]), np.nanmean(thick["el"][cen])
    b.set_title(f"(b) Second-layer thickness; central band {tl:.0f} m → {te:.0f} m", fontsize=9.5)
    b.set_ylim(0, 130)
    b.grid(alpha=0.3)
    xt = [150, 180, 210, 240, 270]
    c.set_xticks(xt)
    c.set_xticklabels([f"{v}°E" if v < 180 else ("180°" if v == 180 else f"{360 - v}°W") for v in xt])
    c.axvspan(200, 240, color=CENTRAL, alpha=0.35, lw=0)
    c.plot(SF.lon, SF.frac_LaNina, color=BLUE, lw=1.9, ls="--")
    c.plot(SF.lon, SF.frac_ElNino, color=RED, lw=1.9)
    cc = (SF.lon >= 200) & (SF.lon < 240)
    c.set_ylim(0, 1.02)
    c.set_ylabel("Fraction of columns", fontsize=8.5)
    c.grid(alpha=0.3)
    c.set_title(
        f"(c) Surface cooler than 26°C; central band {SF.frac_LaNina[cc].mean() * 100:.0f}% → {SF.frac_ElNino[cc].mean() * 100:.0f}%",
        fontsize=9.5,
    )
    a.tick_params(labelbottom=False)
    b.tick_params(labelbottom=False)
    c.set_xlabel("Longitude")
    c.set_xlim(150, 280)
    b.set_xlim(150, 280)
    hA = [
        Line2D([], [], color=RED, lw=2.3, ls="-", label="El Niño, 24°C"),
        Line2D([], [], color=RED, lw=2.3, ls="--", label="El Niño, 26°C"),
        Line2D([], [], color=BLUE, lw=1.4, ls="-", label="La Niña, 24°C"),
        Line2D([], [], color=BLUE, lw=1.4, ls="--", label="La Niña, 26°C"),
    ]
    a.legend(
        handles=hA,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.07),
        ncol=4,
        frameon=True,
        fontsize=7.5,
        columnspacing=1.0,
        title="Isotherms in (a)",
        title_fontsize=7.5,
    )
    hB = [
        Line2D([], [], color=RED, lw=1.9, ls="-", label="El Niño"),
        Line2D([], [], color=BLUE, lw=1.9, ls="--", label="La Niña"),
        Patch(facecolor=CENTRAL, edgecolor="k", linestyle=":", label="Central band (160°W–120°W)"),
    ]
    c.legend(
        handles=hB,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.3),
        ncol=3,
        frameon=True,
        fontsize=7.5,
        columnspacing=1.0,
        title="Thickness in (b) and surface fraction in (c)",
        title_fontsize=7.5,
    )
    fig.savefig(f"{HERE}/fig_mechanism_ws.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("fig 5 saved")
