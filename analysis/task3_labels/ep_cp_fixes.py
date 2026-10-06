"""Fixes to Task 3 EP/CP analysis (requested after initial pass):
1. Sensitivity check excluding ALL THREE borderline years (2002, 2006, 2009)
   -- not just 2002/2009 -- from their respective EP/CP groups.
2. Amplitude control: (a) regress band-wise V2 swing on ONI across all 16
   El Ninos, test whether EP/CP explains the residual; (b) report the
   matched pair 2009 (CP, ONI 1.47) vs 1991 (EP, ONI 1.54) explicitly.
3. Permutation test (1000 label shuffles) for the K=4/5 EP/CP purity, with
   the 56% majority-class baseline stated.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans

TS_BAND_PATH = RESULTS + "/task1_relabeling/monthly_timeseries_by_band.csv"
TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
EP_CP_PATH = RESULTS + "/task3_labels/oni_ep_cp_labels.csv"
OUT_DIR = RESULTS + "/task3_labels"

BANDS = ["west", "central", "east"]
BORDERLINE_DEC_YEARS = [2002, 2006, 2009]  # |N_CT - N_WP| < 0.034, clearly separated from next (0.118)

REGIONS = {
    "Nino3": INDEX_DIR + "/nina3.data",
    "Nino4": INDEX_DIR + "/nina4.data",
}


def load_sst(url):
    raw = pd.read_csv(url, sep=r"\s+", header=None, skiprows=1)
    times, vals = [], []
    for i in range(len(raw)):
        try:
            year = int(raw.loc[i, 0])
        except ValueError:
            continue
        if year < 1980 or year > 2023:
            continue
        for month in range(1, 13):
            try:
                val = float(raw.loc[i, month])
            except (TypeError, ValueError):
                continue
            if val < -90:
                continue
            times.append(pd.Timestamp(year, month, 1))
            vals.append(val)
    return pd.DataFrame({"time": times, "SST": vals})


def get_el_nino_season_means():
    ts = pd.read_csv(TS_BAND_PATH, parse_dates=["time"])
    labels = pd.read_csv(EP_CP_PATH)
    ts["month"] = ts["time"].dt.month
    ts["year"] = ts["time"].dt.year
    djf = ts[ts["month"].isin([12, 1, 2])].copy()
    djf["jf_year"] = np.where(djf["month"] == 12, djf["year"] + 1, djf["year"])
    band_vars = [f"{v}_{b}" for b in BANDS for v in ("V1", "V2")]
    season_mean = djf.groupby("jf_year")[band_vars].mean().reset_index()
    merged = season_mean.merge(labels[["jf_year", "dec_year", "category", "ep_cp", "oni"]],
                                on="jf_year", how="left")
    return merged[merged["category"] == "El Nino"].copy()


def section1_sensitivity(el_nino):
    print("=" * 70)
    print("1. Sensitivity check: exclude ALL THREE borderline years (2002, 2006, 2009)")
    print("=" * 70)

    la_nina_base = pd.read_csv(f"{OUT_DIR}/ep_cp_band_composites.csv")
    base = la_nina_base[la_nina_base["group"] == "La Nina (baseline)"].iloc[0]

    ep_all = el_nino[el_nino["ep_cp"] == "EP"]
    cp_all = el_nino[el_nino["ep_cp"] == "CP"]
    ep_core = ep_all[~ep_all["dec_year"].isin(BORDERLINE_DEC_YEARS)]  # drops 2006
    cp_core = cp_all[~cp_all["dec_year"].isin(BORDERLINE_DEC_YEARS)]  # drops 2002, 2009

    rows = []
    for name, df in [("EP, all (n=7)", ep_all), ("EP, core only, 2006 excluded (n=6)", ep_core),
                      ("CP, all (n=9)", cp_all), ("CP, core only, 2002+2009 excluded (n=7)", cp_core)]:
        row = {"group": name, "n": len(df)}
        for b in BANDS:
            row[f"V2_{b}_swing"] = df[f"V2_{b}"].mean() - base[f"V2_{b}"]
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/ep_cp_sensitivity_core_only.csv", index=False)
    print(out.to_string(index=False))
    return out


def section2_amplitude_control(el_nino):
    print("\n" + "=" * 70)
    print("2a. Amplitude control: regress V2_band ~ ONI + is_EP across all 16 El Ninos")
    print("=" * 70)
    el_nino = el_nino.copy()
    el_nino["is_EP"] = (el_nino["ep_cp"] == "EP").astype(float)

    results = []
    for b in BANDS:
        y = el_nino[f"V2_{b}"].values
        oni = el_nino["oni"].values
        is_ep = el_nino["is_EP"].values
        X = np.column_stack([np.ones_like(oni), oni, is_ep])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        n, p = X.shape
        dof = n - p
        sigma2 = (resid @ resid) / dof
        cov = sigma2 * np.linalg.inv(X.T @ X)
        se = np.sqrt(np.diag(cov))
        t_stat = beta / se
        from scipy import stats
        p_val = 2 * (1 - stats.t.cdf(np.abs(t_stat), dof))

        # also regress on ONI alone for reference (R^2 without EP/CP)
        X0 = np.column_stack([np.ones_like(oni), oni])
        beta0, *_ = np.linalg.lstsq(X0, y, rcond=None)
        resid0 = y - X0 @ beta0
        ss_res0 = resid0 @ resid0
        ss_res1 = resid @ resid
        ss_tot = ((y - y.mean()) ** 2).sum()
        r2_oni_only = 1 - ss_res0 / ss_tot
        r2_with_ep = 1 - ss_res1 / ss_tot

        results.append(dict(
            band=b, beta_ONI=beta[1], beta_is_EP=beta[2], se_is_EP=se[2],
            t_is_EP=t_stat[2], p_is_EP=p_val[2],
            R2_ONI_only=r2_oni_only, R2_ONI_plus_EP=r2_with_ep,
        ))
    out = pd.DataFrame(results)
    out.to_csv(f"{OUT_DIR}/amplitude_control_regression.csv", index=False)
    print(out.to_string(index=False))

    print("\n" + "=" * 70)
    print("2b. Matched pair: 2009 (CP, ONI=1.47) vs 1991 (EP, ONI=1.54), central band V2")
    print("=" * 70)
    pair = el_nino[el_nino["dec_year"].isin([2009, 1991])][
        ["dec_year", "ep_cp", "oni", "V2_west", "V2_central", "V2_east"]
    ].sort_values("dec_year")
    print(pair.to_string(index=False))
    pair.to_csv(f"{OUT_DIR}/matched_pair_2009_1991.csv", index=False)
    return out, pair


def section3_permutation_test():
    print("\n" + "=" * 70)
    print("3. Permutation test (1000 shuffles) for K=4/5 EP/CP cluster purity")
    print("=" * 70)
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])[["time", "V1", "V2"]]
    ep_cp = pd.read_csv(EP_CP_PATH)

    rng = np.random.default_rng(0)
    rows = []
    for region, url in REGIONS.items():
        sst = load_sst(url)
        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        dec = df[df["time"].dt.month == 12].copy()
        dec["jf_year"] = dec["year"] + 1
        dec = dec.merge(ep_cp[["jf_year", "category", "ep_cp"]], on="jf_year", how="left")

        for K in [4, 5]:
            for vcol in ["V1", "V2"]:
                X = dec[["SST", vcol]].values
                Xs = StandardScaler().fit_transform(X)
                cluster = KMeans(n_clusters=K, random_state=0, n_init=10).fit_predict(Xs)
                dec["_cluster"] = cluster

                el = dec[dec["category"] == "El Nino"].copy()
                true_labels = el["ep_cp"].values
                cl = el["_cluster"].values
                n = len(true_labels)

                def purity(labels_arr):
                    agree = 0
                    for c in np.unique(cl):
                        mask = cl == c
                        sub = labels_arr[mask]
                        if len(sub) == 0:
                            continue
                        vals, counts = np.unique(sub, return_counts=True)
                        agree += counts.max()
                    return agree / n

                observed = purity(true_labels)
                baseline = max((true_labels == "EP").mean(), (true_labels == "CP").mean())

                perm_purities = np.empty(1000)
                for i in range(1000):
                    shuffled = rng.permutation(true_labels)
                    perm_purities[i] = purity(shuffled)
                p_value = (perm_purities >= observed).mean()

                rows.append(dict(region=region, feature=vcol, K=K, n=n,
                                  observed_purity=observed,
                                  majority_class_baseline=baseline,
                                  perm_mean=perm_purities.mean(),
                                  perm_95pct=np.percentile(perm_purities, 95),
                                  p_value=p_value))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/k45_permutation_test.csv", index=False)
    print(out.to_string(index=False))
    return out


if __name__ == "__main__":
    el_nino = get_el_nino_season_means()
    section1_sensitivity(el_nino)
    section2_amplitude_control(el_nino)
    section3_permutation_test()
