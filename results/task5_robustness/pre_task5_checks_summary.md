# Pre-Task-5 checks: seed stability, fixed-lag comparison, D20 smoothing

Requested before starting the revised Task 5. All three done; details below.

## 1. Seed stability

Reran K=3 clustering + SVM for all 4 regions x 3 months x 2 layers (24
combinations) with 50 random seeds each (`seed_stability.py`,
`seed_stability_flip_rates.csv`, `seed_stability_w_ranges.csv`).

**Cluster flip rates**: mean flip rate across all (year, combination) pairs
is **0.87%**; 92.6% of (year, combination) pairs never flip at all across
50 seeds. Clustering is generally very stable. The least-stable cases (flip
rate 34-48%) are concentrated in **Nino4, December, Second Layer**, where
nearly every year is unstable — this specific combination is a real
exception to the general stability and should be treated cautiously if used
anywhere.

**SVM w-vector range**: most combinations (around half) show **zero
variation** across all 50 seeds — KMeans converges to the same solution
regardless of initialization when clusters are well-separated. Where there
is variation, it's generally modest (std 0.01-0.1), with the Nino1+2 and
Nino4 December/Second-Layer cases showing the largest spread.

**Explaining the (0.738,0.726) vs (0.806,0.711) discrepancy (December, Nino
3.4, first layer)**: this specific case shows **zero variation across all
50 seeds** — every single seed gives exactly w=(0.806322, 0.710790).
**Seed/initialization sensitivity is empirically ruled out** as the
explanation.

Two further checks point to a **data vintage** explanation instead:
- The frozen `original_from_meg/Nino34_Top_Layers_Volume_Kmeans_SVM.ipynb`
  loads its SST index with `pd.read_csv(url, delim_whitespace=True, ...)`.
  **This parameter was removed from pandas** and throws
  `TypeError: read_csv() got an unexpected keyword argument 'delim_whitespace'`
  in the current environment (pandas 3.0.5, confirmed directly) — meaning
  the original notebook's cached output **could not have been produced by
  re-running it today under any circumstances**. It is a stale artifact
  from whenever it was last actually executed.
- The SST index is fetched **live from a NOAA URL** on every run, not from
  a static local file. NOAA periodically reprocesses/revises these indices.
  If the original notebook was last run some time before this project
  started, a fresh fetch today would reasonably return different values for
  the same historical months.

**Conclusion**: the discrepancy is most likely because the live NOAA Nino
3.4 data has been revised since the original notebook was last executed,
not because of any randomness in this pipeline or a remaining code bug.
This can't be proven without an archived copy of the SST file from the
exact original run date, but seed sensitivity is positively ruled out, and
the `delim_whitespace` finding is strong circumstantial evidence the cached
output predates the current environment by a meaningful margin.

## 2. Fixed-lag comparison (3 and 6 months)

`fixed_lag_and_smoothing.py`, `fixed_lag_comparison.csv`. V24 (150°E box)
vs. V20 (120°E, conventional WWV) at the *same* two fixed lags, with block
bootstrap (1000x, 12-month blocks):

| Lag | V24, 150°E | V20, 120°E | Diff | 95% CI | p-value |
|---|---|---|---|---|---|
| +3mo | 0.709 | 0.474 | +0.235 | [0.103, 0.246] | **<0.001** |
| +6mo | 0.603 | 0.524 | +0.079 | [−0.039, 0.117] | 0.324 |

**The 150°E box's advantage is concentrated at the 3-month lead and is not
statistically significant by 6 months.** Earlier framing ("V_total
significantly beats conventional WWV") should be qualified by lag — it's
true at 3 months, not established at 6.

**Confirmed by direct code inspection** (not re-derived): the earlier Task
4 block bootstrap (`task4_leadlag/followups.py`, `section2_block_bootstrap`)
hard-codes lags 3 and 5 inside the bootstrap loop (`corr_at_lag(x1b, yb, 3)`,
`corr_at_lag(x2b, yb, 5)`), matching the full-sample optimal lags used for
the observed statistic. **It does not re-select the best lag inside each
resample** — no look-ahead/selection-bias issue there.

## 3. D20 / WWV smoothing

`smoothing_comparison.csv`. 3-month running mean applied to both D20 (and,
separately, conventional WWV) and Nino 3.4 anomaly before computing the lag
correlation:

| Series | Raw r @ 3mo | 3mo-smoothed r @ 3mo | Smoothed best lead |
|---|---|---|---|
| D20, 120°E-80°W | 0.477 | 0.483 | r=0.542 @ lag+6 |
| Conventional WWV, 120°E-80°W | 0.474 | 0.480 | r=0.541 @ lag+6 |

**Smoothing does not close the gap to Clarke & Zhang's r=0.72.** At the
exact 3-month benchmark lag, smoothing barely moves the correlation (+0.006
to +0.007). Allowing the lag to re-optimize after smoothing helps a bit more
(up to r≈0.54 at a 6-month lag) but still falls well short of 0.72. The
discrepancy with Clarke & Zhang remains unresolved by this check — most
likely a genuine difference in study period, reanalysis product, or
Niño 3.4 series rather than a smoothing/methodology artifact.

## Files produced

- `results/task5_robustness/seed_stability.py`,
  `seed_stability_flip_rates.csv`, `seed_stability_w_ranges.csv`
- `results/task5_robustness/fixed_lag_and_smoothing.py`,
  `fixed_lag_comparison.csv`, `smoothing_comparison.csv`
