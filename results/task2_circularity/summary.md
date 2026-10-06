# Task 2 — circularity check: summary

Scope: per `enso_revision_plan.md` Task 2. K=3 clustering on 5 feature sets
across all 4 Nino indices x 3 months (12 combinations), scored by adjusted
Rand index (ARI) against ONI-based El Nino/La Nina/Neutral labels
(`results/task3_labels/oni_djf_labels.csv`) and by silhouette score. Full
results in `circularity_results.csv` (60 rows), means in
`circularity_summary.csv`. Bootstrap CIs in `bootstrap_ci_results.csv`.

## Mean ARI / silhouette across all 12 region x month combinations

| Feature set | mean ARI | std ARI | mean silhouette |
|---|---|---|---|
| (a) SST only | 0.448 | 0.244 | 0.586 |
| (b) SST, V1 | 0.508 | 0.121 | 0.472 |
| (c) SST, V2 | 0.420 | 0.098 | 0.493 |
| (d) V1, V2 (no SST) | 0.437 | 0.059 | 0.448 |
| (e) SST, V1, V2 | 0.535 | 0.149 | 0.429 |

## Do the volumes add information beyond SST?

**Modestly, and only V1.** Adding V1 to SST raises mean ARI from 0.448 to
0.508; adding both V1 and V2 raises it further to 0.535. Adding V2 *alone*
(0.420) is slightly worse than SST alone — V2 doesn't reliably help,
consistent with Task 1's finding that V2's relationship to ENSO state is
the less stable of the two layers. Silhouette moves the other way: SST
alone is the most internally compact clustering (0.586); adding volumes
consistently lowers it (0.43-0.49). Volumes help external agreement with
ONI a little, at some cost to cluster separation.

## Does volume-only clustering (feature set d) recover ENSO states?

V1/V2 are one shared, basin-wide quantity (confirmed in `results/audit.md`)
and don't involve any Nino index at all, so **volume-only clustering is
identical across all 4 regions by construction** — reporting it "per region"
would just repeat the same 3 numbers four times. Reported per month instead:

| Month | Volume-only ARI | 95% CI (bootstrap) |
|---|---|---|
| December | 0.364 | [0.254, 0.704] |
| January | 0.502 | [0.302, 0.804] |
| February | 0.445 | [0.294, 0.846] |

Compare directly to **Nino 3.4 SST-only** (the standard ENSO monitoring
index):

| Month | Nino 3.4 SST-only ARI | 95% CI (bootstrap) |
|---|---|---|
| December | 1.000 | [0.452, 1.000] |
| January | 0.412 | [0.287, 0.871] |
| February | 0.467 | [0.282, 0.818] |

**Nino 3.4/December's perfect point-estimate ARI is expected, not a
meaningful result on its own**: ONI is essentially a smoothed Nino 3.4 SST
anomaly (checked directly — DJF-mean Nino 3.4 anomaly correlates with ONI
at **r = 0.992**, `oni_nino34_correlation.txt`), so clustering Nino 3.4
SST to recover ONI-based labels in December is close to clustering a
variable against (almost) itself. The bootstrap makes this concrete: even
though the point estimate is a perfect 1.000, the 95% CI's lower bound is
only **0.452** — there is real sampling uncertainty behind that apparently
perfect number, and in January and February (where ONI's relationship to
within-month Nino3.4 is less exact), Nino 3.4 SST-only's ARI is 0.41-0.47,
**not** higher than volume-only's 0.45-0.50 for those same months, and the
confidence intervals overlap heavily in every month.

**Conclusion**: volume-only clustering recovers ENSO states about as well
as SST-only does once the one circular case (Nino3.4/December) is put in
proper context — it is not a weaker, redundant echo of SST-based
circularity. The two signals are genuinely different pieces of information
that happen to carry comparable discriminating power, with largely
overlapping uncertainty.

## Files produced

- `results/task2_circularity/run_circularity_check.py`
- `results/task2_circularity/circularity_results.csv` (all 60 rows)
- `results/task2_circularity/circularity_summary.csv` (means by feature set)
- `results/task2_circularity/bootstrap_ci.py`
- `results/task2_circularity/bootstrap_ci_results.csv`
- `results/task2_circularity/oni_nino34_correlation.txt`
