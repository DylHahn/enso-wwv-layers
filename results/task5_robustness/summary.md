# Task 5 — robustness checks: summary

Covers the revised Task 5 (3 items) requested after the pre-Task-5 checks.
Pre-checks (seed stability, fixed-lag comparison, D20 smoothing) are in
`pre_task5_checks_summary.md`.

## 4. Western boundary sweep

WWV (≥20°C) and V_total (≥24°C), western edge swept 120°E→170°E (5° steps),
eastern edge fixed at 80°W, for the full record and each sub-period
(`western_boundary_sweep.py`, `.csv`, `.png`).

**Important correction to the Task 4 "box matters more than threshold"
framing**: the two metrics give **opposite pictures of where the
improvement comes from**, and this matters for the claim's validity.

- **Raw best-leading-r monotonically increases** as the box narrows all the
  way to 170°E (full record: 0.52→0.81; same monotonic pattern in both
  sub-periods). This means 150°E is not a special "sweet spot" by this
  metric — an even narrower box would score higher still.
- **Partial correlation (beats persistence, the metric that actually
  measures independent forecasting value) instead peaks around 130-145°E
  and *declines* toward narrower boxes** — this shape is consistent across
  the full record and both sub-periods (see the figure's bottom row).

**Where the improvement comes from**: narrowing the box toward the east
brings it geographically closer to (and increasingly overlapping with) the
Niño 3.4 region itself (170°W-120°W), so the rising raw correlation is at
least partly a **growing self-correlation/collinearity artifact**, not
purely growing precursor information — directly analogous to the
near-tautological Niño 3.4/December result flagged in Task 2. The partial-
correlation metric, which explicitly controls for what persistence already
captures, shows the genuinely informative region is **130-145°E**, modestly
*west* of this paper's own 150°E choice, not toward narrower boxes.

**Revised conclusion**: this paper's 150°E choice is reasonably close to
the genuinely informative region (130-145°E) and clearly better than the
literature's 120°E box on the partial-correlation metric too, but the
earlier framing ("box choice matters more, narrower is better") should be
corrected to "there is a real sweet spot in the 130-150°E range; pushing
narrower than that trades real precursor information for inflated raw
correlation." This nuance belongs in the paper if the box-comparison result
is kept.

## 5. Threshold sweep

150°E-80°W box (fixed), threshold swept 20°C→27°C (`threshold_sweep.py`,
`.csv`, `.png`). **Same pattern as the boundary sweep**: raw best-leading-r
rises monotonically with threshold (0.66→0.89, with lead time shrinking
from 3 months to 1 month), while partial correlation (beats persistence)
**falls monotonically** from threshold 20°C onward at every tau tested
(e.g. tau=3mo: 0.547→0.328). The higher-threshold volumes (closer to raw
SST itself, e.g. ≥26-27°C) have progressively *less* independent predictive
value even as their raw correlation climbs — the same self-correlation
mechanism as the boundary sweep, here via threshold proximity to SST rather
than geographic proximity to Niño 3.4.

**This reinforces the boundary-sweep finding with an independent sweep**:
raw lag-correlation is not a trustworthy stand-alone metric for "better
precursor" claims in this framework; partial correlation controlling for
persistence is the more defensible metric, and by that metric **lower
thresholds (20-22°C) are mildly better than the paper's own 24°C/26°C
choices**, not worse.

## 6. Anomaly vs. raw-value reclustering (original Task 5 item)

Reran the K=3 + SVM clustering with SST and volume anomalies (relative to
each variable's 1980-2023 monthly climatology) instead of raw values, for
all 4 regions × 3 months × 2 layers (`anomaly_reclustering.py`, `.csv`).

**Identical results in every single case**: 24/24 combinations keep the
same SVM volume-coefficient sign, and cluster assignments match exactly
(ARI=1.000) between the raw and anomaly versions. **This has a clean
mathematical explanation, not just an empirical coincidence**: the paper's
clustering is always done *within one calendar month at a time* (e.g. "all
Decembers"). Subtracting that month's own climatological mean from a
single-month subset is subtracting a constant offset — and standardization
(which centers each feature on its own subset mean before clustering)
exactly cancels any constant offset regardless of whether it was subtracted
beforehand. So for this specific per-month clustering design, **raw vs.
anomaly is a non-issue — provably, not just empirically** — unlike Task 4's
lead-lag analysis, where months are pooled across the full year and an
anomaly (removing the seasonal cycle) is genuinely necessary.

## Files produced

- `results/task5_robustness/western_boundary_sweep.py`,
  `western_boundary_sweep.csv`, `western_boundary_sweep.png`
- `results/task5_robustness/threshold_sweep.py`, `threshold_sweep.csv`,
  `threshold_sweep.png`
- `results/task5_robustness/anomaly_reclustering.py`,
  `anomaly_reclustering.csv`
