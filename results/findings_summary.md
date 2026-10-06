# Findings summary — Tasks 0-4

Per `enso_revision_plan.md` Task 6. For each task: the question, the plain-
language answer, the key number(s), and where to look for the figure/table.
Anything that weakens the paper's main two-layer claim is flagged explicitly
and not softened.

---

## Task 0 — Reproduce and audit

**Question**: which numbers in the current draft are real?

Domain, depth range, temperature bins, and SST source are identical and
correct across all four region notebooks (5°S-5°N, 150°E-80°W, 0-250m,
2°C bins, raw NOAA PSL indices) — matches the plan's description exactly.
The "120°E vs 150°E" discrepancy flagged in the plan is **not a bug**: one
mention is the literature's conventional WWV box (for contrast), the other
is this paper's own domain, correctly distinguished in the text.

**Real bug found and fixed**: Table 1's first-layer SVM normal vector,
printed as (0.787, 0.617), is mathematically inconsistent with its own
stated margin (1.86) — the code's own `margin = 2/‖w‖` formula requires
w≈(0.787,0.617) to give margin≈2.00, not 1.86. Two independent
regenerations (the live notebook and a from-scratch script) agree the
correct value is **(0.806, 0.711)**. The paper's sign-flip claim is
unaffected (both the wrong and correct vectors have the same sign pattern);
only the printed numbers need correcting.

Figures/tables: `results/audit.md`, `results/audit/dec_nino34_svm_regenerated.csv`.

---

## Task 1 + 1b — Relabeling check

**Question**: when V1 rises and V2 falls, is this real heat redistribution
or relabeling? Is it horizontal (surface warming past 26°C) or vertical
(a subsurface layer thinning)?

**This is the main finding that complicates the paper's central claim.**
Repeating the K=3/SVM clustering with **fixed depth layers** (0-50m,
50-150m mean temperature) instead of temperature-defined layers, the
opposite-sign pattern **does not survive** — both depth layers have a
positive SST coefficient (El Niño warms both together, (0.734,0.654) and
(0.797,0.703)). This rules out vertical heat redistribution *between
layers* as the mechanism. Task 1b pinned down the actual mechanism: the
V2 decrease is driven almost entirely by the **central Pacific** (V2 swing
−1.67e14 of which −1.69e14 total, i.e. nearly all of it), where La Niña
leaves a thick near-surface 24-26°C layer (the 26°C isotherm sits at the
surface there) that El Niño warms past 26°C in place — the 26°C isotherm
deepens faster (+82.9m) than the 24°C isotherm (+38.4m) during El Niño,
shrinking the class. The far-east cold tongue, where the question
originally expected the effect, actually shows the *opposite* sign (V2
*increases* there).

**Flag for the paper**: don't describe the opposite-sign SVM coefficient as
direct evidence of vertical heat redistribution. It is better described as
an isotherm-crossing-rate effect (26°C isotherm outpacing 24°C) localized
in the central Pacific.

Figures/tables: `results/task1_relabeling/summary.md`,
`composites_by_category.png`, `lon_depth_composite.png`.

---

## Task 2 — Circularity check

**Question**: do the volumes add information beyond SST? Does (V1,V2)
alone (no SST) recover ENSO states?

Adding V1 to SST modestly helps (mean ARI 0.448→0.508); V2 alone does not
(0.420, slightly worse than SST alone). **Volume-only clustering (no SST
at all) recovers ENSO states about as well as SST-only does**, once SST's
own erratic behavior is properly accounted for: Niño 3.4/December's
apparently perfect ARI (1.000) is close to tautological (ONI correlates
with DJF-mean Niño 3.4 anomaly at **r=0.992**), and its bootstrap 95% CI
lower bound is only 0.452. Volume-only's per-month ARI (0.364/0.502/0.445
for Dec/Jan/Feb) overlaps heavily with Niño 3.4's CI in every month — the
clustering is not purely an SST-circularity artifact.

Figures/tables: `results/task2_circularity/summary.md`,
`circularity_summary.csv`, `bootstrap_ci_results.csv`.

---

## Task 3 — EP/CP typing

**Question**: do EP and CP El Niños sit in different (SST,V1)/(SST,V2)
regions? Do K=4/5 extra clusters track EP/CP rather than magnitude?

Ren & Jin (2011) N_CT/N_WP from Niño3/Niño4 DJF-mean **anomalies**
(confirmed not raw SST). All 5 literature-check years match under
sign-only classification (1997,2015→EP; 2002,2004,2009→CP); 2002, 2006,
2009 are genuinely borderline (|N_CT-N_WP|<0.034) and flagged as such.
EP/CP occupy visibly different (SST,V2) space — the strongest EP events
have the lowest V2 in the whole record. K=4/5 sub-clusters track EP/CP with
73-80% majority-vote purity, significant (permutation test, p<0.05) in 5
of 8 region×feature×K combinations tested.

**Flag for the paper — this result does NOT hold up**: the raw finding
that EP events shrink central-band V2 ~1.5-1.7x more than CP events does
**not survive amplitude control**. Regressing V2_central on ONI+is_EP gives
a same-signed but non-significant EP coefficient (p=0.146, n=16), and the
one amplitude-matched pair available (1991, EP, ONI=1.54 vs. 2009, CP,
ONI=1.47) goes the **opposite** direction (EP has higher, not lower,
central V2). This record's EP events happen to be mostly the biggest El
Niños (ONI 0.62-2.50, but concentrated at the high end) while CP events
are mostly weak-moderate (ONI 0.62-1.47) — the raw EP/CP band difference is
probably substantially an amplitude effect, not a distinct spatial-pattern
effect of type. **The K=4/5 clustering and scatter-plot results are the
solid findings from this task; the band-composite EP/CP difference is not.**

Figures/tables: `results/task3_labels/summary.md`, `el_nino_ep_cp_table.csv`,
`ep_cp_scatter_nino3_nino4.png`, `k45_permutation_test.csv`,
`amplitude_control_regression.csv`, `matched_pair_2009_1991.csv`.

---

## Task 4 — Lead-lag analysis

**Question**: does either layer lead Niño 3.4 better or earlier than
conventional WWV?

This paper's own V_total (≥24°C, 150°E-80°W box) leads Niño 3.4 by 3
months at r=0.709, closely matching Clarke & Zhang's (2019) D20 benchmark
(3mo, r=0.72), and **significantly better at 3 months specifically**
than conventional WWV computed over the literature's wider 120°E-80°W box
(5mo, r=0.524 — fixed-lag block bootstrap at lag+3: diff=+0.235, 95% CI
[0.103,0.246], p<0.001; **but not significantly different at lag+6**,
diff=+0.079, 95% CI [−0.039,0.117], p=0.324, Task 5). Every volume/isotherm
series tested beats pure Niño 3.4 persistence at 3/6/9-month horizons
(partial r 0.40-0.55).

**Flag for the paper (updated after Task 5's boundary/threshold sweeps —
this materially corrects the original framing)**: the original claim "box
choice matters more than threshold choice, narrower/higher is better" is
**only true of the raw lag-correlation metric, and is actively misleading**.
Sweeping the western boundary (120-170°E) and the threshold (20-27°C)
separately, raw best-leading-r **increases monotonically** in both cases
toward narrower boxes / higher thresholds (up to r=0.81 at 170°E, r=0.89 at
27°C) — but the partial correlation that actually controls for persistence
**decreases** in both cases past a point, peaking at **130-145°E** and at
the **lowest thresholds tested (20-22°C)**. This is the same
self-correlation mechanism as Niño 3.4/December's near-tautological ARI in
Task 2: narrower/higher-threshold volumes are progressively just smoothed
echoes of Niño 3.4/SST itself, not more independent precursor information.
**Corrected conclusion**: this paper's 150°E box is reasonably close to the
genuinely informative 130-145°E region and still beats the literature's
120°E box on the partial-correlation metric, but the paper should not claim
"narrower is better" — there is a real sweet spot, and 150°E sits just
east of it, not at an extreme.

Also: (1) D20 at exactly Clarke & Zhang's own 3-month benchmark lag only
reaches r=0.477 here, well short of their 0.72 — 3-month smoothing of both
series (Task 5) barely moves this (0.477→0.483), ruling out smoothing as
the explanation; still an unresolved discrepancy. (2) V1's very short
1-month "lead" (r=0.824) is confirmed likely near-contemporaneous/
definitional with SST, consistent with it having the steepest partial-
correlation decline in the threshold sweep — don't present it as a
standout result. (3) The 120°E-80°W (conventional) series lose statistical
significance entirely in 2000-2023, while the 150°E-80°W series remain
significant in both halves (McPhaden 2012-consistent), though based on a
low-power sub-sample split (n_eff~11-19 per half).

Figures/tables: `results/task4_leadlag/summary.md`,
`lag_correlation_fair_comparison.png`, `phase_diagram.png`,
`beat_persistence.csv`, `period_split.csv`;
`results/task5_robustness/western_boundary_sweep.png`, `threshold_sweep.png`.

---

## Task 5 — Robustness checks

**Question**: does the paper's methodology survive seed variation, a fair
box/threshold sweep, and raw-vs-anomaly data choice?

**Seed stability**: K=3+SVM is highly stable — 92.6% of (year, region,
month, layer) combinations never change cluster across 50 random seeds
(mean flip rate 0.87%); the December-Nino3.4-first-layer SVM vector is
*exactly* identical across all 50 seeds. This **rules out random
initialization** as the explanation for why the original notebook's quoted
w=(0.738,0.726) differs from this project's regenerated w=(0.806,0.711)
(see Task 0). The actual explanation: the frozen original notebook uses a
pandas argument (`delim_whitespace=True`) that no longer exists in the
current pandas and fetches its SST index **live from a NOAA URL** — its
cached output cannot have been produced by re-running it today, and NOAA's
index has most likely been revised since whenever it last actually ran.

**Western boundary and threshold sweeps**: see the corrected Task 4 entry
above — both sweeps show the same pattern (raw correlation keeps improving
toward narrower boxes/higher thresholds, but the partial-correlation
"genuine precursor value" metric peaks in the middle and declines at both
extremes). This is this task's single most important finding: it
materially corrects a claim made confidently in the Task 4 writeup.

**Anomalies vs. raw values**: identical results in all 24 region×month×
layer combinations (same SVM sign, ARI=1.000 between cluster assignments).
This has a clean proof, not just an empirical coincidence: clustering is
always done within one calendar month, so subtracting that month's
climatological mean is a constant offset that standardization exactly
cancels. **Raw vs. anomaly is a non-issue for this paper's clustering
methodology specifically** (unlike Task 4's lead-lag analysis, which pools
across all months and genuinely needs anomalies).

Figures/tables: `results/task5_robustness/pre_task5_checks_summary.md`,
`results/task5_robustness/summary.md`, `seed_stability_flip_rates.csv`,
`western_boundary_sweep.csv/png`, `threshold_sweep.csv/png`,
`anomaly_reclustering.csv`.

---

## Overall, for the paper's revision

**What survives**: the paper's basic observation that splitting WWV by
temperature layer reveals structure a single integrated number would
average away is still supported — the layers do carry different
information, volumes add real (if modest) value beyond SST, EP/CP events
do occupy different regions of layer-feature space (K=4/5 clustering and
scatter plot), and this paper's own 150°E box gives a genuinely better
ENSO precursor than the literature's 120°E box **at the 3-month horizon on
the partial-correlation metric** — though it sits just east of the
actually-optimal 130-145°E region rather than at an extreme, and raw
clustering is provably robust to seed choice and to the raw-vs-anomaly
question for this paper's within-month design.

**What needs to change**: (1) the opposite-sign SVM coefficient should not
be framed as evidence of vertical heat redistribution — it's an
isotherm-crossing-rate effect, concentrated in the central Pacific, ruled
out as a depth-redistribution story by the fixed-depth-layer test. (2) The
EP-vs-CP central-band difference should be dropped or heavily caveated —
it doesn't survive amplitude control and the one matched pair contradicts
it. (3) Table 1's first-layer SVM vector needs correcting to (0.806,0.711).
(4) The conventional-WWV and D20 comparisons to Singh & Delcroix / Clarke &
Zhang should report the honest, weaker correlations found here rather than
imply a clean match to those benchmarks — and 3-month smoothing does not
close this gap. (5) **New from Task 5**: drop or heavily qualify any claim
that "narrower box / higher threshold is simply better" — raw lag
correlation keeps climbing toward self-correlation with the target, while
the partial-correlation metric that controls for persistence peaks at
130-145°E and at 20-22°C, not at this paper's own (150°E, 24-26°C) choices.
Report partial correlation, not raw lag correlation, as the headline
"does this beat a naive forecast" metric throughout.
