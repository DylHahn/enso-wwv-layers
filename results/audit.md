# Task 0 audit — reproduce and verify

Scope: per `enso_revision_plan.md` Task 0. Covers the domain/bins/SST-source
check across all four region notebooks, and an independent regeneration of
the December Nino 3.4 SVM geometry for both layers, compared against the
plan's two quoted versions of Table 1 and against `paper_draft.tex` itself.

Nothing in this audit touched the existing notebooks beyond reading them; the
regeneration script (`results/audit/regenerate_dec_nino34_svm.py`) reloads
GODAS and the NOAA SST index independently from scratch.

## 1. Domain / depth / bins / SST source (all four notebooks)

Checked `Nino12_Top_Layers_Volume_Kmeans_SVM.ipynb`, `Nino34_...`, `Nino4_...`,
`Nino3_Top_Layers_Volume_Kmeans_SVM.ipynb` directly (not the draft's prose).
All four are identical on every point below:

- **Domain**: `lat=slice(-5, 5), lon=slice(150, 280)` — i.e. 5°S–5°N,
  150°E–80°W. Same box in all four notebooks (confirms the existing
  `CLAUDE.md` note that this is one shared basin-wide volume, not four
  independent regional volumes).
- **Depth**: `level=slice(0, 250)` — 0–250 m.
- **Bins**: `edges = [8,10,12,14,16,18,20,22,24,26,28,30,32]` (2°C bins).
  First layer = `V_bins[9:].sum()` → edges[9]=26, i.e. **T ≥ 26°C**. Second
  layer = `V_bins[8]` → edges[8]=24 to edges[9]=26, i.e. **24°C ≤ T < 26°C**.
  Matches the plan's description exactly.
- **SST source**: each notebook pulls its own raw NOAA PSL index directly
  from the web (`nina1.data`, `nina34.data`, `nina4.data`, `nina3.data`),
  raw values, not anomalies. Matches the plan.

**Verdict: matches the plan's "what the paper currently does" summary exactly
— no discrepancy between notebooks on domain/bins/SST source.**

## 2. The "120°E vs 150°E" question — NOT a bug

The plan flagged: *"The draft says 120°E in one place and 150°E in another,
so check which the code actually uses."* Checked both locations in
`paper_draft.tex`:

- Line 55 (Introduction): *"WWV is conventionally defined as ... 5°S–5°N,
  120°E–80°W ... \cite{clarkezhang2019}"* — this is describing the
  **classical literature definition** of WWV (cited to Clarke & Zhang 2019),
  for contrast, not this paper's own domain.
- Line 144 (Data and Methods): *"5°S–5°N, 150°E–80°W strip"* — this is the
  paper's **own** domain, and it matches the code (150°E) exactly.

**Verdict: both mentions are intentional and correctly distinguished (one is
"here's the textbook definition," the other is "here's what we actually
compute"). Not a discrepancy. No fix needed**, though the paper could be a
touch more explicit that it deliberately narrows the west boundary from the
textbook 120°E to 150°E (not currently justified in text — worth a sentence
if revising Data and Methods anyway).

## 3. December Nino 3.4 SVM geometry — real discrepancy found

Regenerated independently (`results/audit/regenerate_dec_nino34_svm.py`,
output in `results/audit/dec_nino34_svm_regenerated.csv`) and cross-checked
against the live notebook's own printed output — **the two match exactly**,
confirming the result is stable/reproducible and not an artifact of today's
notebook state specifically.

| Source | Layer | w (scaled) | margin (scaled) | margin (°C) |
|---|---|---|---|---|
| `paper_draft.tex` Table 1 | First (T≥26) | (0.787, 0.617) | 1.86 | 2.54 |
| Plan's "Notebook" quote | First | (0.738, 0.726) | 1.93 | — |
| **Regenerated (independent)** | **First** | **(0.806, 0.711)** | **1.861** | **2.541** |
| `paper_draft.tex` Table 1 | Second (24–26) | (0.750, −0.548) | 2.15 | 2.73 |
| Plan's "Notebook" quote | Second | (0.665, −0.484) | 2.43 | — |
| **Regenerated (independent)** | **Second** | **(0.750, −0.548)** | **2.152** | **2.732** |

**Second layer**: draft's w and margin match the regenerated values exactly
(to the given precision). No issue.

**First layer**: draft's margin (1.86) matches the regenerated margin (1.861)
almost exactly, but draft's quoted **w-vector does not** — and it's not just
imprecise, it's internally inconsistent. The code's own margin formula is
`margin = 2/||w||`. Checking the draft's own two numbers against each other:

- Draft's w = (0.787, 0.617) → ‖w‖ = 1.0000 → implied margin = **2.00**, not
  the 1.86 the draft states two columns over in the same row.
- Regenerated w = (0.806, 0.711) → ‖w‖ = 1.0749 → margin = **1.861**, which
  *does* match the draft's stated margin.

So the draft's **margin is right and its first-layer w-vector is wrong** —
almost certainly a transcription slip when the table was written, not a
code/methodology problem. The sign of the volume component (the paper's
actual claim) is unaffected either way: both the draft's (wrong) w and the
regenerated (correct) w have a **positive** second component for the first
layer and a **negative** second component for the second layer, so the
central sign-flip claim survives. **Table 1's first row needs its w-vector
corrected to (0.806, 0.711); nothing else in the paper depends on the exact
w value.**

Neither of the plan's quoted "Notebook" numbers (0.738, 0.726 / margin 1.93
for first layer; 0.665, −0.484 / margin 2.43 for second layer) matches this
regeneration. I can't tell what produced those — possibly a run against a
different repo state — but two independent runs today (the live notebook
and a from-scratch script) agree with each other and disagree with both the
draft's first-layer number and the plan's "Notebook" numbers for both
layers. **Trust the numbers in this audit's table over either of the plan's
quoted versions.**

## 4. Not checked in this pass (per the plan's own instructions)

- EOF section's draft-only claims (Known Problems item 5) — the plan's
  "Things NOT to do" says not to spend time on the 3-D EOF section unless
  asked, so this was left alone.
- The un-standardized "1°C ≈ X m³" conversion — plan says not to report this
  going forward; not evaluated for correctness here since it's slated for
  removal regardless.

## Files produced

- `results/audit/regenerate_dec_nino34_svm.py` — standalone, independent
  regeneration (does not import or modify any notebook).
- `results/audit/dec_nino34_svm_regenerated.csv` — its output.

## Done when: do I know which numbers are real?

Yes, for the scope of Task 0. Domain/bins/SST source: confirmed consistent
and matching the plan's description. 120°E/150°E: both correct, not a
conflict. December Nino 3.4 SVM Table 1: second layer is correct as printed;
first layer's margin is correct but its w-vector has a transcription error
and should read (0.806, 0.711) instead of (0.787, 0.617). The paper's central
claim (sign flip between layers) is unaffected by this fix.
