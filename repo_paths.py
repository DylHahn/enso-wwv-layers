"""Central path configuration. Every script finds this file by walking up from its own location.
GODAS_DIR : folder holding NOAA PSL GODAS pottmp.<year>.nc (set env var GODAS_DIR; default data/GODAS_data).
RESULTS   : where analysis outputs are read/written (default <repo>/results; override with env var RESULTS_DIR).
PAPER_ROOT: the repository root (older scripts build paths such as PAPER_ROOT/data/indices)."""

import os

REPO = os.path.dirname(os.path.abspath(__file__))
PAPER_ROOT = REPO
ANALYSIS = os.path.join(REPO, "analysis")  # scripts import each other from analysis/<task>/
INDEX_DIR = os.path.join(
    REPO, "data", "indices"
)  # pinned local copies of the NOAA PSL Nino files and the CPC ONI file (see RETRIEVED.txt)
RESULTS = os.environ.get("RESULTS_DIR", os.path.join(REPO, "results"))
GODAS_DIR = os.environ.get("GODAS_DIR", os.path.join(REPO, "data", "GODAS_data"))

# Output folders, one per analysis stage; created on import so that a fresh clone (which ships without results/) runs from scratch.
for _stage in (
    "01_volumes_composites",
    "02_ari_vs_oni",
    "03_event_labels",
    "04_lead_lag",
    "05_robustness",
    "06_outcrop_and_signs",
    "07_additional_analyses",
    "exploratory",
):
    os.makedirs(os.path.join(RESULTS, _stage), exist_ok=True)
