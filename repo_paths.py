"""Central path configuration. Every script finds this file by walking up from its own location.
GODAS_DIR : folder holding NOAA PSL GODAS pottmp.<year>.nc (set env var GODAS_DIR; default data/GODAS_data).
RESULTS   : where analysis outputs are read/written (default <repo>/results; override with env var RESULTS_DIR).
PAPER_ROOT: the repository root (older scripts build paths such as PAPER_ROOT/data/indices)."""
import os
REPO = os.path.dirname(os.path.abspath(__file__))
PAPER_ROOT = REPO
ANALYSIS = os.path.join(REPO, "analysis")   # scripts import each other from analysis/<task>/
INDEX_DIR = os.path.join(REPO, "data", "indices")   # pinned local copies of the NOAA PSL Nino files and the CPC ONI file (see RETRIEVED.txt)
RESULTS = os.environ.get("RESULTS_DIR", os.path.join(REPO, "results"))
GODAS_DIR = os.environ.get("GODAS_DIR", os.path.join(REPO, "data", "GODAS_data"))
