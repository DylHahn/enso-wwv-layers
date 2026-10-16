"""Download EN4 (EN.4.2.2, g10 analyses) one year at a time and keep only the analysis box.

Keeps potential temperature (EN4 'temperature', standard_name sea_water_potential_temperature, K) over
5S-5N, 150E-80W and the levels above 300 m, writes EN4_data/en4_temp_<year>.nc, and deletes the yearly zip,
so peak disk use is about one zip (~320 MB).  Needs network access; about 14 GB is transferred for 1980-2023.
Usage: python download_en4_subset.py [first_year last_year]
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import REPO
import glob, shutil, subprocess, tempfile, zipfile
import xarray as xr

EN4_DIR = _os.environ.get("EN4_DIR", _os.path.join(REPO, "data", "EN4_data"))
BASE = "https://www.metoffice.gov.uk/hadobs/en4/data/en4-2-1/"


def url(year):
    sub = "EN.4.2.2/" if year <= 2020 else ""
    return f"{BASE}{sub}EN.4.2.2.analyses.g10.{year}.zip"


def one_year(year):
    out = _os.path.join(EN4_DIR, f"en4_temp_{year}.nc")
    if _os.path.exists(out):
        return
    tmp = tempfile.mkdtemp()
    try:
        z = _os.path.join(tmp, "y.zip")
        subprocess.run(["curl", "-sSfL", "-o", z, url(year)], check=True)
        zipfile.ZipFile(z).extractall(tmp)
        _os.remove(z)
        files = sorted(glob.glob(_os.path.join(tmp, "*.nc")))
        ds = xr.open_mfdataset(files, combine="by_coords")["temperature"]
        ds = ds.sel(lat=slice(-5, 5), lon=slice(150, 280), depth=slice(0, 300)).load()
        ds.to_dataset().to_netcdf(out)
        print(year, ds.shape, flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    _os.makedirs(EN4_DIR, exist_ok=True)
    y0, y1 = (int(_sys.argv[1]), int(_sys.argv[2])) if len(_sys.argv) > 2 else (1980, 2023)
    for y in range(y0, y1 + 1):
        one_year(y)
