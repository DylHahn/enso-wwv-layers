"""N. Mean vertical temperature gradient across the 24-26 C layer in the El Nino and La Nina composite sections (5S-5N mean), by band.
At each longitude the layer runs from the 26 C isotherm (or the 5 m top level where the top-level temperature is already below 26 C)
to the 24 C isotherm; the gradient is (T_top - 24 C) / (D24 - D_top), with T_top = 26 C or the top-level temperature.  Compared with the
'effective scale' 2 C / thickness used in the text.  Reads figures/mechanism_composite.npz (all DJF months of the labelled seasons)
and the isotherm depths of 01_volumes_composites.  Writes N_layer_gradient.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import REPO, RESULTS
import numpy as np
import pandas as pd

_sys.path.insert(0, f"{REPO}/analysis/01_volumes_composites")
from lon_depth_composite import isotherm_depth_2d

c = np.load(f"{REPO}/figures/mechanism_composite.npz", allow_pickle=True)
lon, depth = c["lon"], c["depth"]
edges = {"west": (150, 200), "central": (200, 240), "east": (240, 280)}
rows = []
for ph, T in (("La Nina", c["Tla"]), ("El Nino", c["Tel"])):
    d24, d26 = isotherm_depth_2d(T, depth, 24), isotherm_depth_2d(T, depth, 26)
    Ttop = np.where(d26 > depth[0] + 1e-9, 26.0, T[0])
    thick = d24 - d26
    grad = (Ttop - 24.0) / thick
    for b, (lo, hi) in edges.items():
        m = (lon >= lo) & (lon < hi) & (thick > 0.5)
        rows.append(
            dict(
                phase=ph,
                band=b,
                n_lon=int(m.sum()),
                thickness_m=np.nanmean(thick[(lon >= lo) & (lon < hi)]),
                mean_dTdz_C_per_m=np.nanmean(grad[m]),
                effective_scale_2C_over_thickness=2.0 / np.nanmean(thick[(lon >= lo) & (lon < hi)]),
                mean_top_T_C=np.nanmean(Ttop[m]),
                mean_temperature_drop_C=np.nanmean((Ttop - 24.0)[m]),
            )
        )
R = pd.DataFrame(rows)
R.to_csv(f"{RESULTS}/07_additional_analyses/N_layer_gradient.csv", index=False)
print(R.round(4).to_string(index=False))
