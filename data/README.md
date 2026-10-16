# Input data

| File | What | Source |
|---|---|---|
| `indices/nina1.data`, `nina3.data`, `nina34.data`, `nina4.data` | Monthly Nino 1+2, 3, 3.4 and 4 SST (area means), 1948-present | NOAA PSL, https://psl.noaa.gov/data/correlation/ (the files carry the header "ERSST V6") |
| `indices/oni.ascii.txt` | Oceanic Nino Index (3-month running means of Nino 3.4 anomalies) | NOAA CPC, https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt (no version label in the file) |
| `indices/RETRIEVED.txt` | Retrieval date of the files above (2026-10-06) | |
| `cache/godas_band_cache.npz` | Derived: GODAS band quantities used by `analysis/07_additional_analyses` (rebuilt by `build_cache.py`) | derived from GODAS |

Every script reads these pinned copies, never the live NOAA files, so the results do not change when NOAA revises the indices.
The ONI-based DJF categories of all 45 seasons are identical when recomputed from the file distributed by CPC on the retrieval date.

## GODAS (not included)

GODAS monthly potential temperature, `pottmp.<year>.nc` for 1980-2023, from NOAA PSL
(https://psl.noaa.gov/data/gridded/data.godas.html; Behringer and Xue 2004).  About 8 GB.
Put the files in `data/GODAS_data/` or set the environment variable `GODAS_DIR` to the folder that holds them.
Only the steps marked "GODAS" in the README need it; `./run_all.sh --no-godas` runs everything else from the derived data in `results/`.
| `EN4_data/en4_temp_<year>.nc` (not redistributed; made by `analysis/08_en4_check/download_en4_subset.py`) | EN.4.2.2 objective analyses, g10 bias corrections (Gouretski and Reseghetti 2010 XBT; Gouretski and Cheng 2020 MBT), potential temperature subset 5S-5N, 150E-80W, upper 300 m, 1980-2023; downloaded 2026-10-15 | Met Office Hadley Centre, https://www.metoffice.gov.uk/hadobs/en4/ (cite Good et al. 2013). EN.4.2.2 data are (c) British Crown Copyright, Met Office, provided under a Non-Commercial Government Licence, http://www.nationalarchives.gov.uk/doc/non-commercial-government-licence/version/2/ |
