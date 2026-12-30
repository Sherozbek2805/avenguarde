"""Usage: python paper/artemis_terrain.py  ->  paper/results/artemis_terrain.json

Literature entry 20 check (George et al. 2026), 15 Dec 2026. NASA chose the nine Artemis III
regions mainly for terrain safety (low, uniform slope; few hazards), illumination and Earth view.
Do OUR ~7 km Moon layers see the safety choice? For each region: the mean of each terrain layer
and its percentile among all south-polar Moon cells in the same |latitude| band as the region
(0 = lowest). Low percentiles for slope and roughness = our data agree that the regions are smooth."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
P = Pairing("moon")
G = P.geo(); lat = np.degrees(np.arcsin(G["U"][:, 2]))
VARS = ["slope", "roughness_5.25km", "roughness_42km", "tpi_7km", "svf_30km", "temp_level", "temp_range_diurnal"]
res = {}
for t, tgt in P.targets.items():
    pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
    lo, hi = sorted(abs(x) for x in tgt.get("abs_lat_band", [80, 90]))
    band = np.where((np.abs(lat) >= lo) & (np.abs(lat) <= hi) & (lat < 0))[0]
    r = {"cells": len(pix), "band_cells": len(band)}
    for v in VARS:
        x = P.Bd[P.names.index(v)].astype(np.float64)
        b = x[band]; b = b[np.isfinite(b)]; m = float(np.nanmean(x[pix]))
        r[v] = dict(mean=round(m, 3), pct=round(100 * float((b < m).mean()), 1))
    res[t] = r
    print(f"{t:22s} n={len(pix):3d} " + " | ".join(f"{v} {r[v]['mean']} ({r[v]['pct']}%)" for v in VARS), flush=True)
json.dump(res, open(os.path.join(HERE, "results", "artemis_terrain.json"), "w"), indent=1); print("saved")
