"""Usage: python paper/mars_ti_zones.py  ->  paper/results/mars_ti_zones.json

Thermal inertia (TES nightside, Putzig & Mellon 2007; grids/mars_thermal_inertia.npy, 0.1 deg,
row 0 = north, longitude -180..180) under our six Mars zones, 15 Dec 2026. Orientation checked
on known places before use (5x5-cell medians): Opportunity 189 (literature about 200), Gale
landing site 319 (about 300-400), Arsia Mons dust 70 (< 100), Arabia dust 50. The 0..360
reading gives Opportunity 40 and Jezero 81, which contradict the literature, so it is rejected.
(Olympus Mons summit is NaN in this grid, a coverage gap.)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
A = np.load(os.path.join(ROOT, "grids", "mars_thermal_inertia.npy"))
def val(lat, lon, conv):
    i = np.clip(((90 - lat) * 10).astype(int), 0, 1799)
    j = (((lon + 180) % 360) * 10).astype(int) if conv == "-180" else ((lon % 360) * 10).astype(int)
    return A[i, np.clip(j, 0, 3599)]
checks = {"Opportunity": (-1.95, -5.53, 200), "Gale landing": (-4.6, 137.4, 350), "Arsia Mons dust": (-8.3, -120.1, 50), "Arabia dust": (20.0, 20.0, 50)}
conv = "-180"
olym = {n: round(float(np.nanmedian(np.concatenate([val(np.array([la + d]), np.array([lo + e]), conv) for d in (-0.2, -0.1, 0, 0.1, 0.2) for e in (-0.2, -0.1, 0, 0.1, 0.2)]))), 1) for n, (la, lo, _) in checks.items()}
print("orientation check (literature: Opportunity ~200, Gale ~300-400, dust < 100)", olym)
P = Pairing("mars"); U = P.geo()["U"]
plat = np.degrees(np.arcsin(U[:, 2])); plon = np.degrees(np.arctan2(U[:, 1], U[:, 0]))
res = {"convention": conv, "orientation_check": olym, "zones": {}}
for t, tgt in P.targets.items():
    pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64); v = val(plat[pix], plon[pix], conv); v = v[np.isfinite(v) & (v > 0)]
    r = dict(cells=int(v.size), p10=round(float(np.percentile(v, 10))), median=round(float(np.median(v))), p90=round(float(np.percentile(v, 90))),
             share_below_100=round(float((v < 100).mean()), 3))
    res["zones"][t] = r; print(t, r)
json.dump(res, open(os.path.join(HERE, "results", "mars_ti_zones.json"), "w"), indent=1)
