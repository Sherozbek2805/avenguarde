"""Usage: python paper/diviner_check.py  ->  paper/results/diviner_check.json

Literature entry 22 check (Williams et al. 2017), 15 Dec 2026. Our Moon thermal layers come from
the Diviner 0.5-degree GCP (cube/diviner/*.npy: tbol_max, tbol_min, local-time bins per cell).
(a) Reproduce the paper's zonal numbers: equator (within 5 deg) mean max / min, and poleward of
    85 deg mean max / min, area-weighted (cos latitude), south vs north.
    Paper: equator max 392.3 K, min 94.3 K; >85 deg max 202 K, min 50 K, TRUE time-mean 104 K;
    south max ~11 K warmer than north.
(b) Our nine regions: max, min, midrange (= our temp_level) and range (= temp_range_diurnal) of
    the 0.5-degree cells under each region, and local-time coverage (of 96 bins).
(c) The size of the midrange-vs-true-mean gap at the pole (VARIABLES.md B3 chose the midrange on
    every body). Since B44 (15 Dec 2026) temp_level is the TRUE time-average
    (cube/diviner/diviner_tbol_mean_0p5deg.npy); both are reported, the midrange as "midrange"
    and the new layer as "true_mean"."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
D = os.path.join(ROOT, "cube", "diviner")
mx, mn, nlt = (np.load(os.path.join(D, f"diviner_tbol_{k}_0p5deg.npy")).astype(np.float64) for k in ("max", "min", "nlt"))
tm = np.load(os.path.join(D, "diviner_tbol_mean_0p5deg.npy")).astype(np.float64)
lat = 89.75 - 0.5 * np.arange(360); lon = -179.75 + 0.5 * np.arange(720)
W = np.cos(np.radians(lat))[:, None] * np.ones((1, 720))
def zone(sel):
    w = W[sel]; return dict(max=round(float((mx[sel] * w).sum() / w.sum()), 1), min=round(float((mn[sel] * w).sum() / w.sum()), 1),
                            midrange=round(float((((mx + mn) / 2)[sel] * w).sum() / w.sum()), 1),
                            true_mean=round(float((tm[sel] * w).sum() / w.sum()), 1))
L = lat[:, None] * np.ones((1, 720))
res = {"zonal": {"equator_5deg": zone(np.abs(L) <= 5), "poleward85_both": zone(np.abs(L) >= 85),
                 "poleward85_south": zone(L <= -85), "poleward85_north": zone(L >= 85)}}
print(json.dumps(res["zonal"]))
P = Pairing("moon"); U = P.geo()["U"]
plat = np.degrees(np.arcsin(U[:, 2])); plon = np.degrees(np.arctan2(U[:, 1], U[:, 0]))
res["regions"] = {}
for t, tgt in P.targets.items():
    pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
    i = np.clip(((89.75 - plat[pix]) / 0.5).round().astype(int), 0, 359); j = np.clip(((plon[pix] + 179.75) / 0.5).round().astype(int), 0, 719)
    cells = sorted(set(zip(i.tolist(), j.tolist())))
    ii, jj = np.array([c[0] for c in cells]), np.array([c[1] for c in cells])
    r = dict(region_pixels=len(pix), diviner_cells=len(cells), max=round(float(mx[ii, jj].mean()), 1), min=round(float(mn[ii, jj].mean()), 1),
             midrange=round(float(((mx + mn) / 2)[ii, jj].mean()), 1), true_mean=round(float(tm[ii, jj].mean()), 1), range=round(float((mx - mn)[ii, jj].mean()), 1),
             local_time_bins=f"{int(nlt[ii, jj].min())}-{int(nlt[ii, jj].max())} of 96")
    res["regions"][t] = r; print(t, r)
json.dump(res, open(os.path.join(HERE, "results", "diviner_check.json"), "w"), indent=1); print("saved")
